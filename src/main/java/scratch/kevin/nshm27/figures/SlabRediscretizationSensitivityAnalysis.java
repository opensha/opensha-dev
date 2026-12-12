package scratch.kevin.nshm27.figures;

import java.awt.Color;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.zip.GZIPInputStream;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;

import org.opensha.commons.data.CSVReader;
import org.opensha.commons.data.CSVReader.Row;
import org.opensha.commons.data.function.DiscretizedFunc;
import org.opensha.commons.data.function.LightFixedXFunc;
import org.opensha.commons.data.xyz.GriddedGeoDataSet;
import org.opensha.commons.geo.GriddedRegion;
import org.opensha.commons.geo.Location;
import org.opensha.commons.geo.LocationUtils;
import org.opensha.commons.geo.json.Feature;
import org.opensha.commons.gui.plot.GeographicMapMaker;
import org.opensha.commons.mapping.gmt.elements.GMT_CPT_Files;
import org.opensha.commons.util.MarkdownUtils;
import org.opensha.commons.util.MarkdownUtils.TableBuilder;
import org.opensha.commons.util.cpt.CPT;
import org.opensha.sha.earthquake.faultSysSolution.util.SolHazardMapCalc;
import org.opensha.sha.earthquake.faultSysSolution.util.SolHazardMapCalc.ReturnPeriods;
import org.opensha.sha.earthquake.param.IncludeBackgroundOption;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_RegionLoader.NSHM27_SeismicityRegions;

import com.google.common.base.Preconditions;
import com.google.common.io.Closer;

import scratch.kevin.nshm27.figures.NSHM27_SourceTypeHazardScriptWriter.SourceType;
import scratch.kevin.nshm27.figures.SlabRediscretizationSensitivityScriptWriter.DepthModel;

/** Combines paired slab curves with the existing non-slab curves and reports changes in total hazard. */
public class SlabRediscretizationSensitivityAnalysis {

	public static void main(String[] args) throws IOException {
		Preconditions.checkArgument(args.length <= 3,
				"USAGE: %s [<job-root> [<report-dir> [GNMI|AMSAM]]]",
				SlabRediscretizationSensitivityAnalysis.class.getSimpleName());
		File jobRoot = args.length > 0 ? new File(args[0]) : NSHM27_PaperPaths.INV_DIR;
		File reportDir = args.length > 1 ? new File(args[1]) : new File(jobRoot, NSHM27_PaperPaths.MODEL_DATE
				+"-nshm27-"+NSHM27_PaperPaths.MODEL_SAMPLE_SUFFIX+"-slab_rediscretization-report-vs"
				+SlabRediscretizationSensitivityScriptWriter.VS30);
		NSHM27_SeismicityRegions[] regions = args.length == 3
				? new NSHM27_SeismicityRegions[] { NSHM27_SeismicityRegions.valueOf(args[2]) }
				: SlabRediscretizationSensitivityScriptWriter.REGIONS;

		for (NSHM27_SeismicityRegions region : regions) {
			nonSlabArchives(region);
			slabArchive(jobRoot, region, DepthModel.NATIVE);
			slabArchive(jobRoot, region, DepthModel.REDISCRETIZED);
		}
		File resourcesDir = new File(reportDir, "resources");
		Files.createDirectories(resourcesDir.toPath());

		List<String> lines = new ArrayList<>();
		lines.add("# NSHM27 intraslab depth rediscretization sensitivity");
		lines.add("");
		lines.add("Both forecasts use the regional intraslab magnitude-frequency distribution from the branch-averaged "
				+"solution and the model-weighted average 3D PDF across declustering and smoothing choices. "
				+"The native PDF uses 10 km depth spacing. The rediscretized PDF uses the production NSHM27 depth bins "
				+"and preserves each horizontal cell's probability mass during redistribution. Both variants then use "
				+"the standard per-cell rate cutoff and normalize the retained PDF to preserve the regional MFD.");
		lines.add("");
		lines.add("At each ground-motion level, annual exceedance rates from branch-averaged crustal and interface sources "
				+"and AmSam volcanic sources are added to the annual exceedance rate from each slab variant. "
				+"The resulting total curves are inverted at 2% and 10% probabilities of exceedance in 50 years. "
				+"Hazard settings match the source-type calculations for Vs30 of "
				+SlabRediscretizationSensitivityScriptWriter.VS30+" m/s.");
		lines.add("");
		lines.add("Percent change is 100 × (rediscretized IML / native IML − 1). Positive values indicate an increase "
				+"after rediscretization. Near-land statistics use the buffered land mask from the source-type hazard report.");
		lines.add("");
		int tocIndex = lines.size();

		for (NSHM27_SeismicityRegions region : regions)
			plotRegion(region, jobRoot, resourcesDir, lines);

		lines.addAll(tocIndex, MarkdownUtils.buildTOC(lines, 2, 3));
		lines.add(tocIndex, "");
		lines.add(tocIndex, "## Table of Contents");
		MarkdownUtils.writeReadmeAndHTML(lines, reportDir);
		System.out.println("Wrote "+reportDir.getAbsolutePath());
	}

	private static void plotRegion(NSHM27_SeismicityRegions region, File jobRoot, File resourcesDir, List<String> lines)
			throws IOException {
		File referenceDir = SlabRediscretizationSensitivityScriptWriter.branchAveragedHazardDir(region, SourceType.TOTAL);
		GriddedRegion grid = GriddedRegion.fromFeature(Feature.read(new File(referenceDir, "gridded_region.geojson")));
		List<File> nonSlab = nonSlabArchives(region);
		File nativeSlab = slabArchive(jobRoot, region, DepthModel.NATIVE);
		File rediscretizedSlab = slabArchive(jobRoot, region, DepthModel.REDISCRETIZED);
		GriddedGeoDataSet landMask = MapSourceTypeDisagg.buildLandMask(grid);
		GeographicMapMaker mapMaker = new GeographicMapMaker(grid);
		mapMaker.setWritePDFs(true);
		mapMaker.setWriteGeoJSON(false);

		lines.add("## "+region.getName());
		lines.add("");
		lines.add("Branch-averaged solution `"+NSHM27_PaperPaths.getSolDir(region).getName()+"` on the "
				+grid.getNodeCount()+"-site, "+(float)grid.getSpacing()+"° hazard grid.");
		lines.add("");
		for (double period : SlabRediscretizationSensitivityScriptWriter.PERIODS) {
			String periodLabel = period == 0d ? "PGA" : "1 s SA";
			String periodPrefix = period == 0d ? "pga" : "sa_1s";
			System.out.println("Combining "+region+" "+periodLabel+" curves");
			TotalCurves totals = combineCurves(grid, period, nonSlab, nativeSlab, rediscretizedSlab);
			for (ReturnPeriods rp : SolHazardMapCalc.MAP_RPS) {
				GriddedGeoDataSet nativeMap = SolHazardMapCalc.buildMap(totals.nativeDepths, grid, rp);
				GriddedGeoDataSet rediscretizedMap = SolHazardMapCalc.buildMap(totals.rediscretized, grid, rp);
				GriddedGeoDataSet change = new GriddedGeoDataSet(grid);
				for (int i=0; i<change.size(); i++) {
					double nativeIML = nativeMap.get(i);
					change.set(i, nativeIML > 0d ? 100d*(rediscretizedMap.get(i)/nativeIML - 1d) : Double.NaN);
				}
				ChangeStats all = changeStats(change, null);
				ChangeStats land = changeStats(change, landMask);
				double maxChange = Math.max(1d, Math.ceil(Math.max(Math.abs(all.min), Math.abs(all.max))));
				double maxIML = Math.max(nativeMap.getMaxZ(), rediscretizedMap.getMaxZ());
				CPT imlCPT = GMT_CPT_Files.SEQUENTIAL_BATLOW_UNIFORM.instance().rescale(0d, maxIML);
				CPT changeCPT = GMT_CPT_Files.DIVERGING_VIK_UNIFORM.instance().rescale(-maxChange, maxChange);
				changeCPT.setNanColor(Color.WHITE);

				String label = periodLabel+", "+rp.label;
				String prefix = region.name().toLowerCase(Locale.ROOT)+"_"+periodPrefix+"_"+rp.name().toLowerCase(Locale.ROOT);
				lines.add("### "+label);
				lines.add("");
				TableBuilder maps = MarkdownUtils.tableBuilder();
				maps.addLine("Native depths", "Rediscretized depths", "Change in total hazard");
				maps.addLine(plot(mapMaker, resourcesDir, prefix+"_native", nativeMap, imlCPT, label+" (g)"),
						plot(mapMaker, resourcesDir, prefix+"_rediscretized", rediscretizedMap, imlCPT, label+" (g)"),
						plot(mapMaker, resourcesDir, prefix+"_change", change, changeCPT, "Change in "+label+" (%)"));
				lines.addAll(maps.build());
				lines.add("");
				TableBuilder stats = MarkdownUtils.tableBuilder();
				stats.addLine("Sites", "Count", "Min", "Mean", "Mean absolute", "Max");
				addStats(stats, "All", all);
				addStats(stats, "Near land", land);
				lines.addAll(stats.build());
				lines.add("");
			}
		}
	}

	private static List<File> nonSlabArchives(NSHM27_SeismicityRegions region) {
		List<File> archives = new ArrayList<>();
		for (SourceType type : SourceType.forRegion(region)) {
			if (type != SourceType.TOTAL && type != SourceType.SLAB) {
				File dir = SlabRediscretizationSensitivityScriptWriter.branchAveragedHazardDir(region, type);
				archives.add(curvesArchive(dir, type.disaggBackgroundOption(region)));
			}
		}
		return archives;
	}

	private static File slabArchive(File jobRoot, NSHM27_SeismicityRegions region, DepthModel model) {
		return curvesArchive(new File(jobRoot, model.directoryName(region)), IncludeBackgroundOption.ONLY);
	}

	private static File curvesArchive(File dir, IncludeBackgroundOption background) {
		File archive = new File(dir, "results_hazard_"+background.name()+"_curves.zip");
		Preconditions.checkState(archive.isFile(), "Missing hazard curves archive: %s", archive.getAbsolutePath());
		return archive;
	}

	private record CurveInput(File archive, CSVReader reader) {}

	private record TotalCurves(DiscretizedFunc[] nativeDepths, DiscretizedFunc[] rediscretized) {}

	private static TotalCurves combineCurves(GriddedRegion grid, double period, List<File> nonSlab,
			File nativeSlab, File rediscretizedSlab) throws IOException {
		String csvName = SolHazardMapCalc.getCSV_FileName("curves", period);
		int sites = grid.getNodeCount();
		DiscretizedFunc[] nativeTotals = new DiscretizedFunc[sites];
		DiscretizedFunc[] rediscretizedTotals = new DiscretizedFunc[sites];
		try (Closer closer = Closer.create()) {
			List<CurveInput> other = new ArrayList<>();
			for (File archive : nonSlab)
				other.add(openCurves(closer, archive, csvName));
			CurveInput nativeInput = openCurves(closer, nativeSlab, csvName);
			CurveInput rediscretizedInput = openCurves(closer, rediscretizedSlab, csvName);
			List<CurveInput> all = new ArrayList<>(other);
			all.add(nativeInput);
			all.add(rediscretizedInput);

			double[] imls = readIMLs(nativeInput);
			for (CurveInput input : all)
				if (input != nativeInput)
					checkIMLs(input, imls);

			double[] otherProbabilities = new double[imls.length];
			for (int site=0; site<sites; site++) {
				Location location = grid.getLocation(site);
				Arrays.fill(otherProbabilities, 0d);
				for (CurveInput input : other)
					combineAtSite(input, site, location, otherProbabilities);
				double[] nativeProbabilities = otherProbabilities.clone();
				combineAtSite(nativeInput, site, location, nativeProbabilities);
				nativeTotals[site] = new LightFixedXFunc(imls, nativeProbabilities);
				double[] rediscretizedProbabilities = otherProbabilities.clone();
				combineAtSite(rediscretizedInput, site, location, rediscretizedProbabilities);
				rediscretizedTotals[site] = new LightFixedXFunc(imls, rediscretizedProbabilities);
			}
			for (CurveInput input : all)
				Preconditions.checkState(input.reader.read() == null, "Extra curve rows in %s", input.archive);
		}
		return new TotalCurves(nativeTotals, rediscretizedTotals);
	}

	private static CurveInput openCurves(Closer closer, File archive, String csvName) throws IOException {
		ZipFile zip = closer.register(new ZipFile(archive));
		ZipEntry entry = zip.getEntry(csvName);
		if (entry == null)
			entry = zip.getEntry(csvName+".gz");
		Preconditions.checkNotNull(entry, "Missing %s[.gz] in %s", csvName, archive);
		InputStream input = zip.getInputStream(entry);
		if (entry.getName().endsWith(".gz"))
			input = new GZIPInputStream(input);
		return new CurveInput(archive, closer.register(new CSVReader(input)));
	}

	private static double[] readIMLs(CurveInput input) {
		Row header = input.reader.read();
		Preconditions.checkNotNull(header, "Empty hazard curves in %s", input.archive);
		Preconditions.checkState(header.columns() > 4, "Invalid hazard curve header in %s", input.archive);
		double[] imls = new double[header.columns()-3];
		for (int i=0; i<imls.length; i++)
			imls[i] = header.getDouble(i+3);
		return imls;
	}

	private static void checkIMLs(CurveInput input, double[] imls) {
		double[] actual = readIMLs(input);
		Preconditions.checkState(Arrays.equals(actual, imls), "IML grid mismatch in %s", input.archive);
	}

	private static void combineAtSite(CurveInput input, int site, Location location, double[] probabilities) {
		Row row = input.reader.read();
		Preconditions.checkState(row != null && row.columns() == probabilities.length+3 && row.getInt(0) == site,
				"Expected hazard curve at site %s in %s", site, input.archive);
		Location rowLocation = new Location(row.getDouble(1), row.getDouble(2));
		Preconditions.checkState(LocationUtils.areSimilar(rowLocation, location),
				"Location mismatch at site %s in %s: %s != %s", site, input.archive, rowLocation, location);
		for (int i=0; i<probabilities.length; i++) {
			double p = row.getDouble(i+3);
			Preconditions.checkState(p >= 0d && p <= 1d, "Invalid probability %s at site %s in %s", p, site, input.archive);
			// Equivalent to adding Poisson rates, with no subtraction from one at small probabilities.
			probabilities[i] += (1d - probabilities[i])*p;
		}
	}

	private static String plot(GeographicMapMaker mapMaker, File resourcesDir, String prefix, GriddedGeoDataSet data,
			CPT cpt, String label) throws IOException {
		mapMaker.plotXYZData(data, cpt, label);
		mapMaker.plot(resourcesDir, prefix, " ");
		return "![Map](resources/"+prefix+".png)";
	}

	private record ChangeStats(int count, double min, double mean, double meanAbsolute, double max) {}

	private static ChangeStats changeStats(GriddedGeoDataSet change, GriddedGeoDataSet mask) {
		double min = Double.POSITIVE_INFINITY;
		double max = Double.NEGATIVE_INFINITY;
		double sum = 0d;
		double sumAbsolute = 0d;
		int count = 0;
		for (int i=0; i<change.size(); i++) {
			double value = change.get(i);
			if (Double.isFinite(value) && (mask == null || mask.get(i) == 1d)) {
				min = Math.min(min, value);
				max = Math.max(max, value);
				sum += value;
				sumAbsolute += Math.abs(value);
				count++;
			}
		}
		Preconditions.checkState(count > 0, "No valid comparison sites");
		return new ChangeStats(count, min, sum/count, sumAbsolute/count, max);
	}

	private static void addStats(TableBuilder table, String label, ChangeStats stats) {
		table.addLine(label, stats.count+"", percent(stats.min), percent(stats.mean), percent(stats.meanAbsolute),
				percent(stats.max));
	}

	private static String percent(double value) {
		return String.format(Locale.ROOT, "%.3f%%", value);
	}
}
