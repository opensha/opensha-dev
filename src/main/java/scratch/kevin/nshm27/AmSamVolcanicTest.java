package scratch.kevin.nshm27;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;

import org.apache.commons.math3.util.Precision;
import org.opensha.commons.calc.magScalingRelations.magScalingRelImpl.WC1994_MagLengthRelationship;
import org.opensha.commons.data.xyz.GriddedGeoDataSet;
import org.opensha.commons.geo.BorderType;
import org.opensha.commons.geo.GriddedRegion;
import org.opensha.commons.geo.Location;
import org.opensha.commons.geo.LocationList;
import org.opensha.commons.geo.Region;
import org.opensha.commons.geo.json.Feature;
import org.opensha.sha.earthquake.faultSysSolution.FaultSystemSolution;
import org.opensha.sha.earthquake.faultSysSolution.modules.GridSourceList;
import org.opensha.sha.earthquake.faultSysSolution.modules.GridSourceList.GriddedRupture;
import org.opensha.sha.earthquake.faultSysSolution.modules.GridSourceList.GriddedRuptureProperties;
import org.opensha.sha.earthquake.faultSysSolution.mpj.HPCConfig;
import org.opensha.sha.earthquake.faultSysSolution.mpj.HazardConfig;
import org.opensha.sha.earthquake.faultSysSolution.mpj.MPJ_BranchAveragedHazardScriptWriter;
import org.opensha.sha.earthquake.faultSysSolution.mpj.MPJ_BranchAveragedHazardScriptWriter.SupersamplingMode;
import org.opensha.sha.earthquake.faultSysSolution.mpj.RunConfig;
import org.opensha.sha.earthquake.param.IncludeBackgroundOption;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.NSHM27_GridSourceBuilder;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_InversionScriptWriter;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_RegionLoader.NSHM27_SeismicityRegions;
import org.opensha.sha.faultSurface.utils.ptSrcCorr.PointSourceDistanceCorrections;
import org.opensha.sha.imr.AttenRelRef;
import org.opensha.sha.util.TectonicRegionType;

import com.google.common.base.Preconditions;

import scratch.kevin.nshm27.figures.NSHM27_PaperPaths;

/**
 * Adds a uniform volcanic source population to the AmSam branch-averaged solution and writes the CARC hazard jobs.
 */
public class AmSamVolcanicTest {

	private static final TectonicRegionType VOLCANIC = TectonicRegionType.VOLCANIC;
	private static final AttenRelRef VOLCANIC_GMM = AttenRelRef.USGS_HAWAII_2021_SHALLOW;
	private static final double TOTAL_ANNUAL_RATE = 0.090;
	private static final double[] MAGNITUDES = { 5.05, 5.15, 5.25, 5.35 };
	private static final int VS30 = 760;

	public static void main(String[] args) throws IOException {
		Preconditions.checkArgument(args.length <= 1, "Usage: AmSamVolcanicTest [local-output-parent]");
		File localOutputParent = args.length == 0 ? NSHM27_PaperPaths.INV_DIR : new File(args[0]);
		File baselineSolution = NSHM27_PaperPaths.getSolFile(NSHM27_SeismicityRegions.AMSAM);
		String baselineName = baselineSolution.getParentFile().getName()+"-ba_hazard-vs"+VS30;
		File baselineDir = new File(NSHM27_PaperPaths.INV_DIR, baselineName);
		GriddedRegion hazardRegion = GriddedRegion.fromFeature(
				Feature.read(new File(baselineDir, "gridded_region.geojson")));

		FaultSystemSolution solution = FaultSystemSolution.load(baselineSolution);
		addVolcanicSources(solution);

		String runName = baselineName+"-volcanicTest";
		File outputDir = new File(localOutputParent, runName);
		Files.createDirectories(outputDir.toPath());
		File outputSolution = new File(outputDir, baselineSolution.getName());
		solution.write(outputSolution);
		System.out.println("Wrote "+outputSolution.getAbsolutePath());

		writeHazardScripts(localOutputParent, runName, outputSolution.getName(), hazardRegion);
	}

	private static void writeHazardScripts(File localOutputParent, String runName, String solutionName,
			GriddedRegion hazardRegion) throws IOException {
		HPCConfig hpc = HPCConfig.builder(HPCConfig.HPCSite.USC_CARC_FMPJ)
				.localMainDir(localOutputParent)
				.remoteMainDir(new File("/project2/scec_608/kmilner/fss_inversions"))
				.nodes(36)
				.jobTimeHours(48d)
				.build();
		HazardConfig hazard = HazardConfig.builder()
				.region(hazardRegion)
				.sigmaTruncation(3d)
				.gmpe(NSHM27_InversionScriptWriter.GMM_ACTIVE)
				.gmpe(NSHM27_InversionScriptWriter.GMM_INTERFACE)
				.gmpe(NSHM27_InversionScriptWriter.GMM_SLAB)
				.gmpe(VOLCANIC_GMM)
				.vs30((double) VS30)
				.periods(0d, 0.2d, 1d, 5d)
				.writeCurves(true)
				.build();
		MPJ_BranchAveragedHazardScriptWriter.Request request = MPJ_BranchAveragedHazardScriptWriter.Request.builder()
				.run(RunConfig.builder().directoryName(runName).build())
				.hpc(hpc)
				.hazard(hazard)
				.solutionFileName(solutionName)
				.backgroundOptions(IncludeBackgroundOption.EXCLUDE, IncludeBackgroundOption.ONLY,
						IncludeBackgroundOption.INCLUDE)
				// Run INCLUDE after the two distributed jobs so it can combine their curves.
				.singleNodeIncludeWhenWritingAllBackgroundOptions(true)
				.supersamplingMode(SupersamplingMode.FULL)
				.distanceCorrection(PointSourceDistanceCorrections.NSHM_2013)
				.build();
		new MPJ_BranchAveragedHazardScriptWriter().writeScripts(request);
	}

	private static void addVolcanicSources(FaultSystemSolution solution) throws IOException {
		GridSourceList original = solution.requireModule(GridSourceList.class);
		Preconditions.checkState(!original.getTectonicRegionTypes().contains(VOLCANIC),
				"The input solution already contains volcanic sources");
		GriddedRegion sourceRegion = Preconditions.checkNotNull(original.getGriddedRegion(),
				"The input grid source list must have a gridded region");
		GridSourceList volcanic = buildVolcanicSources(sourceRegion);
		solution.setGridSourceProvider(GridSourceList.combine(sourceRegion, original, volcanic));
	}

	private static GridSourceList buildVolcanicSources(GriddedRegion gridRegion) throws IOException {
		LocationList border = LocationList.of(
				new Location(-14.01067706992236, 360d - 173.2345287261491),
				new Location(-15.11117180477723, 360d - 169.4327058178779),
				new Location(-13.72244799458922, 360d - 168.9895189881471),
				new Location(-12.58634589143259, 360d - 172.805428118288));
		Region polygon = new Region(border, BorderType.MERCATOR_LINEAR);
		List<Integer> volcanicNodes = new ArrayList<>();
		List<List<GriddedRupture>> ruptures = new ArrayList<>(gridRegion.getNodeCount());
		for (int i = 0; i < gridRegion.getNodeCount(); i++) {
			ruptures.add(List.of());
			if (polygon.contains(gridRegion.getLocation(i)))
				volcanicNodes.add(i);
		}
		Preconditions.checkState(!volcanicNodes.isEmpty(), "The volcanic polygon contains no source grid nodes");

		GriddedGeoDataSet bathymetry = NSHM27_GridSourceBuilder.loadBathymetry(NSHM27_SeismicityRegions.AMSAM);
		WC1994_MagLengthRelationship wc94 = new WC1994_MagLengthRelationship();
		double rate = TOTAL_ANNUAL_RATE / volcanicNodes.size() / MAGNITUDES.length;
		for (int i : volcanicNodes) {
			Location location = gridRegion.getLocation(i);
			int bathyIndex = bathymetry.indexOf(location);
			Preconditions.checkState(bathyIndex >= 0, "No bathymetry at source grid node %s", location);
			double bathyDepth = bathymetry.get(bathyIndex);
			Preconditions.checkState(Double.isFinite(bathyDepth), "Non-finite bathymetry at %s", location);
			double zTor = 10d + Math.max(0d, Precision.round(bathyDepth, 0));
			List<GriddedRupture> nodeRuptures = new ArrayList<>(MAGNITUDES.length);
			for (double magnitude : MAGNITUDES) {
				// Use the same WC94 all-mechanism length relation as the NSHM27 crustal grid converter.
				double length = wc94.getMedianLength(magnitude);
				double zBot = zTor + Math.min(length, 10d);
				GriddedRuptureProperties properties = new GriddedRuptureProperties(magnitude, 0d, 90d,
						Double.NaN, null, zTor, zBot, length, Double.NaN, Double.NaN, VOLCANIC);
				nodeRuptures.add(new GriddedRupture(i, location, properties, rate));
			}
			ruptures.set(i, nodeRuptures);
		}
		System.out.printf("Added %d volcanic ruptures across %d nodes, total rate %.3f/yr%n",
				volcanicNodes.size() * MAGNITUDES.length, volcanicNodes.size(), TOTAL_ANNUAL_RATE);
		return new GridSourceList.Precomputed(gridRegion, VOLCANIC, ruptures);
	}
}
