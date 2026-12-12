package scratch.kevin.nshm27.figures;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;

import org.apache.commons.cli.CommandLine;
import org.apache.commons.cli.Options;
import org.opensha.commons.data.xyzw.GriddedGeoDepthValueDataSet;
import org.opensha.commons.geo.GriddedRegion;
import org.opensha.commons.geo.json.Feature;
import org.opensha.sha.earthquake.faultSysSolution.FaultSystemSolution;
import org.opensha.sha.earthquake.faultSysSolution.modules.GridSourceList;
import org.opensha.sha.earthquake.faultSysSolution.modules.GridSourceList.GriddedRupture;
import org.opensha.sha.earthquake.faultSysSolution.mpj.HPCConfig;
import org.opensha.sha.earthquake.faultSysSolution.mpj.HazardConfig;
import org.opensha.sha.earthquake.faultSysSolution.mpj.MPJ_BranchAveragedHazardScriptWriter;
import org.opensha.sha.earthquake.faultSysSolution.mpj.MPJ_BranchAveragedHazardScriptWriter.SupersamplingMode;
import org.opensha.sha.earthquake.faultSysSolution.mpj.RunConfig;
import org.opensha.sha.earthquake.faultSysSolution.util.FaultSysTools;
import org.opensha.sha.earthquake.param.IncludeBackgroundOption;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.NSHM27_GridSourceBuilder;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_DeclusteringAlgorithms;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_SeisSmoothingAlgorithms;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_InversionScriptWriter;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_RegionLoader.NSHM27_SeismicityRegions;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_SeisPDF_Loader;
import org.opensha.sha.faultSurface.utils.ptSrcCorr.PointSourceDistanceCorrections;
import org.opensha.sha.magdist.IncrementalMagFreqDist;
import org.opensha.sha.util.TectonicRegionType;

import com.google.common.base.Preconditions;

import scratch.kevin.nshm27.figures.NSHM27_SourceTypeHazardScriptWriter.SourceType;

/** Prepares paired slab-only solutions and MPJ jobs for the depth-rediscretization study. */
public class SlabRediscretizationSensitivityScriptWriter {

	static final NSHM27_SeismicityRegions[] REGIONS = { NSHM27_SeismicityRegions.GNMI, NSHM27_SeismicityRegions.AMSAM };
	static final double[] PERIODS = { 0d, 1d };
	static final int VS30 = 760;
	private static final TectonicRegionType SLAB = TectonicRegionType.SUBDUCTION_SLAB;
	private static final String SOLUTION_FILE = "solution_slab.zip";

	enum DepthModel {
		NATIVE("native"), REDISCRETIZED("rediscretized");

		private final String suffix;

		DepthModel(String suffix) {
			this.suffix = suffix;
		}

		String directoryName(NSHM27_SeismicityRegions region) {
			return NSHM27_PaperPaths.getSolDir(region).getName()+"-slab_rediscretization-"+suffix+"-vs"+VS30;
		}
	}

	static File branchAveragedHazardDir(NSHM27_SeismicityRegions region, SourceType type) {
		String sourceSuffix = type == SourceType.TOTAL ? "" : "-"+type.directoryToken;
		return new File(NSHM27_PaperPaths.INV_DIR,
				NSHM27_PaperPaths.getSolDir(region).getName()+"-ba_hazard"+sourceSuffix+"-vs"+VS30);
	}

	public static void main(String[] args) throws IOException {
		if (args.length == 0) {
			args = new String[] {
					"--local-dir", NSHM27_PaperPaths.INV_DIR.getAbsolutePath(),
					"--hpc-site", HPCConfig.HPCSite.USC_CARC_FMPJ.name(),
					"--remote-dir", "/project2/scec_608/kmilner/fss_inversions",
					"--nodes", "36",
					"--job-time-hours", "48"
			};
		}
		Options options = new Options();
		options.addOption(FaultSysTools.helpOption());
		HPCConfig.addOptions(options);
		options.addOption(null, "region", true, "Prepare just GNMI or AMSAM. The default prepares both.");
		CommandLine cmd = FaultSysTools.parseOptions(options, args, SlabRediscretizationSensitivityScriptWriter.class);
		HPCConfig hpc = HPCConfig.builder(cmd).build();
		Files.createDirectories(hpc.localMainDir().toPath());
		NSHM27_SeismicityRegions[] regions = cmd.hasOption("region")
				? new NSHM27_SeismicityRegions[] { NSHM27_SeismicityRegions.valueOf(cmd.getOptionValue("region")) }
				: REGIONS;
		for (NSHM27_SeismicityRegions region : regions)
			prepareRegion(region, hpc);
	}

	private static void prepareRegion(NSHM27_SeismicityRegions region, HPCConfig hpc) throws IOException {
		File regionFile = new File(branchAveragedHazardDir(region, SourceType.TOTAL), "gridded_region.geojson");
		GriddedRegion hazardRegion = GriddedRegion.fromFeature(Feature.read(regionFile));
		HazardConfig hazard = HazardConfig.builder()
				.region(hazardRegion)
				.sigmaTruncation(3d)
				.gmpe(SLAB, NSHM27_InversionScriptWriter.GMM_SLAB)
				.vs30((double)VS30)
				.periods(PERIODS)
				.writeCurves(true)
				.build();

		FaultSystemSolution branchAveraged = NSHM27_PaperPaths.getSolution(region);
		IncrementalMagFreqDist slabMFD = sumSlabMFD((GridSourceList)branchAveraged.getGridSourceProvider());
		System.out.println(region+" branch-averaged slab M>=5 rate: "+slabMFD.getCumRate(slabMFD.getClosestXIndex(5.05)));
		GriddedGeoDepthValueDataSet slabPDF = NSHM27_SeisPDF_Loader.load3D(region, SLAB,
				NSHM27_DeclusteringAlgorithms.AVERAGE, NSHM27_SeisSmoothingAlgorithms.AVERAGE);
		double[] rediscretizedDepths = Preconditions.checkNotNull(NSHM27_GridSourceBuilder.SLAB_DEPTH_REDISCRETIZATION,
				"Production slab depths are required for the rediscretized model").clone();
		MPJ_BranchAveragedHazardScriptWriter writer = new MPJ_BranchAveragedHazardScriptWriter();

		// Both jobs use ONLY. The branch-averaged non-slab sources are supplied as precomputed curves in stage two.
		FaultSystemSolution slabOnly = new FaultSystemSolution(branchAveraged.getRupSet(), branchAveraged.getRateForAllRups());
		for (DepthModel model : DepthModel.values()) {
			GridSourceList slabSources = NSHM27_GridSourceBuilder.buildIntraslabGridSourceList(region, slabMFD, slabPDF,
					model == DepthModel.REDISCRETIZED ? rediscretizedDepths : null);
			IncrementalMagFreqDist actualMFD = sumSlabMFD(slabSources);
			for (int i=0; i<slabMFD.size(); i++) {
				double magnitude = slabMFD.getX(i);
				double expected = slabMFD.getY(i);
				double actual = actualMFD.getY(actualMFD.getClosestXIndex(magnitude));
				Preconditions.checkState(Math.abs(actual - expected) <= 1e-6*expected,
						"%s %s changed the annual rate at M=%s from %s to %s", region, model, magnitude, expected, actual);
			}
			slabOnly.setGridSourceProvider(slabSources);
			String directoryName = model.directoryName(region);
			File jobDir = new File(hpc.localMainDir(), directoryName);
			Files.createDirectories(jobDir.toPath());
			slabOnly.write(new File(jobDir, SOLUTION_FILE));

			writer.writeScripts(MPJ_BranchAveragedHazardScriptWriter.Request.builder()
					.run(RunConfig.builder().directoryName(directoryName).build())
					.hpc(hpc)
					.hazard(hazard)
					.solutionFileName(SOLUTION_FILE)
					.backgroundOptions(IncludeBackgroundOption.ONLY)
					.supersamplingMode(SupersamplingMode.FULL)
					.distanceCorrection(PointSourceDistanceCorrections.NSHM_2013)
					.tectonicRegionTypes(SLAB)
					.build());
		}
	}

	private static IncrementalMagFreqDist sumSlabMFD(GridSourceList sources) {
		Preconditions.checkState(sources.getTectonicRegionTypes().contains(SLAB), "Solution has no slab sources");
		IncrementalMagFreqDist reference = sources.getRefMFD();
		IncrementalMagFreqDist mfd = new IncrementalMagFreqDist(reference.getMinX(), reference.size(), reference.getDelta());
		for (int i=0; i<sources.getNumLocations(); i++) {
			for (GriddedRupture rupture : sources.getRuptures(SLAB, i)) {
				double magnitude = rupture.properties.magnitude;
				int bin = mfd.getClosestXIndex(magnitude);
				Preconditions.checkState((float)magnitude == (float)mfd.getX(bin), "Unmapped slab magnitude %s", magnitude);
				mfd.add(bin, rupture.rate);
			}
		}
		return mfd;
	}
}
