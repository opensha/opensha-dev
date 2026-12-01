package scratch.kevin.nshm23;

import java.io.File;
import java.io.IOException;

import org.opensha.commons.geo.Location;
import org.opensha.commons.geo.Region;
import org.opensha.commons.gui.plot.GeographicMapMaker;
import org.opensha.commons.mapping.gmt.elements.GMT_CPT_Files;
import org.opensha.commons.util.cpt.CPT;
import org.opensha.sha.earthquake.faultSysSolution.FaultSystemSolution;

public class SoCalM7MediaFigure {

	public static void main(String[] args) throws IOException {
		FaultSystemSolution fss = FaultSystemSolution.load(new File("/home/kevin/OpenSHA/fss_inversions/"
				+ "2024_02_02-nshm23_branches-WUS_FM_v3/results_WUS_FM_v3_branch_averaged.zip"));
		File outputDir = new File("/home/kevin/Documents/USGS/2026_11-la_faults_media");
		
		Region reg = new Region(new Location(32.4, -122), new Location(36, -115));
		
		GeographicMapMaker mapMaker = new GeographicMapMaker(reg, fss.getRupSet().getFaultSectionDataList());
		
		mapMaker.setFillSurfaces(true);
		mapMaker.setFillVerticalSurfaces(false);
		mapMaker.setPlotOutlinesForFilledSurfaces(false);
		mapMaker.setSectOutlineChar(null);
		mapMaker.setColorTracesForFilledSurfaces(true);
		
		double[] rates = fss.calcParticRateForAllSects(7d, Double.POSITIVE_INFINITY);
		CPT cpt = GMT_CPT_Files.SEQUENTIAL_LAJOLLA_UNIFORM.instance().rescale(-6d, -2d);
		cpt.setLog10(true);
		
		mapMaker.plotSectScalars(S->rates[S.getSectionId()], cpt, "M≥ participation rate");
		
		mapMaker.setPrintSizingDefault(true);
		mapMaker.setDefaultPrintDPI(300);
		mapMaker.plot(outputDir, "m7_map", " ");
		
		mapMaker.setRegion(GeographicMapMaker.buildBufferedRegion(fss.getRupSet().getFaultSectionDataList()));
		mapMaker.plot(outputDir, "m7_map_all", " ");
	}

}
