package scratch.kevin.nshm27.figures;

import org.opensha.commons.data.WeightedList;
import org.opensha.commons.data.WeightedValue;
import org.opensha.commons.data.function.EvenlyDiscretizedFunc;
import org.opensha.sha.earthquake.faultSysSolution.util.FaultSysTools;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_RegionLoader.NSHM27_SeismicityRegions;
import org.opensha.sha.magdist.GutenbergRichterMagFreqDist;
import org.opensha.sha.magdist.IncrementalMagFreqDist;
import org.opensha.sha.magdist.SummedMagFreqDist;

import com.google.common.base.Preconditions;

public class PriorModelMFDLoader2012 {
	
	public static IncrementalMagFreqDist getInterfaceIncremental(NSHM27_SeismicityRegions region, EvenlyDiscretizedFunc refMFD) {
		WeightedList<Double> mmaxs;
		double b;
		double cml7;
		String name;
		
		switch (region) {
		case AMSAM:
			mmaxs = WeightedList.of(new WeightedValue<>(8.5d, 0.5d), new WeightedValue<>(9d, 0.5d));
			b = 0.87;
			// full rate, but that goes from 15 south down to 35 south
			// uniform rate along strike
			cml7 = 0.2;
			// our model goes from 15 south to 24 south
			// rescale accordingly
			System.out.println("AmSam original M>7 rate:\t"+(float)cml7);
			double scalar = (24d-15d)/(35d-15d);
			System.out.println("AmSam scalar:\t"+(float)scalar);
			cml7 *= scalar;
			System.out.println("AmSam updated M>7 rate:\t"+(float)cml7);
			name = "Petersen et al. (2012)*";
			break;
		case GNMI:
			mmaxs = WeightedList.of(new WeightedValue<>(8d, 0.8d), new WeightedValue<>(9d, 0.2d));
			b = 1.06;
			cml7 = 0.0255;
			name = "Mueller et al. (2012)";
			break;
		default:
			throw new IllegalArgumentException("Unexpected value: " + region);
		};
		Preconditions.checkState(mmaxs.isNormalized());
		
		SummedMagFreqDist ret = new SummedMagFreqDist(refMFD.getMinX(), refMFD.getMaxX(), refMFD.size());
		
		int bin7 = refMFD.getClosestXIndex(7.01);
		
		for (int n=0; n<mmaxs.size(); n++) {
			double mmax = mmaxs.getValue(n);
			double weight = mmaxs.getWeight(n);
			
			int mmaxBin = refMFD.getClosestXIndex(mmax-0.01);
			EvenlyDiscretizedFunc refTrimmed = new EvenlyDiscretizedFunc(refMFD.getMinX(), mmaxBin+1, refMFD.getDelta());
			Preconditions.checkState((float)refTrimmed.getDelta() == (float)refMFD.getDelta());
			GutenbergRichterMagFreqDist gr = new GutenbergRichterMagFreqDist(b, 1d, refTrimmed.getMinX(), refTrimmed.getMaxX(), refTrimmed.size());
			Preconditions.checkState((float)gr.getMaxX() == (float)refMFD.getX(mmaxBin));
			Preconditions.checkState((float)gr.getDelta() == (float)refMFD.getDelta());
			
			gr.scaleToCumRate(bin7, cml7);
//			System.out.println(gr);
			ret.addIncrementalMagFreqDist(gr, weight);
		}
		
		ret.setName(name);
		
		return ret;
	}

	public static void main(String[] args) {
		EvenlyDiscretizedFunc refMFD = FaultSysTools.initEmptyMFD(5d, 9.01);
		double[] mmins = {6d, 7d, 8d};
		
		for (NSHM27_SeismicityRegions region : NSHM27_SeismicityRegions.values()) {
			IncrementalMagFreqDist incr = getInterfaceIncremental(region, refMFD);
			EvenlyDiscretizedFunc cml = incr.getCumRateDistWithOffset();
			
			System.out.println(region.getShortName());
			for (double mmin : mmins) {
				int index = cml.getClosestXIndex(mmin);
				double rate = cml.getY(index);
				double ri = 1d/rate;
				System.out.println("M>"+(int)mmin+":\t"+(float)rate+"\t("+(float)ri+" yrs)");
			}
		}
	}

}
