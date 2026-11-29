package scratch.ned.longTermTD2027;

import java.awt.Color;
import java.io.BufferedReader;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.nio.charset.Charset;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Random;
import java.util.TreeMap;

import com.google.common.io.Files;

import org.apache.commons.lang3.StringUtils;
import org.apache.commons.math3.distribution.GammaDistribution;
import org.apache.commons.math3.random.RandomDataGenerator;
import org.apache.commons.math3.stat.correlation.PearsonsCorrelation;
import org.apache.commons.math3.stat.descriptive.DescriptiveStatistics;
import org.jfree.data.Range;
import org.opensha.commons.calc.FaultMomentCalc;
import org.opensha.commons.data.TimeSpan.DurationUnits;
import org.opensha.commons.data.function.ArbDiscrEmpiricalDistFunc_3D;
import org.opensha.commons.data.function.DefaultXY_DataSet;
import org.opensha.commons.data.function.EvenlyDiscretizedFunc;
import org.opensha.commons.data.function.HistogramFunction;
import org.opensha.commons.data.function.IntegerPDF_FunctionSampler;
import org.opensha.commons.data.function.XY_DataSet;
import org.opensha.commons.data.uncertainty.UncertainArbDiscFunc;
import org.opensha.commons.data.uncertainty.UncertaintyBoundType;
import org.opensha.commons.eq.MagUtils;
import org.opensha.commons.gui.plot.GeographicMapMaker;
import org.opensha.commons.gui.plot.PlotCurveCharacterstics;
import org.opensha.commons.gui.plot.PlotLineType;
import org.opensha.commons.gui.plot.PlotSymbol;
import org.opensha.commons.param.Parameter;
import org.opensha.commons.param.ParameterList;
import org.opensha.commons.util.ExceptionUtils;
import org.opensha.sha.earthquake.ProbEqkRupture;
import org.opensha.sha.earthquake.calc.ERF_Calculator;
import org.opensha.sha.earthquake.calc.recurInterval.EqkProbDistCalc;
import org.opensha.sha.earthquake.faultSysSolution.FaultSystemRupSet;
import org.opensha.sha.earthquake.faultSysSolution.FaultSystemSolution;
import org.opensha.sha.earthquake.faultSysSolution.erf.FaultSysSolERF_Calc;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.AperiodicityModel;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.AperiodicityModels;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.FSS_ProbabilityModel;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.FSS_ProbabilityModels;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.HistoricalOpenInterval;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.RenewalModels;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.TimeDepFaultSystemSolutionERF;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.TimeDepUtils;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.UCERF3_ProbabilityModel;
import org.opensha.sha.earthquake.faultSysSolution.erf.td.WG02_ProbabilityModel;
import org.opensha.sha.earthquake.faultSysSolution.inversion.constraints.impl.UncertainDataConstraint.SectMappedUncertainDataConstraint;
import org.opensha.sha.earthquake.faultSysSolution.modules.PaleoseismicConstraintData;
import org.opensha.sha.earthquake.faultSysSolution.modules.RupSetTectonicRegimes;
import org.opensha.sha.earthquake.param.IncludeBackgroundOption;
import org.opensha.sha.earthquake.param.IncludeBackgroundParam;
import org.opensha.sha.earthquake.param.MagDependentAperiodicityOptions;
import org.opensha.sha.earthquake.param.MagDependentAperiodicityParam;
import org.opensha.sha.earthquake.param.ProbabilityModelOptions;
import org.opensha.sha.earthquake.param.ProbabilityModelParam;
import org.opensha.sha.faultSurface.FaultSection;
import org.opensha.sha.magdist.IncrementalMagFreqDist;
import org.opensha.sha.magdist.SummedMagFreqDist;
import org.opensha.sha.util.TectonicRegionType;
import org.opensha.sha.faultSurface.RuptureSurface;

import scratch.UCERF3.erf.FaultSystemSolutionERF;
import scratch.UCERF3.erf.utils.ProbModelsPlottingUtils;
import scratch.UCERF3.erf.utils.ProbabilityModelsCalc.RenewalModelType;
import scratch.UCERF3.inversion.InversionFaultSystemRupSet;
import scratch.ned.nshm23.PoissonRateFromNinT_Calc;

public class LongTermTD_Simulator {
	
	final static double MILLISEC_PER_YEAR = DurationUnits.YEARS.toMillis(1d);

	
	/**
	 * This is the version before plotting was separated out.  This can be deleted.
	 * 
	 */
	public static void simulateEventsOLD(TimeDepFaultSystemSolutionERF erf, String inputTimeSinceLastMillisFileName, String outputTimesinceLastMillisFileName, 
			double numYears, File resultsDir, long randomSeed, boolean verbose, boolean makePlots, double timeStepYrs) {

		FSS_ProbabilityModel probModel = erf.getProbabilityModel();
		UCERF3_ProbabilityModel u3ProbModel = null;
		WG02_ProbabilityModel wgProbModel = null;
		boolean isPoisson = false;
		
		boolean aveRecurIntervals = true; 		// default value applied by WG02
		boolean aveNormTimeSinceLast = true;
		AperiodicityModel aperModel = null;
		if (probModel instanceof UCERF3_ProbabilityModel) {			// U3 calculation type
			u3ProbModel = (UCERF3_ProbabilityModel)probModel;
			aveRecurIntervals = u3ProbModel.getAveragingTypeChoice().isAveRI();
			aveNormTimeSinceLast = u3ProbModel.getAveragingTypeChoice().isAveNTS();
			aperModel = u3ProbModel.getAperiodicityModel();
		} else if (probModel instanceof WG02_ProbabilityModel) {
			wgProbModel = (WG02_ProbabilityModel)probModel;
			aperModel = wgProbModel.getAperiodicityModel();
		}
		else if (probModel instanceof FSS_ProbabilityModel.Poisson) {
			isPoisson = true;
		}
		else
			throw new RuntimeException("Unsupported type of FSS_ProbabilityModel: "+probModel.getName());
		
//		// can also do things via the parameter list
//		ParameterList probModelParams = probModel.getAdjustableParameters();
//		if (probModelParams.containsParameter(RenewalModels.PARAM_NAME))
//			probModelParams.setValue(RenewalModels.PARAM_NAME, RenewalModels.BPT);		

		FaultSystemSolution fltSysSolution=erf.getSolution();
		// this has zeros where events were filtered our by the ERF (mags too low); 
		double[] longTermRateOfFltSysRup = erf.getLongTermRateOfFltSysRupInERF(); // this can be different than what's in the FSS
		
		FaultSystemRupSet fltSysRupSet = fltSysSolution.getRupSet();
		int numRupsInFaultSystem = fltSysRupSet.getNumRuptures();
		int numSections = fltSysRupSet.getNumSections();

		
		double[] longTermPartRateForSectArray = probModel.getSectLongTermPartRates(); // this is a duplicate
		double[] sectionArea = fltSysRupSet.getAreaForAllSections();
		long[] dateOfLastForSect = probModel.getSectDOLE(); // this is a duplicate
		
		
		if(resultsDir != null)
			if(!resultsDir.exists()) 
				resultsDir.mkdir();
		
		File plotsDir = null;
		File otherPlotsDir = null;
		if(makePlots) {
			if(resultsDir == null)
				throw new RuntimeException ("Cannot save plots because resultsDir == null");
			plotsDir = new File(resultsDir, "plots");
			if(!plotsDir.exists()) plotsDir.mkdir();
			
			otherPlotsDir = new File(plotsDir, "otherPlots");
			if(!otherPlotsDir.exists()) otherPlotsDir.mkdir();
		}
		

		RandomDataGenerator randomDataSampler = new RandomDataGenerator();
		randomDataSampler.reSeed(randomSeed);  // for reproducibility; this is for the next event time
		Random random = new Random(randomSeed);  // this is for the nth rup sampler
		
//		ProbabilityModelOptions probType = (ProbabilityModelOptions)erf.getParameter(ProbabilityModelParam.NAME).getValue();

		String tempString1 = "\t"+erf.getAdjustableParameterList().getParameterListMetadataString();
		String tempString2 = "\n\t"+erf.getAdjustableParameterList().getParameter(
				TimeDepFaultSystemSolutionERF.PROB_MODEL_PARAM_NAME).getValue().toString();
		String erfParamMetadataString = tempString1.replace(";", "\n\t")+tempString2.replace(";", "\n\t");
		String infoString="";
		
		if(resultsDir != null) {
			infoString = "Information for simulation results in this directory ("+resultsDir+")\n\n"+
					"inputTimeSinceLastMillisFileName = "+inputTimeSinceLastMillisFileName+"\n\n"+
					"outputTimesinceLastMillisFileName = "+outputTimesinceLastMillisFileName+"\n\n"+
					"simulation duration = "+numYears+" (years)\n\n"+
					"randomSeed = "+randomSeed+"\n\n"+
					"ERF Parameters:\n\n";
			infoString += erfParamMetadataString;
			
//			System.out.println("Full ERF metadata string:\t"+erf.getAdjustableParameterList().getParameterListMetadataString());
//			System.out.println("Prob model metadata string:\t"+erf.getAdjustableParameterList().getParameter(
//					TimeDepFaultSystemSolutionERF.PROB_MODEL_PARAM_NAME).getValue().toString());

			
//			for(Parameter param:erf.getAdjustableParameterList()) {
//				String valueString = "null";
//				if(param.getValue() != null) valueString=param.getValue().toString();
//				infoString += "\t"+param.getName()+" = "+valueString+"\n";//+param.getValue().toString()+"\n";
//			}
//			infoString += "\tTimespan duration (ignored) = "+erf.getTimeSpan().getDuration()+"\n";
//			if(probType != ProbabilityModelOptions.POISSON)
//				infoString += "\tTimespan start year = "+erf.getTimeSpan().getStartTimeYear()+"\n\n";
//			else
//				infoString += "\tTimespan start year = 1970 (default for Poisson simulations)\n\n";			
		}
		
		if(verbose) System.out.println(infoString);
				
		// LABELING AND FILENAME STUFF
//		String typeCalcForU3_Probs;
//		if(aveRecurIntervals)
//			typeCalcForU3_Probs = "aveRI";
//		else
//			typeCalcForU3_Probs = "aveRate";
//		if(aveNormTimeSinceLast)
//			typeCalcForU3_Probs += "_aveNTS";
//		else
//			typeCalcForU3_Probs += "_aveTS";
//		
//		String probTypeString;
//		if (probType == ProbabilityModelOptions.POISSON) {
//			probTypeString= "Pois";
//		}
//		else if(probType == ProbabilityModelOptions.U3_BPT) {
//			probTypeString= "U3BPT";
//		}
//		else if(probType == ProbabilityModelOptions.WG02_BPT) {
//			probTypeString= "WG02BPT";
//		}
//		else
//			throw new RuntimeException("Probability type unrecognized");
//
//		String aperString = "aper";
//		if(probType != ProbabilityModelOptions.POISSON) {
//			boolean first = true;
//			for(double aperVal:aperValues) {
//				if(first)
//					aperString+=aperVal;
//				else
//					aperString+=","+aperVal;
//				first=false;
//			}
//			aperString = aperString.replace(".", "pt");			
//		}
//		
//		if(verbose) System.out.println("\naperString: "+aperString+"\n");
		
		int durationKyrs = (int) Math.round(numYears/1000);
		
//		String fullProbTypeString = probTypeString;
//		if(probType == ProbabilityModelOptions.U3_BPT)
//			fullProbTypeString += " ("+aperString+", "+typeCalcForU3_Probs+")";
//		else if(probType == ProbabilityModelOptions.WG02_BPT)
//			fullProbTypeString += " ("+aperString+")";

		// INTIALIZE THINGS:
		double[] srcGainsAtMaxRateTimeArray=null, srcGainsAtMaxAveGainTimeArray=null;
		double maxTotalRate=-1;
		double maxAveGainAtTime=-100;
		double maxTotalRateYr=-1, maxAveGainAtTimeYr=1;

		// set original start time and total duration
		long origStartTimeMillis = 0;
		if(!isPoisson)
			origStartTimeMillis = erf.getTimeSpan().getStartTimeInMillis();
		double origStartYear = ((double)origStartTimeMillis)/MILLISEC_PER_YEAR+1970.0;
		if(verbose) {
			System.out.println("orig start time: "+origStartTimeMillis+ " millis ("+origStartYear+" yrs)");
			System.out.println("numYears: "+numYears);
		}
				
		TreeMap<Long, Integer> nthRupAtEpochMap = new TreeMap<Long, Integer>();
		ArrayList<Double> totExpRateAtEventTimeList = new ArrayList<Double>();
		ArrayList<Double> normRI_ForEventList = new ArrayList<Double>();
//		ArrayList<Double> mag_ForEventList = new ArrayList<Double>();
		ArrayList<Integer> fltSysRupIndexForEventList = new ArrayList<Integer>();

		
    	ArbDiscrEmpiricalDistFunc_3D normRI_AlongStrike = new ArbDiscrEmpiricalDistFunc_3D(0.05d,0.95d,10);
		double[] obsSectRateArray = new double[numSections];
		double[] obsSectSlipRateArray = new double[numSections];
		double[] obsSectRateArrayMlt7pt3 = new double[numSections];
		double[] obsSectRateArrayMgt7pt3 = new double[numSections];

		double[] obsRupRateArray = new double[erf.getTotNumRups()];
		double[] aveRupProbGainArray = new double[erf.getTotNumRups()];	// averages the prob gains at each event time
		double[] minRupProbGainArray = new double[erf.getTotNumRups()];	// averages the prob gains at each event time
		double[] maxRupProbGainArray = new double[erf.getTotNumRups()];	// averages the prob gains at each event time

		// initialize tracking of sections that had one or more ruptures in simulation
		boolean[] sectionRupturedDuringSim = new boolean[numSections];  
		for(int i=0;i<numSections;i++)
			sectionRupturedDuringSim[i] = false;
		
		// this is for writing out simulated events that occur
		FileWriter eventFileWriter=null;
		if(resultsDir != null) {
			eventFileWriter=null;
			try {
				eventFileWriter = new FileWriter(resultsDir+"/sampledEventsData.txt");
				eventFileWriter.write("nthRupIndex\tfssRupIndex\tyear\tepoch\tnormRupRI\trupMag\trupArea\n");
			} catch (IOException e1) {
				e1.printStackTrace();
			}			
		}

		// temporarily set the forecast as Poisson, to get long-term rates, & no background 
		IncludeBackgroundOption includeBackground = (IncludeBackgroundOption)erf.getParameter(IncludeBackgroundParam.NAME).getValue();
//		erf.getParameter(ProbabilityModelParam.NAME).setValue(ProbabilityModelOptions.POISSON);
		erf.getParameter(IncludeBackgroundParam.NAME).setValue(IncludeBackgroundOption.EXCLUDE);
		erf.setProbabilityModelChoice(FSS_ProbabilityModels.POISSON);
		erf.updateForecast();

		// fill in totalRate, longTermRateOfNthRups, magOfNthRups, and longTermSlipRateForSectArray
		double totalRate=0;
		IntegerPDF_FunctionSampler nthRupRandomSampler = new IntegerPDF_FunctionSampler(erf.getTotNumRups());
		double[] longTermRateOfNthRups = new double[erf.getTotNumRups()];	// this will include any aftershock reductions
		if(obsRupRateArray.length != longTermRateOfNthRups.length)
			throw new RuntimeException("obsRupRateArray.length="+ obsRupRateArray.length+"\nlongTermRateOfNthRups.length="+longTermRateOfNthRups.length);
		double[] magOfNthRups = new double[erf.getTotNumRups()];
		double[] longTermSlipRateForSectArray = new double[numSections];
		ArrayList<Double> aperValuesList = new ArrayList<Double>();
		for(int nthRup=0; nthRup<erf.getTotNumRups(); nthRup++) {
			ProbEqkRupture rup = erf.getNthRupture(nthRup);
			double rate = rup.getMeanAnnualRate(erf.getTimeSpan().getDuration());
			longTermRateOfNthRups[nthRup] = rate;
			totalRate += rate;
			magOfNthRups[nthRup] = rup.getMag();
			nthRupRandomSampler.set(nthRup, rate);
			int fltSysIndex = erf.getFltSysRupIndexForNthRup(nthRup);
			// aperiodicities
			if(!isPoisson) {
				double aper =aperModel.getRuptureAperiodicity(fltSysIndex);
				if(!aperValuesList.contains(aper))
					aperValuesList.add(aper);
			}
			// slip rates
			List<Integer> sectIndices = fltSysRupSet.getSectionsIndicesForRup(fltSysIndex);
			double mag = fltSysRupSet.getMagForRup(erf.getFltSysRupIndexForNthRup(nthRup));
			double slips[] = getAveSlipOnSectionsForRup(erf, nthRup, mag, sectIndices.size());
			for(int s=0;s<sectIndices.size();s++) {
				int sectID = sectIndices.get(s);
				longTermSlipRateForSectArray[sectID] += rate*slips[s];
			}					
		}
		int numAperValues = aperValuesList.size();

		if(verbose) System.out.println("totalRate long term = "+totalRate);
		if(resultsDir != null) infoString += "\n\nTotal long-term rate (per year) = "+totalRate+"\n\n";
		
		// this is for storing section normalized RIs
		ArrayList<Double> normalizedSectRecurIntervals = new ArrayList<Double>();

//		// This does not make sense
//		ArrayList<ArrayList<Double>> normalizedSectRecurIntervalsMagDepList = new ArrayList<ArrayList<Double>>();
//		for(int i=0;i<aperValuesList.size();i++) {
//			normalizedSectRecurIntervalsMagDepList.add(new ArrayList<Double>());
//		}
		

		
		double totalLongTermRate = totalRate;
		double simDuration = 1/totalLongTermRate;  // used to compute next prob gain
		
		// make the target MFD - 
		SummedMagFreqDist targetMFD=null;
		double origTotMoRate=Double.NaN;
		targetMFD = ERF_Calculator.getTotalMFD_ForERF(erf, 5.05, 8.95, 40, true);
		origTotMoRate = ERF_Calculator.getTotalMomentRateInRegion(erf, null);
		System.out.println("originalTotalMomentRate: "+origTotMoRate);
		targetMFD.setName("Target MFD");
		String tempString = "total rate = "+(float)targetMFD.getTotalIncrRate();
		tempString += "\ntotal rate >= 6.7 = "+(float)targetMFD.getCumRate(6.75);
		tempString += "\ntotal MoRate = "+(float)origTotMoRate;
		targetMFD.setInfo(tempString);			

		// reset ERF to original state
		erf.setCustomProbabilityModel(probModel);
		erf.getParameter(IncludeBackgroundParam.NAME).setValue(includeBackground);
		erf.updateForecast();

		// MFD & MoRate for simulation
		SummedMagFreqDist simMFD = new SummedMagFreqDist(5.05,8.95,40);
		double obsMoRate = 0;
		
		// Make local sectIndexArrayForSrcList for faster simulations
		ArrayList<int[]> sectIndexArrayForSrcList = new ArrayList<int[]>();
		for(int s=0; s<erf.getNumFaultSystemSources();s++) {
			List<Integer> indexList = fltSysRupSet.getSectionsIndicesForRup(erf.getFltSysRupIndexForSource(s));
			int[] indexArray = new int[indexList.size()];
			for(int i=0;i<indexList.size();i++)
				indexArray[i] = indexList.get(i);
			sectIndexArrayForSrcList.add(indexArray);
		}
		
		// set the ave cond recurrence intervals
		double[] aveCondRecurIntervalForFltSysRups = TimeDepUtils.computeAveCondRecurIntervalForFltSysRups(fltSysRupSet, 
														longTermPartRateForSectArray, aveRecurIntervals);
		// print minimum and maximum conditional rate of rupture
		if(verbose || resultsDir != null) {
			double minCondRI=Double.MAX_VALUE,maxCondRI=0;
			for(double ri: aveCondRecurIntervalForFltSysRups) {
				if(!Double.isInfinite(ri)) {
					if(ri < minCondRI) minCondRI = ri;
					if(ri > maxCondRI) maxCondRI = ri;
				}
			}
			if(verbose) System.out.println("minCondRI="+minCondRI+"\nmaxCondRI="+maxCondRI);
			if(resultsDir != null) infoString +="minCondRI="+minCondRI+"\nmaxCondRI="+maxCondRI+"\n\n";
		}
		
		// set simulation time
		double currentYear=origStartYear;
		long currentTimeMillis = origStartTimeMillis;

		// read section date of last file if not null
		if(inputTimeSinceLastMillisFileName != null && !isPoisson) {
			readSectTimeSinceLastEventFromFile(inputTimeSinceLastMillisFileName, currentTimeMillis, dateOfLastForSect);
			for(int s=0; s<dateOfLastForSect.length;s++)
				probModel.setSectDOLE(s, dateOfLastForSect[s]);
		}

		// remove date of last event if Poisson
		if(isPoisson)
			for(int s=0; s<dateOfLastForSect.length;s++)
				dateOfLastForSect[s]= Long.MIN_VALUE;

		// this is to track progress
		int percDoneThresh=0;
		int percDoneIncrement=5;

		long startRunTime = System.currentTimeMillis();	
		if(verbose) System.out.println("Starting simulation loop");
		
		int numSectThatRuptured = 0;
		int numSimulatedRups=0;
		
		while (currentYear<numYears+origStartYear) {
			
			// write progress
			if(verbose) {
				int percDone = (int)Math.round(100*(currentYear-origStartYear)/numYears);
				if(percDone >= percDoneThresh) {
					double timeInMin = ((double)(System.currentTimeMillis()-startRunTime)/(1000.0*60.0));
					int numGoodDateOfLast=0;
					for(long dateOfLast:dateOfLastForSect) {
						if(dateOfLast != Long.MIN_VALUE)
							numGoodDateOfLast+=1;					
					}
					int percentGood = (int)Math.round((100.0*(double)numGoodDateOfLast/(double)dateOfLastForSect.length));
					System.out.println("\n"+percDoneThresh+"% done in "+(float)timeInMin+" minutes"+";  totalRate="+(float)totalRate+"; yr="+(float)currentYear+";  % sect with date of last = "+percentGood);	
					System.out.println("\tFraction of sections that ruptured: "+ (double)numSectThatRuptured/(double)numSections+"\n");
			
					percDoneThresh += percDoneIncrement;
				}				
			}
			
			// update gains and sampler if not Poisson
			if(!isPoisson) {
				double[] probGainForFaultSystemSource = new double[erf.getNumFaultSystemSources()];
				double aveGainAtTime = 0;
				// first the gains
				for(int s=0;s<erf.getNumFaultSystemSources();s++) {
					int fltSysRupIndex = erf.getFltSysRupIndexForSource(s);
					probGainForFaultSystemSource[s] = probModel.getProbabilityGain(fltSysRupIndex, currentTimeMillis, simDuration);
				}

//				if(probType == ProbabilityModelOptions.U3_BPT) {
//					for(int s=0;s<erf.getNumFaultSystemSources();s++) {
//						int fltSysRupIndex = erf.getFltSysRupIndexForSource(s);
//						probGainForFaultSystemSource[s] = getU3_ProbGainForRup(fltSysRupIndex, erf.getAperiodicityForSource(s), 0.0, false, aveRecurIntervals, aveNormTimeSinceLast, currentTimeMillis, simDuration);
//					}
//				}
//				else if(probType == ProbabilityModelOptions.WG02_BPT) {
//					sectionGainArray=null; // set this null so it gets updated
//					for(int s=0;s<erf.getNumFaultSystemSources();s++) {
//						int fltSysRupIndex = erf.getFltSysRupIndexForSource(s);
//						probGainForFaultSystemSource[s] = getWG02_ProbGainForRup(fltSysRupIndex, erf.getAperiodicityForSource(s), false, currentTimeMillis, simDuration);
//					}
//				}		
				// now update totalRate and ruptureSampler (for all rups since start time changed)
				for(int n=0; n<erf.getTotNumRupsFromFaultSystem();n++) {
					double probGain = probGainForFaultSystemSource[erf.getSrcIndexForNthRup(n)];
					aveGainAtTime += probGain;
					double newRate = longTermRateOfNthRups[n] * probGain;	// applied as a rate gain
					nthRupRandomSampler.set(n, newRate);
					aveRupProbGainArray[n] += probGain;
					if(minRupProbGainArray[n]>probGain)
						minRupProbGainArray[n] = probGain;
					if(maxRupProbGainArray[n]<probGain)
						maxRupProbGainArray[n] = probGain;
				}
				totalRate = nthRupRandomSampler.getSumOfY_vals();
				aveGainAtTime /= erf.getNumFaultSystemSources();
				
				if(maxTotalRate<totalRate) {
					srcGainsAtMaxRateTimeArray = probGainForFaultSystemSource;
					maxTotalRate=totalRate;
					maxTotalRateYr = currentYear;
				}
				if(maxAveGainAtTime<aveGainAtTime) {
					srcGainsAtMaxAveGainTimeArray = probGainForFaultSystemSource;
					maxAveGainAtTime=aveGainAtTime;
					maxAveGainAtTimeYr = currentYear;

				}

			}
			
			
			// Try sampling an event time
			double timeToNextInYrs;
			long eventTimeMillis;
			if(Double.isNaN(timeStepYrs)) {  // no time step; sample time of next event
				timeToNextInYrs = randomDataSampler.nextExponential(1.0/totalRate);
				eventTimeMillis = currentTimeMillis + (long)(timeToNextInYrs*MILLISEC_PER_YEAR);
			}
			else {
				long numEvents = randomDataSampler.nextPoisson(totalRate*timeStepYrs);
				if(numEvents > 0) { // get a random number or events for next time step;  set timeStepYrs low enough that more than 1 event is rare
					timeToNextInYrs = timeStepYrs*randomDataSampler.nextUniform(0, 1);
					eventTimeMillis = currentTimeMillis + (long)(timeToNextInYrs*MILLISEC_PER_YEAR);
				}
				else { // got nothing
					currentYear += timeStepYrs;
					currentTimeMillis = currentTimeMillis+(long)(timeStepYrs*MILLISEC_PER_YEAR);
					continue; // skip the rest
				}
			}

			// sample a rupture
			int nthRup = nthRupRandomSampler.getRandomInt(random);
			int srcIndex = erf.getSrcIndexForNthRup(nthRup);
			int fltSystRupIndex = erf.getFltSysRupIndexForSource(srcIndex);
			double rupMag = magOfNthRups[nthRup];
			double rupArea = fltSysRupSet.getAreaForRup(fltSystRupIndex);
//			mag_ForEventList.add(rupMag);
			fltSysRupIndexForEventList.add(fltSystRupIndex);

			nthRupAtEpochMap.put(eventTimeMillis,nthRup);
			totExpRateAtEventTimeList.add(totalRate); // assumed constant since last event
			obsRupRateArray[nthRup] += 1;
			numSimulatedRups+=1;
			simMFD.addResampledMagRate(rupMag, 1.0, true);
			obsMoRate += MagUtils.magToMoment(rupMag);

			// compute and save the normalized rup recurrence interval if all sections had date of last
			double aveNormRI;
			List<Integer> sectIndicesForRup = fltSysRupSet.getSectionsIndicesForRup(fltSystRupIndex);
			if(aveNormTimeSinceLast) {	// average time since last
				aveNormRI = getAveNormTimeSinceLastEventWhereKnown(sectIndicesForRup, eventTimeMillis, sectionArea, dateOfLastForSect, longTermPartRateForSectArray);
			}
			else {
				long aveDateOfLastMillis = getAveDateOfLastEventWhereKnown(sectIndicesForRup, eventTimeMillis, sectionArea, dateOfLastForSect);
				if(aveDateOfLastMillis != Long.MIN_VALUE) {
					double timeSinceLast = (eventTimeMillis-aveDateOfLastMillis)/MILLISEC_PER_YEAR;
					aveNormRI = timeSinceLast/aveCondRecurIntervalForFltSysRups[fltSystRupIndex];
				}
				else
					aveNormRI = Double.NaN;
			}		
			normRI_ForEventList.add(aveNormRI);
			

			// write event info out UPDATE THIS
			try {
				if(resultsDir != null) eventFileWriter.write(nthRup+"\t"+fltSystRupIndex+"\t"+
						(currentYear+timeToNextInYrs)+"\t"+eventTimeMillis+"\t"+aveNormRI+
						"\t"+rupMag+"\t"+rupArea+"\n");
			} catch (IOException e1) {
				e1.printStackTrace();
			}

			// compute things that are function of subsection
			int[] sectID_Array = sectIndexArrayForSrcList.get(erf.getSrcIndexForFltSysRup(fltSystRupIndex));
			int numSectInRup=sectID_Array.length;
			double mag = fltSysRupSet.getMagForRup(erf.getFltSysRupIndexForNthRup(nthRup));
			double slips[] = getAveSlipOnSectionsForRup(erf, nthRup, mag, numSectInRup);

			if (makePlots) {  // only do this if plots being made
				HistogramFunction sumRI_AlongHist = new HistogramFunction(normRI_AlongStrike.getMinX(), normRI_AlongStrike.getMaxX(), normRI_AlongStrike.getNumX());
				HistogramFunction numRI_AlongHist = new HistogramFunction(normRI_AlongStrike.getMinX(), normRI_AlongStrike.getMaxX(), normRI_AlongStrike.getNumX());
				int ithSectInRup=0;
				for(int sect : sectID_Array) {
					obsSectSlipRateArray[sect] += slips[ithSectInRup];
					long timeOfLastMillis = dateOfLastForSect[sect];
					if(timeOfLastMillis != Long.MIN_VALUE) {
						double normYrsSinceLast = ((eventTimeMillis-timeOfLastMillis)/MILLISEC_PER_YEAR)*longTermPartRateForSectArray[sect];
						normalizedSectRecurIntervals.add(normYrsSinceLast);
						//						if(sect == testSectionIndex)
						//							normalizedSectRecurIntervalsForTestSect.add(normYrsSinceLast);;
//						if(numAperValues>0)
//							normalizedSectRecurIntervalsMagDepList.get(magDepAperiodicity.getAperIndexForRupMag(rupMag)).add(normYrsSinceLast);

						double normDistAlong = ((double)ithSectInRup+0.5)/(double)numSectInRup;
						sumRI_AlongHist.add(normDistAlong, normYrsSinceLast);
						numRI_AlongHist.add(normDistAlong, 1.0);
					}
					ithSectInRup += 1;
				}
				// now put above averages in normRI_AlongStrike
				if(numSectInRup>10) {
					for(int i =0;i<sumRI_AlongHist.size();i++) {
						double num = numRI_AlongHist.getY(i);
						if(num > 0) {
							normRI_AlongStrike.set(sumRI_AlongHist.getX(i), sumRI_AlongHist.getY(i)/num, 1.0);
						}
					}				
				}
			}


			// reset last event time and increment simulated/obs rate on sections
			for(int sect:sectIndexArrayForSrcList.get(srcIndex)) {
				dateOfLastForSect[sect] = eventTimeMillis;
				probModel.setSectDOLE(sect, eventTimeMillis);
				obsSectRateArray[sect] += 1.0; // add the event

				if(sectionRupturedDuringSim[sect]==false) // first time ruptured
					numSectThatRuptured += 1;
				sectionRupturedDuringSim[sect] = true;

				if(rupMag<7.3)
					obsSectRateArrayMlt7pt3[sect] += 1;
				else
					obsSectRateArrayMgt7pt3[sect] += 1;
			}

			// increment time
			currentYear += timeToNextInYrs;
			currentTimeMillis = eventTimeMillis;
		}
		
		double simLoopTimeInMin = ((double)(System.currentTimeMillis()-startRunTime)/(1000.0*60.0));
		if(verbose) System.out.println("Simulation loop took "+simLoopTimeInMin+" min\n");
		if(resultsDir != null) infoString +="Simulation loop took "+(float)simLoopTimeInMin+" min\n\n";
		
		numSectThatRuptured=0;
		for(int s=0;s<sectionRupturedDuringSim.length;s++)
			if(sectionRupturedDuringSim[s])
				numSectThatRuptured += 1;
			else {
				if(verbose)
					System.out.println("Section "+s+" never ruptured; targetRate="+(float)longTermPartRateForSectArray[s]+"; name = "+fltSysRupSet.getFaultSectionData(s).getName());
			}

		if (verbose) System.out.println("Final fraction of sections that ruptured: "+ (double)numSectThatRuptured/(double)numSections+"\n");
		if(resultsDir != null) {
			infoString += "Final fraction of sections that ruptured: "+ (double)numSectThatRuptured/(double)numSections+
					" ("+(numSections-numSectThatRuptured)+" sections didn't rupture)\n\n";
			infoString += "maxTotalRate="+ maxTotalRate+" at year="+maxTotalRateYr+
					"\nmaxAveGainAtTime="+maxAveGainAtTime+"at year="+maxAveGainAtTimeYr+"\n\n";
			try {
				eventFileWriter.close();
			} catch (IOException e2) {
				// TODO Auto-generated catch block
				e2.printStackTrace();
			}
		}
		
		// check that no time to next were zero millisec
		if(nthRupAtEpochMap.size() != totExpRateAtEventTimeList.size())
			throw new RuntimeException("nthRupAtEpochMap.size() != totExpRateAtEventTime.size()");

		// write section date of last file if not null
		if(outputTimesinceLastMillisFileName != null && resultsDir != null)
			writeSectTimeSinceLastEventToFile(resultsDir, outputTimesinceLastMillisFileName, currentTimeMillis, dateOfLastForSect);
		
		if(resultsDir != null) {
			simMFD.scale(1.0/numYears);
			simMFD.setName("Simulated MFD");
			obsMoRate /= numYears;
			double obsTotRate = simMFD.getTotalIncrRate();
			double rateRatio = obsTotRate/targetMFD.getTotalIncrRate();
			String infoString2 = "total rate = "+(float)obsTotRate+" (ratio="+(float)rateRatio+")";
			double obsTotRateAbove6pt7 = simMFD.getCumRate(6.75);
			double rateAbove6pt7_Ratio = obsTotRateAbove6pt7/targetMFD.getCumRate(6.75);
			infoString2 += "\ntotal rate >= 6.7 = "+(float)obsTotRateAbove6pt7+" (ratio="+(float)rateAbove6pt7_Ratio+")";
			double moRateRatio = obsMoRate/origTotMoRate;
			infoString2 += "\ntotal MoRate = "+(float)obsMoRate+" (ratio="+(float)moRateRatio+")";
			simMFD.setInfo(infoString2);
			
			infoString += "\n\nSimulationStats:\n";
			infoString += "totRate\tratio\ttotRateM>=6.7\tratio\ttotMoRate\tratio\n";
			infoString += (float)obsTotRate+"\t"+(float)rateRatio+"\t"+(float)obsTotRateAbove6pt7+"\t"+(float)rateAbove6pt7_Ratio+"\t"+(float)obsMoRate+"\t"+(float)moRateRatio;			
		}
		
		
		// ******************* Plot Making and finish infoString **************************
		if(makePlots) {
			
			// MFDs
			ProbModelsPlottingUtils.writeMFD_ComprisonPlot(targetMFD, simMFD, plotsDir);
			
			
			// make normalized rup recurrence interval plots
			ArrayList<Double> normalizedRupRecurIntervals = new ArrayList<Double>();
//			ArrayList<ArrayList<Double>> normalizedRupRecurIntervalsMagDepList = new ArrayList<ArrayList<Double>>();
			HashMap<Double,ArrayList<Double>> normalizedRupRecurIntervalsAperMap = new HashMap<Double,ArrayList<Double>>();

			for(double aper:aperValuesList) {
				normalizedRupRecurIntervalsAperMap.put(aper, new ArrayList<Double>());
			}
			for(int e=0;e<normRI_ForEventList.size();e++) {
				double normRI = normRI_ForEventList.get(e);
				if(Double.isNaN(normRI))
					continue;
				normalizedRupRecurIntervals.add(normRI);
				if(numAperValues>0) {
//					double rupMag = mag_ForEventList.get(e);
//					double aper = aperModel.getRuptureAperiodicity(rupSetIndex);
					double aper = aperModel.getRuptureAperiodicity(fltSysRupIndexForEventList.get(e));
					normalizedRupRecurIntervalsAperMap.get(aper).add(normRI);

				}
			}
			double aper=Double.NaN;
			if(numAperValues==1)
				aper=aperValuesList.get(0);	// only one value, so include for comparison
			infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedRupRecurIntervals, aper, 
					plotsDir, "Normalized Rupture RIs", "normalizedRupRecurIntervals");		
			// now mag-dep:
			if(numAperValues >1) {
				for(double aperVal : aperValuesList) {
					String label = "aper="+aperVal;
					infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedRupRecurIntervalsAperMap.get(aperVal), aperVal, 
							plotsDir, "Norm Rup RIs; "+label, "normRupRecurIntsForTargetAper"+aperVal);
				}
			}
			
			
			// make normalized section recurrence interval plots
			aper=Double.NaN;
			infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedSectRecurIntervals, aper, 
					plotsDir, "Normalized Section RIs", "normalizedSectRecurIntervals");		
			// now mag-dep:
//			if(numAperValues >1) {
//				for(int i=0;i<numAperValues;i++) {
//					String label = magDepAperiodicity.getMagDepAperInfoString(i);
//					infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedSectRecurIntervalsMagDepList.get(i), aperValues[i], 
//							otherPlotsDir, "Norm Sect RIs; "+label, "normSectRecurIntsForMagRange"+i);
//				}
//			}
			
			// write infoString
			if(resultsDir != null) {
				FileWriter info_fr;
				try {
					info_fr = new FileWriter(new File(resultsDir,"INFO.txt"));
					info_fr.write(infoString);
					info_fr.close();
				} catch (IOException e1) {
					e1.printStackTrace();
				}			
			}
			
			// plot long-term rate versus time
			ProbModelsPlottingUtils.writeSimExpRateVsTime(nthRupAtEpochMap,totExpRateAtEventTimeList,
					totalLongTermRate, plotsDir);

			
			// plot simulated versus imposed rup rates
			for(int i=0;i<obsRupRateArray.length;i++) {
				obsRupRateArray[i] = obsRupRateArray[i]/numYears;
			}
			ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(longTermRateOfNthRups, obsRupRateArray, plotsDir, "simVsImposedRupRates", 
					"", "Imposed Rup Rate (/yr)", "Simulated Rup Rate (/yr)",Double.NaN,Double.NaN);


			// plot observed versus imposed section slip rates
			for(int i=0;i<obsSectSlipRateArray.length;i++) {
				obsSectSlipRateArray[i] = obsSectSlipRateArray[i]/numYears;
			}
			ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(longTermSlipRateForSectArray, obsSectSlipRateArray, plotsDir, "simVsImposedSectionSlipRates", 
					"", "Imposed Slip Rate (mm/yr)", "Simulated Slip Rate (mm/yr)", Double.NaN,Double.NaN);				

			
			// plot observed versus imposed section rates
			double[] numObsOnSectionArray = new double[obsSectRateArray.length];
			for(int i=0;i<obsSectRateArray.length;i++) {
				numObsOnSectionArray[i] = obsSectRateArray[i];
				obsSectRateArray[i] = obsSectRateArray[i]/numYears;
				obsSectRateArrayMlt7pt3[i] = obsSectRateArrayMlt7pt3[i]/numYears;
				obsSectRateArrayMgt7pt3[i] = obsSectRateArrayMgt7pt3[i]/numYears;
			}
			ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(longTermPartRateForSectArray, obsSectRateArray, plotsDir, "simVsImposedSectionPartRates", 
					"", "Imposed Sect Part Rate (/yr)", "Simulated Sect Part Rate (/yr)", Double.NaN,Double.NaN);
			
			
			// write map of observed vs imposed section rates
			double[] sectPartRateRatioArray = new double[obsSectRateArray.length];
			double[] sectPartRateRatioSigmaArray = new double[obsSectRateArray.length];
			for(int i=0;i<obsSectRateArray.length;i++) {
				sectPartRateRatioArray[i] = obsSectRateArray[i]/longTermPartRateForSectArray[i];
				// Compute sigma as Poisson hi to low confidence bound ratio divided by 4.0.
				// use this for now until PoissonRateFromNinT_Calc is moved out of scratch 
				double alpha = numObsOnSectionArray[i]+1;  // also called shape parameter
				double beta = 1d/numYears; 
				GammaDistribution gd = new GammaDistribution(alpha,beta);
				sectPartRateRatioSigmaArray[i] = (gd.inverseCumulativeProbability(0.975)/gd.inverseCumulativeProbability(0.025))/4.0;;
//				sectPartRateRatioSigmaArray[i] = 0d;
//				double low95bound = PoissonRateFromNinT_Calc.getRateForCumulativeProb(numObsOnSectionArray[i], numYears, 0.025);
//				double hi95bound = PoissonRateFromNinT_Calc.getRateForCumulativeProb(numObsOnSectionArray[i], numYears, 0.975);
//				sectPartRateRatioSigmaArray[i] = (hi95bound/low95bound)4.0;
			}
			ProbModelsPlottingUtils.writeMapOfSimOverTargetPartRates (sectPartRateRatioArray, sectPartRateRatioSigmaArray, 
					fltSysRupSet.getFaultSectionDataList(), plotsDir);
			
			// Turn max source gains into section gains and make map if not poisson
			if(!isPoisson) {
				double[] sectGainsAtMaxRateTimeArray = new double[fltSysRupSet.getNumSections()];
				double[] sectGainsAtMaxAveGainTimeArray = new double[fltSysRupSet.getNumSections()];
				double[] sectLongTermRateArray = new double[fltSysRupSet.getNumSections()];
				for(int n=0; n<erf.getTotNumRupsFromFaultSystem();n++) {
					int[] sectID_Array = sectIndexArrayForSrcList.get(erf.getSrcIndexForNthRup(n));
					for(int s:sectID_Array) {
						// max rate time
						sectGainsAtMaxRateTimeArray[s] += longTermRateOfNthRups[n] * srcGainsAtMaxRateTimeArray[erf.getSrcIndexForNthRup(n)];
						// max ave gain time
						sectGainsAtMaxAveGainTimeArray[s] += longTermRateOfNthRups[n]*srcGainsAtMaxAveGainTimeArray[erf.getSrcIndexForNthRup(n)];
						sectLongTermRateArray[s] += longTermRateOfNthRups[n];
					}
				}
				// turn them into gains
				for(int s=0;s<sectLongTermRateArray.length;s++) {
					sectGainsAtMaxRateTimeArray[s] /= sectLongTermRateArray[s];
					sectGainsAtMaxAveGainTimeArray[s] /= sectLongTermRateArray[s];
				}
				ProbModelsPlottingUtils.writeMapOfSectionProbGains(sectGainsAtMaxRateTimeArray, fltSysRupSet.getFaultSectionDataList(), plotsDir, "mapSectGainsAtMaxRateTime");
				ProbModelsPlottingUtils.writeMapOfSectionProbGains(sectGainsAtMaxAveGainTimeArray, fltSysRupSet.getFaultSectionDataList(), plotsDir, "mapSectGainsAtMaxAveGainTime");
			}

			
			// write section rates with names
			FileWriter sectRates_fw;
			try {
				sectRates_fw = new FileWriter(new File(resultsDir,"/obsVsImposedSectionPartRates.txt"));
				sectRates_fw.write("sectID\timposedRate\tsimulatedRate\tsimOverImpRateRatio\tsectName\n");
				for(int i=0;i<fltSysRupSet.getNumSections();i++) {
					FaultSection fltData = fltSysRupSet.getFaultSectionData(i);
					sectRates_fw.write(fltData.getSectionId()+"\t"+longTermPartRateForSectArray[i]+"\t"+obsSectRateArray[i]+
							"\t"+sectPartRateRatioArray[i]+"\t"+fltData.getName()+"\n");
				}
				sectRates_fw.close();
			} catch (IOException e1) {
				e1.printStackTrace();
			}
			
			
			// OTHER PLOTS BELOW (in "otherPlots" dir)

			
			// plot ave norm RI along strike
			ProbModelsPlottingUtils.writeNormRI_SlongStrikePlot(normRI_AlongStrike, otherPlotsDir);

			// make aveGainVsMagFunction, weighted by rupture rate.  note that these are for all 
			//ruptures (not just the one that occurred at each event time)
			for(int i=0;i<aveRupProbGainArray.length;i++) aveRupProbGainArray[i] /= numSimulatedRups;
			ProbModelsPlottingUtils.writeAveGainVsMagHistPlot(magOfNthRups, aveRupProbGainArray, longTermRateOfNthRups, otherPlotsDir);

			// plot ave, min, and max gain of each rupture vs mag (averaged over simulation regardless 
			//of whether the event occurred).  Not sure how useful this is. It's a big file
			ProbModelsPlottingUtils.writeRupGainMeanMinMaxVsMagPlot(magOfNthRups, aveRupProbGainArray, minRupProbGainArray, maxRupProbGainArray, otherPlotsDir);
	
			// write out these gains and other stuff (big file)
			FileWriter gain_fr;
			try {
				gain_fr = new FileWriter(new File(otherPlotsDir,"aveRupGainData.txt"));
				gain_fr.write("nthRupIndex\taveRupGain\tminRupGain\tmaxRupGain\trupMag\trupLongTermRate\trupCondRI\trupName\n");
				for(int i=0;i<aveRupProbGainArray.length;i++) {
					gain_fr.write(i+"\t"+aveRupProbGainArray[i]+"\t"+minRupProbGainArray[i]+"\t"+maxRupProbGainArray[i]+"\t"+magOfNthRups[i]
							+"\t"+longTermRateOfNthRups[i]+"\t"+aveCondRecurIntervalForFltSysRups[erf.getFltSysRupIndexForNthRup(i)]+"\t"+
							erf.getSource(erf.getSrcIndexForNthRup(i)).getName()+"\n");
				}
				gain_fr.close();
			} catch (IOException e1) {
				e1.printStackTrace();
			}	
			
			
			// this makes mag dependent section participation stuff; not sure it's still useful
			ArrayList<String> outStringList = new ArrayList<String>();
			int numSect=fltSysRupSet.getNumSections();
			double[] targetSectRateArrayMlt7pt3 = new double[numSect];
			double[] targetSectRateArrayMgt7pt3 = new double[numSect];
			for(int s=0;s<numSect;s++) {
				double partRateMlow=0;
				double partRateMhigh=0;
				for (int r : fltSysRupSet.getRupturesForSection(s)) {
					double mag = fltSysRupSet.getMagForRup(r);
					if(mag<7.3)
						partRateMlow += fltSysSolution.getRateForRup(r);
					else
						partRateMhigh = fltSysSolution.getRateForRup(r);
				}
				targetSectRateArrayMlt7pt3[s]=partRateMlow;
				targetSectRateArrayMgt7pt3[s]=partRateMhigh;
				outStringList.add(s+"\t"+obsSectRateArray[s]+"\t"+longTermPartRateForSectArray[s]+"\t"+
						(obsSectRateArray[s]/longTermPartRateForSectArray[s])+"\t"+
						targetSectRateArrayMlt7pt3[s]+"\t"+
						obsSectRateArrayMlt7pt3[s]+"\t"+
						obsSectRateArrayMlt7pt3[s]/targetSectRateArrayMlt7pt3[s]+"\t"+
						targetSectRateArrayMgt7pt3[s]+"\t"+
						obsSectRateArrayMgt7pt3[s]+"\t"+
						obsSectRateArrayMgt7pt3[s]/targetSectRateArrayMgt7pt3[s]+"\t"+
						fltSysRupSet.getFaultSectionData(s).getName()+"\n");
			}
			File dataFile = new File(resultsDir,"magDepSectRates_magBelowAndAbove7pt3.txt");
			try {
				FileWriter fileWriter = new FileWriter(dataFile);
				fileWriter.write("secID\tsimRate\ttargetRate\tratio\ttargetLowMrate\tsimLowMrate\tlowRation\ttargetHighMrate\tsimHighMrate\thighRatio\tsectName\n");
				for(String line:outStringList) {
					fileWriter.write(line);
				}
				fileWriter.close();
			}catch(Exception e) {
				e.printStackTrace();
			}
			ProbModelsPlottingUtils.writeSimOverImposedVsImposedSecPartRates_Plot(otherPlotsDir, targetSectRateArrayMlt7pt3, 
					obsSectRateArrayMlt7pt3, 10d, numYears, "Mlt7pt3");
			ProbModelsPlottingUtils.writeSimOverImposedVsImposedSecPartRates_Plot(otherPlotsDir, targetSectRateArrayMgt7pt3, 
					obsSectRateArrayMgt7pt3, 10d, numYears, "Mgt7pt3");
		}
		
		
		if(verbose) System.out.println("INFO STRING:\n\n"+infoString);
	}

	
	private static void readSectTimeSinceLastEventFromFile(String fileName, long currentTimeMillis, long[] dateOfLastForSect) {
		
		try {
			List<String> fileLines = Files.readLines(new File(fileName), Charset.defaultCharset());
			int s=0;
			int numBad=0;
			for (String line:fileLines) {
				String[] st = StringUtils.split(line,"\t");
				int sectIndex = Integer.valueOf(st[0]);
				long timeSince = Long.valueOf(st[1]);
				if(timeSince != Long.MIN_VALUE) {
					dateOfLastForSect[s] = currentTimeMillis-timeSince;
//					dateOfLastForSect[s] = Long.MIN_VALUE;
				}
				else {
					dateOfLastForSect[s] = Long.MIN_VALUE;
					numBad +=1;
				}
				if(s != sectIndex)
					throw new RuntimeException("bad index");
				s+=1;
			}
			int percBad = (int)Math.round(100.0*(double)numBad/(double)dateOfLastForSect.length);
			System.out.println(numBad+" sections out of "+dateOfLastForSect.length+" had no date of last event in input file ("+percBad+"%)");
		} catch (Exception e) {
			ExceptionUtils.throwAsRuntimeException(e);
		}
	}

	
	private static void writeSectTimeSinceLastEventToFile(File outputDir, String fileName, long currentTimeMillis, long[] dateOfLastForSect) {		
		if(!outputDir.exists())
			outputDir.mkdir();
		File dataFile = new File(outputDir,fileName);
		try {
			FileWriter fileWriter = new FileWriter(dataFile);
			int numBad=0;
			for(int i=0; i<dateOfLastForSect.length;i++) {
				// time since last millis
				if(dateOfLastForSect[i] != Long.MIN_VALUE) {
					long timeSince = currentTimeMillis-dateOfLastForSect[i];	// ti
					if(timeSince < 0) {
						if(timeSince > -MILLISEC_PER_YEAR) {
							System.out.println("Converting slightly negative time since last ("+timeSince+") to zero");
							timeSince=0;
						}
						else {
							throw new RuntimeException("bad time since last");
						}
					}
					fileWriter.write(i+"\t"+timeSince+"\n");					
				}
				else {
					fileWriter.write(i+"\t"+Long.MIN_VALUE+"\n");
					numBad+=1;
				}
			}
			fileWriter.close();
			int percBad = (int)Math.round(100.0*(double)numBad/(double)dateOfLastForSect.length);
			System.out.println(numBad+" sections out of "+dateOfLastForSect.length+" had no date of last event in output file ("+percBad+"%)");
			
		}catch(Exception e) {
			e.printStackTrace();
		}
	}

	
	private static double[] getAveSlipOnSectionsForRup(TimeDepFaultSystemSolutionERF erf, int nthRup, double rupMag, int numSectInRup) {
		double slips[];
		FaultSystemRupSet fltSysRupSet = erf.getSolution().getRupSet();
		if(fltSysRupSet instanceof InversionFaultSystemRupSet) {
			slips = ((InversionFaultSystemRupSet) fltSysRupSet).getSlipOnSectionsForRup(erf.getFltSysRupIndexForNthRup(nthRup));
		}
		else {	// apply ave to all sections
			//					double mag = fltSysRupSet.getMagForRup(erf.getFltSysRupIndexForNthRup(nthRup));
			double area = fltSysRupSet.getAreaForRup(erf.getFltSysRupIndexForNthRup(nthRup));
			if(area==0)
				throw new RuntimeException("area=0");
			double aveSlip = FaultMomentCalc.getSlip(area, MagUtils.magToMoment(rupMag));
			slips = new double[numSectInRup];
			for(int i=0;i<slips.length;i++)
				slips[i]=aveSlip;
		}
		return slips;
	}

	
	
	/**
	 * This method returns average last-event date (epoch milliseconds) averaged over all fault sections
	 * (and weighted by section area). 
	 * 
	 *  Long.MIN_VALUE is returned if any of the fault sections lack a date of last event 
	 *  
	 * @param sectIndicesForRup
	 * @param presentTimeMillis if non null, only fault sections with date of last events at or before the present
	 * time in milliseconds will be considered.
	 */
	public static long getAveDateOfLastEventWhereKnown(List<Integer> sectIndicesForRup, Long presentTimeMillis, double[] sectionArea, long[] dateOfLastForSect) {
//		System.out.println("getAveDateOfLastEventWhereKnown");
		double totRupArea=0;
		boolean allSectionsHadDateOfLast = true;
		double sumDateOfLast = 0;
		for(int s:sectIndicesForRup) {
			long dateOfLast = dateOfLastForSect[s];
			double area = sectionArea[s];
			totRupArea+=area;
			if(dateOfLast != Long.MIN_VALUE && (presentTimeMillis == null || dateOfLast <= presentTimeMillis)) {
//System.out.println("dateOfLast="+dateOfLast+"; presentTimeMillis="+presentTimeMillis);
				sumDateOfLast += (double)dateOfLast*area;
			}
			else {
				allSectionsHadDateOfLast = false;
			}
		}
		if(allSectionsHadDateOfLast)
			return Math.round(sumDateOfLast/totRupArea);  // epoch millis
		else
			return Long.MIN_VALUE;
	}
	
	
	/**
	 * This method returns normalized time since last event (timeSince/meanRecurInt)
	 *  averaged over fault sections (and weighted by section area). 
	 * 
	 *  Double.NaN is returned if any one of the fault sections lack a date of last event 
	 *  
	 * @param sectIndicesForRup
	 * @param presentTimeMillis - present time in epoch milliseconds
	 */
	public static double getAveNormTimeSinceLastEventWhereKnown(List<Integer> sectIndicesForRup, long presentTimeMillis, 
			double[] sectionArea, long[] dateOfLastForSect, double[] longTermPartRateForSectArray) {
		
		double totRupArea=0;
		boolean allSectionsHadDateOfLast = true;
		double sumNormTimeSinceLast = 0;
		for(int s : sectIndicesForRup) {
			long dateOfLast = dateOfLastForSect[s];
			double area = sectionArea[s];
			totRupArea+=area;
// System.out.println("dateOfLast="+dateOfLast+"; presentTimeMillis="+presentTimeMillis);
			if(dateOfLast != Long.MIN_VALUE && dateOfLast <= presentTimeMillis) {
				sumNormTimeSinceLast += area*((double)(presentTimeMillis-dateOfLast)/MILLISEC_PER_YEAR)*longTermPartRateForSectArray[s];
			}
			else {
				allSectionsHadDateOfLast = false;
			}
		}
		if(allSectionsHadDateOfLast)
			return sumNormTimeSinceLast/totRupArea; 
		else {
			return Double.NaN;
		}
	}
	
	
	
	public static void simulateEvents(TimeDepFaultSystemSolutionERF erf, String inputTimeSinceLastMillisFileName, String outputTimesinceLastMillisFileName, 
			double numYears, File resultsDir, long randomSeed, boolean verbose, boolean makePlots, double timeStepYrs) {

		// make sure background excluded for now
		IncludeBackgroundOption includeBackgroundOptionTest = (IncludeBackgroundOption)erf.getParameter(IncludeBackgroundParam.NAME).getValue();
		if(includeBackgroundOptionTest != IncludeBackgroundOption.EXCLUDE)
			throw new RuntimeException("Including background seismicity not supported (not yet tested).");

		FSS_ProbabilityModel probModel = erf.getProbabilityModel();
		boolean isPoisson = false;
		
		boolean aveRecurIntervals=true;
		boolean aveNormTimeSinceLast=true;
		double[] aveCondRecurIntervalForFltSysRups = null; // default is null
		double biasCorr = 1.0;

		if (probModel instanceof UCERF3_ProbabilityModel) {			// U3 calculation type
			UCERF3_ProbabilityModel u3ProbModel = (UCERF3_ProbabilityModel)probModel;
			aveRecurIntervals = u3ProbModel.getAveragingTypeChoice().isAveRI();
			aveNormTimeSinceLast = u3ProbModel.getAveragingTypeChoice().isAveNTS();
			u3ProbModel.setSaveDebugInfo(false); // safer in simulation mode
			aveCondRecurIntervalForFltSysRups = u3ProbModel.getAveCondRecurIntervalForFltSysRups();
			biasCorr = u3ProbModel.getBiasCorrection();
		} else if (probModel instanceof WG02_ProbabilityModel) {
//			WG02_ProbabilityModel wgProbModel = (WG02_ProbabilityModel)probModel; // not needed
			aveRecurIntervals = true; 		// default value applied by WG02
			aveNormTimeSinceLast = true;

		}
		else if (probModel instanceof FSS_ProbabilityModel.Poisson) {
			isPoisson = true;
			if(verbose) System.out.println("isPoisson = "+isPoisson);
		}
		else
			throw new RuntimeException("Unsupported type of FSS_ProbabilityModel: "+probModel.getName());
		
		FaultSystemSolution fltSysSolution=erf.getSolution();
		FaultSystemRupSet fltSysRupSet = fltSysSolution.getRupSet();
		int numSections = fltSysRupSet.getNumSections();
		double[] longTermPartRateForSectArray = probModel.getSectLongTermPartRates(); // this is a duplicate
		double[] sectionArea = fltSysRupSet.getAreaForAllSections();
		long[] dateOfLastForSect = probModel.getSectDOLE(); // this is a duplicate
		
		if(resultsDir != null) {
			if(!resultsDir.exists()) 
				resultsDir.mkdir();
		}
		else throw new RuntimeException("resultsDir is null'");
		
		RandomDataGenerator randomDataSampler = new RandomDataGenerator();
		randomDataSampler.reSeed(randomSeed);  // for reproducibility; this is for the next event time
		Random random = new Random(randomSeed);  // this is for the nth rup sampler
		
		// INTIALIZE THINGS:
		double[] srcGainsAtMaxRateTimeArray=null, srcGainsAtMaxAveGainTimeArray=null;
		double maxTotalRateAtTime=-1;
		double maxAveGainAtTime=-100;
		double maxTotalRateAtTimeYr=-1, maxAveGainAtTimeYr=1;

		// set original start time and total duration
		long origStartTimeMillis = 0; // 1970 for Poisson simulations
		if(!isPoisson)
			origStartTimeMillis = erf.getTimeSpan().getStartTimeInMillis();
		double origStartYear = ((double)origStartTimeMillis)/MILLISEC_PER_YEAR+1970.0;
		
		String infoString = "Information for simulation results in this directory ("+resultsDir+")\n\n"+
				"inputTimeSinceLastMillisFileName = "+inputTimeSinceLastMillisFileName+"\n\n"+
				"outputTimesinceLastMillisFileName = "+outputTimesinceLastMillisFileName+"\n\n"+
				"simulation duration = "+numYears+" (years)\n\n"+
				"simulation start time: "+origStartTimeMillis+ " millis ("+origStartYear+" yrs)\n\n"+
				"randomSeed = "+randomSeed+"\n\n"+
				"ERF Parameters:\n\n";
		String tempString1 = "\t"+erf.getAdjustableParameterList().getParameterListMetadataString();
		String tempString2 = "\n\t"+erf.getAdjustableParameterList().getParameter(
				TimeDepFaultSystemSolutionERF.PROB_MODEL_PARAM_NAME).getValue().toString();
		String erfParamMetadataString = tempString1.replace(";", "\n\t")+tempString2.replace(";", "\n\t");
		infoString += erfParamMetadataString;
				
		// initialize tracking of sections that had one or more ruptures in simulation
		boolean[] sectionRupturedDuringSim = new boolean[numSections];  
		for(int i=0;i<numSections;i++)
			sectionRupturedDuringSim[i] = false;
		
		// this is for writing out simulated events that occur
		FileWriter eventFileWriter=null;
		eventFileWriter=null;
		try {
			eventFileWriter = new FileWriter(resultsDir+"/sampledEventsData.txt");
			eventFileWriter.write("nthRupIndex\tfssRupIndex\tyear\tepoch\tnormRupRI\trupMag\trupArea\ttotalRateAtThisTime\n");
		} catch (IOException e1) {
			e1.printStackTrace();
		}			

		// temporarily set the forecast as Poisson, to get long-term rates, & no background 
		IncludeBackgroundOption includeBackgroundOption = (IncludeBackgroundOption)erf.getParameter(IncludeBackgroundParam.NAME).getValue();
		erf.getParameter(IncludeBackgroundParam.NAME).setValue(IncludeBackgroundOption.EXCLUDE);
		erf.setProbabilityModelChoice(FSS_ProbabilityModels.POISSON);
		erf.updateForecast();
		
// TESTS
//System.out.println("erf.getTotNumRups()"+erf.getTotNumRups());
//System.out.println("erf.getTotNumRupsFromFaultSystem()"+erf.getTotNumRupsFromFaultSystem());
//if(erf.getTotNumRups() != erf.getTotNumRupsFromFaultSystem())
//	throw new RuntimeException("Problem A");
//System.exit(0);

		// fill in totalRate, longTermRateOfNthRups, magOfNthRups, and longTermSlipRateForSectArray
		double totalLongTermRate=0, longTermMoRate=0;
		IntegerPDF_FunctionSampler nthRupRandomSampler = new IntegerPDF_FunctionSampler(erf.getTotNumRups());
		double[] longTermRateOfNthRups = new double[erf.getTotNumRups()];	// this will include any aftershock reductions
		double[] magOfNthRups = new double[erf.getTotNumRups()];
		for(int nthRup=0; nthRup<erf.getTotNumRups(); nthRup++) {
			ProbEqkRupture rup = erf.getNthRupture(nthRup);
			double rate = rup.getMeanAnnualRate(erf.getTimeSpan().getDuration());
			longTermRateOfNthRups[nthRup] = rate;
			totalLongTermRate += rate;
			longTermMoRate += rate*MagUtils.magToMoment(rup.getMag());
			magOfNthRups[nthRup] = rup.getMag();
			nthRupRandomSampler.set(nthRup, rate);
		}
		
		
		double simDuration = 1/totalLongTermRate;  // used to compute next prob gain
		
		infoString += "\n\nTotal long-term rate (per year) = "+totalLongTermRate+"\n\n";

		// reset ERF to original state
		erf.setCustomProbabilityModel(probModel);
		erf.getParameter(IncludeBackgroundParam.NAME).setValue(includeBackgroundOption);
		erf.updateForecast();
		
		// Make local sectIndexArrayForSrcList for faster simulations
		ArrayList<int[]> sectIndexArrayForSrcList = new ArrayList<int[]>();
		for(int s=0; s<erf.getNumFaultSystemSources();s++) {
			List<Integer> indexList = fltSysRupSet.getSectionsIndicesForRup(erf.getFltSysRupIndexForSource(s));
			int[] indexArray = new int[indexList.size()];
			for(int i=0;i<indexList.size();i++)
				indexArray[i] = indexList.get(i);
			sectIndexArrayForSrcList.add(indexArray);
		}
		
		
		
		
		
		
// FOLLOWING NOW DONE ELSEWHERE _ DELETE WHEN THAT'S CONFIRMED
//		// TEMP TEST FOR JAMIE
//		double[] aveCondRecurIntervalForFltSysRupsAlt = TimeDepUtils.testJamieAveCondRecurIntervalForFltSysRups(fltSysSolution);
////		double[] aveCondRecurIntervalForFltSysRupsAlt = new double[aveCondRecurIntervalForFltSysRups.length];
////		IncrementalMagFreqDist[] sectMFD_Array = new IncrementalMagFreqDist[numSections];
////		for(int s=0;s<numSections;s++)
////			sectMFD_Array[s] = fltSysSolution.calcParticipationMFD_forSect(s, 5.05, 9.95, 50);
////		double[] sectAreas = fltSysRupSet.getAreaForAllSections();
////		for (int r=0;r<aveCondRecurIntervalForFltSysRupsAlt.length; r++) {
////			aveCondRecurIntervalForFltSysRupsAlt[r] = 0;
////			List<Integer> rupSections = fltSysRupSet.getSectionsIndicesForRup(r);
////			double ave=0, totArea=0;
////			for (int sectID : rupSections) {
////				double area = sectAreas[sectID];
////				totArea += area;
////				double magBin = sectMFD_Array[sectID].getClosestXtoY(fltSysRupSet.getMagForRup(r));
////				double cumRateAboveMag = sectMFD_Array[sectID].getCumRate(magBin);
////				ave += area/cumRateAboveMag;  
////			}
////			aveCondRecurIntervalForFltSysRupsAlt[r] = ave/totArea;
////		}
////		try {
////			FileWriter fileWriter = new FileWriter("TEST_RIGHT_HERE.txt");
////			for(int i=0; i<aveCondRecurIntervalForFltSysRups.length;i++) {
////				fileWriter.write(i+"\t"+fltSysRupSet.getMagForRup(i)+"\t"+aveCondRecurIntervalForFltSysRups[i]+"\t"+aveCondRecurIntervalForFltSysRupsAlt[i]+"\n");					
////			}
////			fileWriter.close();
////		}catch(Exception e) {
////			e.printStackTrace();
////		}
//		double testRatio=0;
//		for(int r=0;r<aveCondRecurIntervalForFltSysRups.length;r++)
//			testRatio += (aveCondRecurIntervalForFltSysRupsAlt[r]/aveCondRecurIntervalForFltSysRups[r])/aveCondRecurIntervalForFltSysRups.length;
//		System.out.println("testRatio1 = "+testRatio);
////		System.exit(0);
//		aveCondRecurIntervalForFltSysRups = aveCondRecurIntervalForFltSysRupsAlt;
//		// REMOVE THE FOLLOWING METHOD WHEN DONE WITH JAMIE TEST
//		((UCERF3_ProbabilityModel)probModel).tempSetAveCondRecurIntervalForFltSysRups(aveCondRecurIntervalForFltSysRupsAlt);


		
		
		
		
		
		
		
		
		
		

		// find min and max cond RI
		if(aveCondRecurIntervalForFltSysRups != null ) {
			double minCondRI=Double.MAX_VALUE,maxCondRI=0;
			for(double ri: aveCondRecurIntervalForFltSysRups) {
				if(!Double.isInfinite(ri)) {
					if(ri < minCondRI) minCondRI = ri;
					if(ri > maxCondRI) maxCondRI = ri;
				}
			}
			infoString +="minCondRI="+minCondRI+"\nmaxCondRI="+maxCondRI+"\n\n";			
		}

		//write out infoString if verbose
		if(verbose) System.out.println(infoString);
		
		// set simulation time
		double currentYear=origStartYear;
		long currentTimeMillis = origStartTimeMillis;

		// read section date of last file if not null
		if(inputTimeSinceLastMillisFileName != null && !isPoisson) {
			readSectTimeSinceLastEventFromFile(inputTimeSinceLastMillisFileName, currentTimeMillis, dateOfLastForSect);
			for(int s=0; s<dateOfLastForSect.length;s++)
				probModel.setSectDOLE(s, dateOfLastForSect[s]);
			// now save a copy to avoid problems if the original changes
			File dataFile1 = new File(resultsDir, "inputTimeSinceLastCopy.txt");
			File dataFile2 = new File(inputTimeSinceLastMillisFileName);
			if(!dataFile1.toString().equals(dataFile2.toString()))
				writeSectTimeSinceLastEventToFile(resultsDir, "inputTimeSinceLastCopy.txt", currentTimeMillis, dateOfLastForSect);
		}

		// remove date of last event if Poisson - this not neccessary?
		if(isPoisson)
			for(int s=0; s<dateOfLastForSect.length;s++)
				dateOfLastForSect[s]= Long.MIN_VALUE;

		// this is to track progress
		double percDoneThresh=0;
		double percDoneIncrement=5;

		long startRunTime = System.currentTimeMillis();	
		if(verbose) System.out.println("Starting simulation loop");
		
		int numSectThatRuptured = 0;
		int numSimulatedRups=0;
		double totalRateAtTime=totalLongTermRate; // this for Poisson (won't get updated in loop)
		double simMoRate = 0;

		
		while (currentYear<numYears+origStartYear) {
			// write progress
			if(verbose) {
				double percDone = 100d*(currentYear-origStartYear)/numYears;
				if(percDone >= percDoneThresh) {
					double timeInMin = ((double)(System.currentTimeMillis()-startRunTime)/(1000.0*60.0));
					int numGoodDateOfLast=0;
					for(long dateOfLast:dateOfLastForSect) {
						if(dateOfLast != Long.MIN_VALUE)
							numGoodDateOfLast+=1;					
					}
					int percentGood = (int)Math.round((100.0*(double)numGoodDateOfLast/(double)dateOfLastForSect.length));
					System.out.println("\n"+(float)percDoneThresh+"% done in "+(float)timeInMin+" minutes"+"; yr="+(float)currentYear+";  % sect with date of last = "+percentGood);	
					System.out.println("\tFraction of sections that ruptured: "+ (double)numSectThatRuptured/(double)numSections+"\n");
					// save results so far
					try {
						eventFileWriter.flush();
					} catch (IOException e) {
						e.printStackTrace();
					}
					percDoneThresh += percDoneIncrement;
				}				
			}
			
			// update gains and sampler if not Poisson
			if(!isPoisson) {
				double[] probGainForFaultSystemSource = new double[erf.getNumFaultSystemSources()];
				double aveGainAtTime = 0;
				// first the gains
				for(int s=0;s<erf.getNumFaultSystemSources();s++) {
					int fltSysRupIndex = erf.getFltSysRupIndexForSource(s);
					probGainForFaultSystemSource[s] = probModel.getProbabilityGain(fltSysRupIndex, currentTimeMillis, simDuration);
				}

				// now update totalRate and ruptureSampler (for all rups since start time changed)
				for(int n=0; n<erf.getTotNumRups();n++) {
					double probGain = probGainForFaultSystemSource[erf.getSrcIndexForNthRup(n)];
					aveGainAtTime += probGain;
					double newRate = longTermRateOfNthRups[n] * probGain / biasCorr;	// applied as a rate gain
					nthRupRandomSampler.set(n, newRate);
				}				
				
				totalRateAtTime = nthRupRandomSampler.getSumOfY_vals();
				aveGainAtTime /= erf.getNumFaultSystemSources();
				if(maxTotalRateAtTime<totalRateAtTime) {
					srcGainsAtMaxRateTimeArray = probGainForFaultSystemSource;
					maxTotalRateAtTime=totalRateAtTime;
					maxTotalRateAtTimeYr = currentYear;
				}
				if(maxAveGainAtTime<aveGainAtTime) {
					srcGainsAtMaxAveGainTimeArray = probGainForFaultSystemSource;
					maxAveGainAtTime=aveGainAtTime;
					maxAveGainAtTimeYr = currentYear;
				}
			}
			
			
			// Try sampling an event time
			double timeToNextInYrs;
			long eventTimeMillis;
			if(Double.isNaN(timeStepYrs)) {  // no time step; sample time of next event
				timeToNextInYrs = randomDataSampler.nextExponential(1.0/totalRateAtTime);
				eventTimeMillis = currentTimeMillis + (long)(timeToNextInYrs*MILLISEC_PER_YEAR);
			}
			else {
				long numEvents = randomDataSampler.nextPoisson(totalRateAtTime*timeStepYrs);
				if(numEvents > 0) { // get a random number of events for next time step;  set timeStepYrs low enough that more than 1 event is rare
					timeToNextInYrs = timeStepYrs*randomDataSampler.nextUniform(0, 1);
					eventTimeMillis = currentTimeMillis + (long)(timeToNextInYrs*MILLISEC_PER_YEAR);
				}
				else { // got nothing
					currentYear += timeStepYrs;
					currentTimeMillis = currentTimeMillis+(long)(timeStepYrs*MILLISEC_PER_YEAR);
					continue; // skip the rest
				}
			}

			// sample a rupture
			int nthRup = nthRupRandomSampler.getRandomInt(random);
			int srcIndex = erf.getSrcIndexForNthRup(nthRup);
			int fltSystRupIndex = erf.getFltSysRupIndexForSource(srcIndex);
			double rupMag = magOfNthRups[nthRup];
			double rupArea = fltSysRupSet.getAreaForRup(fltSystRupIndex);
			numSimulatedRups+=1;
			simMoRate += MagUtils.magToMoment(rupMag);

			// compute and save the normalized rup recurrence interval if all sections had date of last
			double aveNormRI;
			List<Integer> sectIndicesForRup = fltSysRupSet.getSectionsIndicesForRup(fltSystRupIndex);
			if(aveNormTimeSinceLast) {	// average time since last
				aveNormRI = getAveNormTimeSinceLastEventWhereKnown(sectIndicesForRup, eventTimeMillis, sectionArea, dateOfLastForSect, longTermPartRateForSectArray);
			}
			else {
				long aveDateOfLastMillis = getAveDateOfLastEventWhereKnown(sectIndicesForRup, eventTimeMillis, sectionArea, dateOfLastForSect);
				if(aveDateOfLastMillis != Long.MIN_VALUE) {
					double timeSinceLast = (eventTimeMillis-aveDateOfLastMillis)/MILLISEC_PER_YEAR;
					aveNormRI = timeSinceLast/aveCondRecurIntervalForFltSysRups[fltSystRupIndex];
				}
				else
					aveNormRI = Double.NaN;
			}		

			// write event info out
			try {
				eventFileWriter.write(nthRup+"\t"+fltSystRupIndex+"\t"+
						(currentYear+timeToNextInYrs)+"\t"+eventTimeMillis+"\t"+aveNormRI+
						"\t"+rupMag+"\t"+rupArea+"\t"+totalRateAtTime+"\n");
			} catch (IOException e1) {
				e1.printStackTrace();
			}

			// reset last event time and increment simulated/obs rate on sections				
			for(int sect:sectIndexArrayForSrcList.get(srcIndex)) {
				dateOfLastForSect[sect] = eventTimeMillis;
				probModel.setSectDOLE(sect, eventTimeMillis);

				if(sectionRupturedDuringSim[sect]==false) // first time ruptured
					numSectThatRuptured += 1;
				sectionRupturedDuringSim[sect] = true;
			}

			// increment time
			currentYear += timeToNextInYrs;
			currentTimeMillis = eventTimeMillis;
		}

		// close fileWriter
		try {
			eventFileWriter.close();
		} catch (IOException e2) {
			// TODO Auto-generated catch block
			e2.printStackTrace();
		}
		
		double simLoopTimeInMin = ((double)(System.currentTimeMillis()-startRunTime)/(1000.0*60.0));
		if(verbose) System.out.println("Simulation loop took "+simLoopTimeInMin+" min\n");
		infoString +="Simulation loop took "+(float)simLoopTimeInMin+" min\n\n";
		
		numSectThatRuptured=0;
		for(int s=0;s<sectionRupturedDuringSim.length;s++)
			if(sectionRupturedDuringSim[s])
				numSectThatRuptured += 1;

		if (verbose) System.out.println("Final fraction of sections that ruptured: "+ (double)numSectThatRuptured/(double)numSections+"\n");
		infoString += "Final fraction of sections that ruptured: "+ (double)numSectThatRuptured/(double)numSections+
				" ("+(numSections-numSectThatRuptured)+" sections didn't rupture)\n\n";
		infoString += "maxTotalRate = "+ maxTotalRateAtTime+" at year="+maxTotalRateAtTimeYr+
				"\nmaxAveGainAtTime = "+maxAveGainAtTime+" at year="+maxAveGainAtTimeYr+"\n\n";
		
		// write section date of last file if not null
		if(outputTimesinceLastMillisFileName != null && resultsDir != null)
			writeSectTimeSinceLastEventToFile(resultsDir, outputTimesinceLastMillisFileName, currentTimeMillis, dateOfLastForSect);
		
		simMoRate /= numYears;
		double obsTotRate = numSimulatedRups/numYears;
		double rateRatio = obsTotRate/totalLongTermRate;
		double moRateRatio = simMoRate/longTermMoRate;
		infoString += "\n\nSimulationStats:\n";
		infoString += "totRate\tratio\ttotMoRate\tratio\n";
		infoString += (float)obsTotRate+"\t"+(float)rateRatio+"\t"+(float)simMoRate+"\t"+(float)moRateRatio;			

		FileWriter info_fr;
		try {
			info_fr = new FileWriter(new File(resultsDir,"INFO.txt"));
			info_fr.write(infoString);
			info_fr.close();
		} catch (IOException e1) {
			e1.printStackTrace();
		}		
		
		//Write out srcGainsAtMaxRateTimeArray & srcGainsAtMaxAveGainTimeArray
		if(!isPoisson) {
			File dataFile = new File(resultsDir,"srcGainsAtMaxRateAnAveGainTime.txt");
			try {
				FileWriter maxGainsWriter = new FileWriter(dataFile);
				maxGainsWriter.write("fltSysIndex"+"\t"+"srcGainAtMaxRateTime"+"\t"+"srcGainAtMaxAveGainTime"+"\n");					
				for(int i=0; i<srcGainsAtMaxRateTimeArray.length;i++) {
					maxGainsWriter.write(i+"\t"+srcGainsAtMaxRateTimeArray[i]+"\t"+srcGainsAtMaxAveGainTimeArray[i]+"\n");					
				}
			maxGainsWriter.close();
			}catch(Exception e) {
				e.printStackTrace();
			}			
		}
	}

	/**
	 * Remove unused arguments
	 * @param erf
	 * @param inputTimeSinceLastMillisFileName
	 * @param outputTimesinceLastMillisFileName
	 * @param numYears
	 * @param resultsDir
	 * @param randomSeed
	 * @param verbose
	 * @param makePlots
	 * @param timeStepYrs
	 */
	public static void generateSimulationPlots(TimeDepFaultSystemSolutionERF erf, String inputTimeSinceLastMillisFileName, 
			double numYears, File resultsDir, boolean verbose) {

		if(!resultsDir.exists()) 
			throw new RuntimeException(resultsDir+" does not exist");
		
		File plotsDir = new File(resultsDir, "plots");
		if(!plotsDir.exists()) plotsDir.mkdir();
			
		File otherPlotsDir = new File(plotsDir, "otherPlots");
		if(!otherPlotsDir.exists()) otherPlotsDir.mkdir();

		FSS_ProbabilityModel probModel = erf.getProbabilityModel();
		UCERF3_ProbabilityModel u3ProbModel = null;
		WG02_ProbabilityModel wgProbModel = null;
		boolean isPoisson = false;
		
		boolean aveRecurIntervals = true; 		// default value applied by WG02
		boolean aveNormTimeSinceLast = true;
		AperiodicityModel aperModel = null;
		EqkProbDistCalc renewalCalc=null;
		double[] aveCondRecurIntervalForFltSysRups = null;
		if (probModel instanceof UCERF3_ProbabilityModel) {			// U3 calculation type
			u3ProbModel = (UCERF3_ProbabilityModel)probModel;
			aveRecurIntervals = u3ProbModel.getAveragingTypeChoice().isAveRI();
			aveNormTimeSinceLast = u3ProbModel.getAveragingTypeChoice().isAveNTS();
			aperModel = u3ProbModel.getAperiodicityModel();
			renewalCalc = u3ProbModel.getRenewalModelChoice().instance();
			aveCondRecurIntervalForFltSysRups = u3ProbModel.getAveCondRecurIntervalForFltSysRups();
		} else if (probModel instanceof WG02_ProbabilityModel) {
			wgProbModel = (WG02_ProbabilityModel)probModel;
			aperModel = wgProbModel.getAperiodicityModel();
			renewalCalc = RenewalModels.BPT.instance();
		}
		else if (probModel instanceof FSS_ProbabilityModel.Poisson) {
			isPoisson = true;
		}
		else
			throw new RuntimeException("Unsupported type of FSS_ProbabilityModel: "+probModel.getName());
		
//		// can also do things via the parameter list
//		ParameterList probModelParams = probModel.getAdjustableParameters();
//		if (probModelParams.containsParameter(RenewalModels.PARAM_NAME))
//			probModelParams.setValue(RenewalModels.PARAM_NAME, RenewalModels.BPT);		

		FaultSystemSolution fltSysSolution=erf.getSolution();
		// this has zeros where events were filtered our by the ERF (mags too low); 
		double[] longTermRateOfFltSysRup = erf.getLongTermRateOfFltSysRupInERF(); // this can be different than what's in the FSS
		
		FaultSystemRupSet fltSysRupSet = fltSysSolution.getRupSet();
		int numRupsInFaultSystem = fltSysRupSet.getNumRuptures();
		int numSections = fltSysRupSet.getNumSections();
		RupSetTectonicRegimes tectonicRegimes = fltSysRupSet.getModule(RupSetTectonicRegimes.class);
		if(tectonicRegimes==null)
			throw new RuntimeException("RupSetTectonicRegimes cannot be null");
		
		// make list of different tectonic regimes
		ArrayList<TectonicRegionType> tectRegTypeList = new ArrayList<TectonicRegionType>();
		for(int s=0;s<erf.getNumSources();s++) {
			TectonicRegionType trt = erf.getSource(s).getTectonicRegionType();
			if(!tectRegTypeList.contains(trt)) {
//				System.out.println(trt);
				tectRegTypeList.add(trt);
			}
		}		

		
		double[] longTermPartRateForSectArray = probModel.getSectLongTermPartRates(); // this is a duplicate
		double[] sectionArea = fltSysRupSet.getAreaForAllSections();
		long[] dateOfLastForSect = probModel.getSectDOLE(); // this is a duplicate
		
		// set original start time and total duration
		long origStartTimeMillis = 0; // 1970 for Poisson simulations
		if(!isPoisson)
			origStartTimeMillis = erf.getTimeSpan().getStartTimeInMillis();
		double origStartYear = ((double)origStartTimeMillis)/MILLISEC_PER_YEAR+1970.0;

		String infoString = "Information for simulation results in this directory ("+resultsDir+")\n\n"+
				"inputTimeSinceLastMillisFileName = "+inputTimeSinceLastMillisFileName+"\n\n"+
				"simulation duration = "+numYears+" (years)\n\n"+
				"simulation start time: "+origStartTimeMillis+ " millis ("+origStartYear+" yrs)\n\n"+
				"ERF Parameters:\n\n";
		String tempString1 = "\t"+erf.getAdjustableParameterList().getParameterListMetadataString();
		String tempString2 = "\n\t"+erf.getAdjustableParameterList().getParameter(
				TimeDepFaultSystemSolutionERF.PROB_MODEL_PARAM_NAME).getValue().toString();
		String erfParamMetadataString = tempString1.replace(";", "\n\t")+tempString2.replace(";", "\n\t");
		infoString += erfParamMetadataString;
		
		double maxTotalRate=-1;
				
		TreeMap<Long, Integer> nthRupAtEpochMap = new TreeMap<Long, Integer>();
		ArrayList<Double> totExpRateAtEventTimeList = new ArrayList<Double>();
		ArrayList<Double> normRI_ForEventList = new ArrayList<Double>();
		ArrayList<Double> mag_ForEventList = new ArrayList<Double>();
		ArrayList<Integer> fltSysRupIndexForEventList = new ArrayList<Integer>();

    	ArbDiscrEmpiricalDistFunc_3D normRI_AlongStrike = new ArbDiscrEmpiricalDistFunc_3D(0.05d,0.95d,10);
		double[] obsSectRateArray = new double[numSections];
		double[] obsSectSlipRateArray = new double[numSections];
		double[] obsSectRateArrayMlt7pt3 = new double[numSections];
		double[] obsSectRateArrayMgt7pt3 = new double[numSections];

		double[] obsRupRateArray = new double[erf.getTotNumRups()];
//		double[] aveRupProbGainArray = new double[erf.getTotNumRups()];	// averages the prob gains at each event time
//		double[] minRupProbGainArray = new double[erf.getTotNumRups()];	// averages the prob gains at each event time
//		double[] maxRupProbGainArray = new double[erf.getTotNumRups()];	// averages the prob gains at each event time

		// initialize tracking of sections that had one or more ruptures in simulation
		boolean[] sectionRupturedDuringSim = new boolean[numSections];  
		for(int i=0;i<numSections;i++)
			sectionRupturedDuringSim[i] = false;

		// temporarily set the forecast as Poisson, to get long-term rates, & no background 
		IncludeBackgroundOption includeBackground = (IncludeBackgroundOption)erf.getParameter(IncludeBackgroundParam.NAME).getValue();
		erf.getParameter(IncludeBackgroundParam.NAME).setValue(IncludeBackgroundOption.EXCLUDE);
		erf.setProbabilityModelChoice(FSS_ProbabilityModels.POISSON);
		erf.updateForecast();
		

		// fill in longTermRateOfNthRups, magOfNthRups, and longTermSlipRateForSectArray
		double totalLongTermRate=0;
		IntegerPDF_FunctionSampler nthRupRandomSampler = new IntegerPDF_FunctionSampler(erf.getTotNumRups());
		double[] longTermRateOfNthRups = new double[erf.getTotNumRups()];	// this will include any aftershock reductions
		if(obsRupRateArray.length != longTermRateOfNthRups.length)
			throw new RuntimeException("obsRupRateArray.length="+ obsRupRateArray.length+"\nlongTermRateOfNthRups.length="+longTermRateOfNthRups.length);
		double[] magOfNthRups = new double[erf.getTotNumRups()];
		double[] longTermSlipRateForSectArray = new double[numSections];
		ArrayList<Double> aperValuesList = new ArrayList<Double>();
		for(int nthRup=0; nthRup<erf.getTotNumRups(); nthRup++) {
			ProbEqkRupture rup = erf.getNthRupture(nthRup);
			double rate = rup.getMeanAnnualRate(erf.getTimeSpan().getDuration());
			longTermRateOfNthRups[nthRup] = rate;
			totalLongTermRate += rate;
			magOfNthRups[nthRup] = rup.getMag();
			nthRupRandomSampler.set(nthRup, rate);
			int fltSysIndex = erf.getFltSysRupIndexForNthRup(nthRup);
			// aperiodicities list
			if(!isPoisson) {
				double aper =aperModel.getRuptureAperiodicity(fltSysIndex);
				if(!aperValuesList.contains(aper))
					aperValuesList.add(aper);
			}
			// slip rates
			List<Integer> sectIndices = fltSysRupSet.getSectionsIndicesForRup(fltSysIndex);
			double mag = fltSysRupSet.getMagForRup(erf.getFltSysRupIndexForNthRup(nthRup));
			double slips[] = getAveSlipOnSectionsForRup(erf, nthRup, mag, sectIndices.size());
			for(int s=0;s<sectIndices.size();s++) {
				int sectID = sectIndices.get(s);
				longTermSlipRateForSectArray[sectID] += rate*slips[s];
			}					
		}
		int numAperValues = aperValuesList.size();

		infoString += "\n\nTotal long-term rate (per year) = "+totalLongTermRate+"\n\n";
		
		// this is for storing section normalized RIs
		ArrayList<Double> normalizedSectRecurIntervals = new ArrayList<Double>();
		ArrayList<Double> normalizedSubductionSectRIs = new ArrayList<Double>();

		// Norm RIs at paleo sites
		PaleoseismicConstraintData paleoDataMod = erf.getSolution().getRupSet().getModule(PaleoseismicConstraintData.class);
		boolean processPaleoSiteRIs = false;
		HashMap<Integer,ArrayList<Double>> paleoSitesNormRI_List_Map = null;
		HashMap<Integer,String> paleoSitesNameMap = null;
		if(paleoDataMod != null) {
			processPaleoSiteRIs = true;
			paleoSitesNormRI_List_Map = new HashMap<Integer,ArrayList<Double>>();
			paleoSitesNameMap = new HashMap<Integer,String>();
			for(SectMappedUncertainDataConstraint constr : paleoDataMod.getPaleoRateConstraints()) {
				int paleoSectID = constr.sectionIndex;
				paleoSitesNormRI_List_Map.put(paleoSectID, new ArrayList<Double>());
				paleoSitesNameMap.put(paleoSectID, constr.getName());

//				// this was used to make sure the paleo sites were properly mapped
//				RuptureSurface sectSurf =erf.getSolution().getRupSet().getFaultSectionData(paleoSectID).getFaultSurface(1.0);
//				double distTest = sectSurf.getDistanceJB(constr.dataLocation);
//				if(distTest > 3) { // 3 km
//					// check if any other sections are closer
//					double minDist = Double.POSITIVE_INFINITY;
//					for(FaultSection fltSectData : fltSysRupSet.getFaultSectionDataList()) {
//						double dist = fltSectData.getFaultSurface(1.0).getDistanceJB(constr.dataLocation);
//						if(minDist>dist)
//							minDist=dist;
//					}
//					System.out.println((float)distTest+"\t"+constr.getName()+";  minDist to all sections: "+(float)minDist);
//					// throw new RuntimeException("Paleo site not near fault section: dist="+(float)distTest+" for "+constr.getName());
//					System.exit(0);
//				}
//				System.out.println((float)distTest+"\t"+constr.getName());
			}
		}
		
		double simDuration = 1/totalLongTermRate;  // used to compute next prob gain
		
		// make the target MFD - 
		SummedMagFreqDist targetMFD=null;
		double origTotMoRate=Double.NaN;
		targetMFD = ERF_Calculator.getTotalMFD_ForERF(erf, 5.05, 9.95, 50, true);
		origTotMoRate = ERF_Calculator.getTotalMomentRateInRegion(erf, null);
		System.out.println("originalTotalMomentRate: "+origTotMoRate);
		targetMFD.setName("Target MFD");
		String tempString = "total rate = "+(float)targetMFD.getTotalIncrRate();
		tempString += "\ntotal rate >= 6.7 = "+(float)targetMFD.getCumRate(6.75);
		tempString += "\ntotal MoRate = "+(float)origTotMoRate;
		targetMFD.setInfo(tempString);	
		// for each tectonic regime
		HashMap<TectonicRegionType,SummedMagFreqDist> targetMFD_tectRegMap = new HashMap<TectonicRegionType,SummedMagFreqDist>();
		for(TectonicRegionType trt : tectRegTypeList) {
			SummedMagFreqDist mfd = ERF_Calculator.getTotalMFD_ForERF(erf, 5.05, 9.95, 50, true, trt);
			mfd.setName("Target MFD for "+trt);
			tempString = "total rate = "+(float)mfd.getTotalIncrRate();
			tempString += "\ntotal rate >= 6.7 = "+(float)mfd.getCumRate(6.75);
			mfd.setInfo(tempString);	
			targetMFD_tectRegMap.put(trt, mfd);
		}
				
		
		// get HashMap of parent name from parent ID
		HashMap<Integer,String> parentNameFromID_Map = FaultSysSolERF_Calc.getParentSectNameFromID_Map(erf);

		// get HashMap of parent target MFDs
		HashMap<Integer,IncrementalMagFreqDist> parentTargetPartMFD_FromID_Map = new HashMap<Integer,IncrementalMagFreqDist>();
		for(int parID:parentNameFromID_Map.keySet()) {
			String parName = parentNameFromID_Map.get(parID);
			if(parName != null) {
				IncrementalMagFreqDist parMFD = erf.getSolution().calcParticipationMFD_forParentSect(parID, 5.05, 9.95, 50);
				parMFD.setName(parName);
				parMFD.setInfo("Target Participation MFD");
				parentTargetPartMFD_FromID_Map.put(parID,parMFD);
			}
		}


		// reset ERF to original state
		erf.setCustomProbabilityModel(probModel);
		erf.getParameter(IncludeBackgroundParam.NAME).setValue(includeBackground);
		erf.updateForecast();

		// MFD & MoRate for simulation
		SummedMagFreqDist simMFD = new SummedMagFreqDist(5.05,9.95,50);
		double simMoRate = 0;
		HashMap<TectonicRegionType,SummedMagFreqDist> simMFD_tectRegMap = new HashMap<TectonicRegionType,SummedMagFreqDist>();
		for(TectonicRegionType trt : tectRegTypeList) {
			simMFD_tectRegMap.put(trt, new SummedMagFreqDist(5.05,9.95,50));
		}

		
		// make HashMap of simulated parent participation MFDs
		HashMap<Integer,SummedMagFreqDist> parentSimPartMFD_FromID_Map = new HashMap<Integer,SummedMagFreqDist>();
		for(int parID:parentNameFromID_Map.keySet()) {
			String parName = parentNameFromID_Map.get(parID);
			if(parName != null) {
				SummedMagFreqDist parMFD = new SummedMagFreqDist(5.05,9.95,50);
				parMFD.setName(parName+" (ID="+parID+")");
				parMFD.setInfo("Simulated Participation MFD");
				parentSimPartMFD_FromID_Map.put(parID,parMFD);
			}
		}
		
		// Make local sectIndexArrayForSrcList for faster simulations
		ArrayList<int[]> sectIndexArrayForSrcList = new ArrayList<int[]>();
		for(int s=0; s<erf.getNumFaultSystemSources();s++) {
			List<Integer> indexList = fltSysRupSet.getSectionsIndicesForRup(erf.getFltSysRupIndexForSource(s));
			int[] indexArray = new int[indexList.size()];
			for(int i=0;i<indexList.size();i++)
				indexArray[i] = indexList.get(i);
			sectIndexArrayForSrcList.add(indexArray);
		}

// This now set above		
//		// set the ave cond recurrence intervals
//		double[] aveCondRecurIntervalForFltSysRups = TimeDepUtils.computeAveCondRecurIntervalForFltSysRups(fltSysRupSet, 
//														longTermPartRateForSectArray, aveRecurIntervals);

		// print minimum and maximum conditional rate of rupture
		if(aveCondRecurIntervalForFltSysRups != null ) {
			double minCondRI=Double.MAX_VALUE,maxCondRI=0;
			for(double ri: aveCondRecurIntervalForFltSysRups) {
				if(!Double.isInfinite(ri)) {
					if(ri < minCondRI) minCondRI = ri;
					if(ri > maxCondRI) maxCondRI = ri;
				}
			}
			infoString +="minCondRI="+minCondRI+"\nmaxCondRI="+maxCondRI+"\n\n";			
		}
		
		// set simulation time
		double currentYear=origStartYear;
		long currentTimeMillis = origStartTimeMillis;

		// read section date of last file if not null
		if(inputTimeSinceLastMillisFileName != null && !isPoisson) {
			readSectTimeSinceLastEventFromFile(inputTimeSinceLastMillisFileName, currentTimeMillis, dateOfLastForSect);
			for(int s=0; s<dateOfLastForSect.length;s++)
				probModel.setSectDOLE(s, dateOfLastForSect[s]);
		}

		// remove date of last event if Poisson
		if(isPoisson)
			for(int s=0; s<dateOfLastForSect.length;s++)
				dateOfLastForSect[s]= Long.MIN_VALUE;

		long startRunTime = System.currentTimeMillis();	
		if(verbose) System.out.println("Starting rupture loop");
		
		int numSectThatRuptured = 0;
		int numSimulatedRups=0;
		
		
		// this is for reading simulated events data
		File dataFile = new File(resultsDir+"/sampledEventsData.txt");
		BufferedReader reader=null;
		boolean firstLine = true; // for skipping header

		try {
			reader = new BufferedReader(scratch.UCERF3.utils.UCERF3_DataUtils.getReader(dataFile.toURL()));
			String line;
			while ((line = reader.readLine()) != null) {	
				
				if(firstLine) {
					firstLine = false;
					continue;
				}	

				//parse line from file:
				String[] st = StringUtils.split(line,"\t");

				int nthRup = Integer.valueOf(st[0]);
				int fltSystRupIndex = Integer.valueOf(st[1]);
				double eventYear = Double.valueOf(st[2]);
				long eventTimeMillis = Long.valueOf(st[3]);
				double aveNormRI = Double.valueOf(st[4]);
				double rupMag = Double.valueOf(st[5]); 
				double rupArea = Double.valueOf(st[6]); 
				double totalRateAtTime = Double.valueOf(st[7]); 

				int srcIndex = erf.getSrcIndexForNthRup(nthRup);


				//			nthRup+"\t"+fltSystRupIndex+"\t"+
				//			(currentYear+timeToNextInYrs)+"\t"+eventTimeMillis+"\t"+aveNormRI+
				//			"\t"+rupMag+"\t"+rupArea+"\t"+totalRateAtTime+"\n"

				//			double timeToNextInYrs;

				mag_ForEventList.add(rupMag);
				fltSysRupIndexForEventList.add(fltSystRupIndex);
				nthRupAtEpochMap.put(eventTimeMillis,nthRup);
				totExpRateAtEventTimeList.add(totalRateAtTime); // assumed constant since last event
				normRI_ForEventList.add(aveNormRI);
				obsRupRateArray[nthRup] += 1;
				numSimulatedRups+=1;
				simMFD.addResampledMagRate(rupMag, 1.0, true);
				simMFD_tectRegMap.get(tectonicRegimes.get(fltSystRupIndex)).addResampledMagRate(rupMag, 1.0, true);
				simMoRate += MagUtils.magToMoment(rupMag);
				
				// add to parent participation MFDs
				List<Integer> parID_list = fltSysRupSet.getParentSectionsForRup(fltSystRupIndex);
				for(int parID:parID_list) {
					if(parentNameFromID_Map.get(parID)==null)
						continue; // we aren't including faults with null parent names
					parentSimPartMFD_FromID_Map.get(parID).addResampledMagRate(rupMag, 1.0, true);
				}

				// USE THIS TO CHECK FOR CONSISTENT ERF SETTINGS
				double aveNormRI_test;
				List<Integer> sectIndicesForRup = fltSysRupSet.getSectionsIndicesForRup(fltSystRupIndex);
				if(aveNormTimeSinceLast) {	// average time since last
					aveNormRI_test = getAveNormTimeSinceLastEventWhereKnown(sectIndicesForRup, eventTimeMillis, sectionArea, dateOfLastForSect, longTermPartRateForSectArray);
				}
				else {
					long aveDateOfLastMillis = getAveDateOfLastEventWhereKnown(sectIndicesForRup, eventTimeMillis, sectionArea, dateOfLastForSect);
					if(aveDateOfLastMillis != Long.MIN_VALUE) {
						double timeSinceLast = (eventTimeMillis-aveDateOfLastMillis)/MILLISEC_PER_YEAR;
						aveNormRI_test = timeSinceLast/aveCondRecurIntervalForFltSysRups[fltSystRupIndex];
					}
					else
						aveNormRI_test = Double.NaN;
				}		
				if(!Double.isNaN(aveNormRI_test) || !Double.isNaN(aveNormRI))
					if((float)aveNormRI_test != (float)aveNormRI)
						throw new RuntimeException("aveNormRI_test != aveNormRI; "+aveNormRI_test+"  vs  "+aveNormRI);

				// compute things that are function of subsection
				int[] sectID_Array = sectIndexArrayForSrcList.get(erf.getSrcIndexForFltSysRup(fltSystRupIndex));
				int numSectInRup=sectID_Array.length;
				double slips[] = getAveSlipOnSectionsForRup(erf, nthRup, rupMag, numSectInRup);

				HistogramFunction sumRI_AlongHist = new HistogramFunction(normRI_AlongStrike.getMinX(), normRI_AlongStrike.getMaxX(), normRI_AlongStrike.getNumX());
				HistogramFunction numRI_AlongHist = new HistogramFunction(normRI_AlongStrike.getMinX(), normRI_AlongStrike.getMaxX(), normRI_AlongStrike.getNumX());
				int ithSectInRup=0;
				for(int sect : sectID_Array) {
					obsSectSlipRateArray[sect] += slips[ithSectInRup];
					long timeOfLastMillis = dateOfLastForSect[sect];
					if(timeOfLastMillis != Long.MIN_VALUE) {
						double normYrsSinceLast = ((eventTimeMillis-timeOfLastMillis)/MILLISEC_PER_YEAR)*longTermPartRateForSectArray[sect];
						normalizedSectRecurIntervals.add(normYrsSinceLast);
						if(tectonicRegimes.get(fltSystRupIndex) == TectonicRegionType.SUBDUCTION_INTERFACE)
							normalizedSubductionSectRIs.add(normYrsSinceLast);
						double normDistAlong = ((double)ithSectInRup+0.5)/(double)numSectInRup;
						sumRI_AlongHist.add(normDistAlong, normYrsSinceLast);
						numRI_AlongHist.add(normDistAlong, 1.0);
						// add to list if paleo site
						if(paleoSitesNormRI_List_Map.keySet().contains(sect)) {
							paleoSitesNormRI_List_Map.get(sect).add(normYrsSinceLast);
						}
					}
					ithSectInRup += 1;
				}
				// now put above averages in normRI_AlongStrike
				if(numSectInRup>10) {
					for(int i =0;i<sumRI_AlongHist.size();i++) {
						double num = numRI_AlongHist.getY(i);
						if(num > 0) {
							normRI_AlongStrike.set(sumRI_AlongHist.getX(i), sumRI_AlongHist.getY(i)/num, 1.0);
						}
					}				
				}


				// reset last event time and increment simulated/obs rate on sections
				for(int sect:sectIndexArrayForSrcList.get(srcIndex)) {
					dateOfLastForSect[sect] = eventTimeMillis;
					//				probModel.setSectDOLE(sect, eventTimeMillis);
					obsSectRateArray[sect] += 1.0; // add the event

					if(sectionRupturedDuringSim[sect]==false) // first time ruptured
						numSectThatRuptured += 1;
					sectionRupturedDuringSim[sect] = true;

					if(rupMag<7.3)
						obsSectRateArrayMlt7pt3[sect] += 1;
					else
						obsSectRateArrayMgt7pt3[sect] += 1;
				}

				// increment time
				currentYear = eventYear;
				currentTimeMillis = eventTimeMillis;
			}

		} catch (IOException e) {
			// TODO Auto-generated catch block
			e.printStackTrace();
		}

		
		double simLoopTimeInMin = ((double)(System.currentTimeMillis()-startRunTime)/(1000.0*60.0));
		if(verbose) System.out.println("Loop took "+simLoopTimeInMin+" min\n");
//		if(resultsDir != null) infoString +="Simulation loop took "+(float)simLoopTimeInMin+" min\n\n";
		
		numSectThatRuptured=0;
		// write out sections that didn't rupture
		try {
			FileWriter sectsNotRupturedWriter = new FileWriter(new File(resultsDir,"sectionsThatDidNotRupture.txt"));
			for(int s=0;s<sectionRupturedDuringSim.length;s++)
				if(sectionRupturedDuringSim[s])
					numSectThatRuptured += 1;
				else
					sectsNotRupturedWriter.write("Section "+s+" never ruptured; targetRate="+(float)longTermPartRateForSectArray[s]+"; name = "+fltSysRupSet.getFaultSectionData(s).getName()+"\n");					
			sectsNotRupturedWriter.close();
		}catch(Exception e) {
			e.printStackTrace();
		}			

		if (verbose) System.out.println("Final fraction of sections that ruptured: "+ (double)numSectThatRuptured/(double)numSections+"\n");

		infoString += "Final fraction of sections that ruptured: "+ (double)numSectThatRuptured/(double)numSections+
				" ("+(numSections-numSectThatRuptured)+" sections didn't rupture)\n\n";
	
		// check that no time to next were zero millisec
//		if(nthRupAtEpochMap.size() != totExpRateAtEventTimeList.size())
//			throw new RuntimeException("nthRupAtEpochMap.size() != totExpRateAtEventTime.size()");

		simMFD.scale(1.0/numYears);
		simMFD.setName("Simulated MFD");
		simMoRate /= numYears;
		for(int parID:parentSimPartMFD_FromID_Map.keySet()) {
			parentSimPartMFD_FromID_Map.get(parID).scale(1.0/numYears);
		}
		double obsTotRate = simMFD.getTotalIncrRate();
		double rateRatio = obsTotRate/targetMFD.getTotalIncrRate();
		String infoString2 = "total rate = "+(float)obsTotRate+" (ratio="+(float)rateRatio+")";
		double wtAveMFD_Ratio = getWtAveMFD_Ratio(simMFD,targetMFD);
		infoString2 = "\nwtAveMFD_Ratio = "+(float)wtAveMFD_Ratio;
		double obsTotRateAbove6pt7 = simMFD.getCumRate(6.75);
		double rateAbove6pt7_Ratio = obsTotRateAbove6pt7/targetMFD.getCumRate(6.75);
		infoString2 += "\ntotal rate >= 6.7 = "+(float)obsTotRateAbove6pt7+" (ratio="+(float)rateAbove6pt7_Ratio+")";
		double moRateRatio = simMoRate/origTotMoRate;
		infoString2 += "\ntotal MoRate = "+(float)simMoRate+" (ratio="+(float)moRateRatio+")";
		simMFD.setInfo(infoString2);
		
		for(TectonicRegionType trt :simMFD_tectRegMap.keySet()) {
			simMFD_tectRegMap.get(trt).scale(1.0/numYears);
			simMFD_tectRegMap.get(trt).setName("Simulated MFD for "+trt);
		}

//		infoString += "\n\nSimulationStats:\n";
//		infoString += "totRate\tratio\ttotRateM>=6.7\tratio\ttotMoRate\tratio\twtAveMFD_Ratio\n";
//		infoString += (float)obsTotRate+"\t"+(float)rateRatio+"\t"
//		+(float)obsTotRateAbove6pt7+"\t"+(float)rateAbove6pt7_Ratio+"\t"
//		+(float)simMoRate+"\t"+(float)moRateRatio+"\t"+(float)wtAveMFD_Ratio;			

		infoString += "\n\nSimulationStats:\n\n"+
				"metric\tsimulated\ttarget\tratio"+
				"\ntotRate\t"+(float)obsTotRate+"\t"+(float)targetMFD.getTotalIncrRate()+"\t"+(float)rateRatio+
				"\ntotRateM>=6.7\t"+(float)obsTotRateAbove6pt7+"\t"+(float)targetMFD.getCumRate(6.75)+"\t"+(float)rateAbove6pt7_Ratio+
				"\ntotMoRate\t"+(float)simMoRate+"\t"+(float)origTotMoRate+"\t"+(float)moRateRatio+
				"\n\nwtAveMFD_Ratio = "+(float)wtAveMFD_Ratio;
				
		
		double[] srcGainsAtMaxRateTimeArray = null;
		double[] srcGainsAtMaxAveGainTimeArray = null;
		//Read srcGainsAtMaxRateTimeArray & srcGainsAtMaxAveGainTimeArray
		if(!isPoisson) {
			srcGainsAtMaxRateTimeArray = new double[erf.getNumFaultSystemSources()];
			srcGainsAtMaxAveGainTimeArray = new double[erf.getNumFaultSystemSources()];
			File srcGainsFile = new File(resultsDir,"srcGainsAtMaxRateAnAveGainTime.txt");
			if(srcGainsFile.exists())
				try {
					List<String> fileLines = Files.readLines(srcGainsFile, Charset.defaultCharset());
					int s=0;
					firstLine = true;
					for (String line:fileLines) {
						if(firstLine) {
							firstLine=false;
							continue;
						}
						String[] st = StringUtils.split(line,"\t");
						int sectIndex = Integer.valueOf(st[0]);
						if(s != sectIndex)
							throw new RuntimeException("bad index");
						srcGainsAtMaxRateTimeArray[s] = Double.valueOf(st[1]);
						srcGainsAtMaxAveGainTimeArray[s] = Double.valueOf(st[2]);
						s+=1;
					}
				} catch (Exception e) {
					ExceptionUtils.throwAsRuntimeException(e);
				}
		}

		
		// ******************* Plot Making **************************

		// MFDs
		// Make approximate confidence bounds
		EvenlyDiscretizedFunc minConfMFD = new EvenlyDiscretizedFunc(targetMFD.getMinX(),targetMFD.getMaxX(),targetMFD.size());
		EvenlyDiscretizedFunc maxConfMFD = new EvenlyDiscretizedFunc(targetMFD.getMinX(),targetMFD.getMaxX(),targetMFD.size());
		minConfMFD.setName("minConfMFD");
		minConfMFD.setInfo("95% confidence bound based on stdom");
		maxConfMFD.setName("maxConfMFD");
		maxConfMFD.setInfo("95% confidence bound based on stdom");
		for(int i=0;i<simMFD.size();i++) {
			double numObs = simMFD.getY(i)*numYears;
			double normStdom = 1.0/Math.sqrt(numObs); // assuming Poisson (COV=1)
			minConfMFD.set(i,simMFD.getY(i)*(1.0-2.0*normStdom));
			maxConfMFD.set(i,simMFD.getY(i)*(1.0+2.0*normStdom));
		}
		ProbModelsPlottingUtils.writeMFD_ComprisonPlot(targetMFD, simMFD, minConfMFD, maxConfMFD, plotsDir);
		
		// MFDs for tectonic regions
		for(TectonicRegionType trt :simMFD_tectRegMap.keySet()) {
			SummedMagFreqDist mfd = simMFD_tectRegMap.get(trt);
			minConfMFD = new EvenlyDiscretizedFunc(targetMFD.getMinX(),targetMFD.getMaxX(),targetMFD.size());
			maxConfMFD = new EvenlyDiscretizedFunc(targetMFD.getMinX(),targetMFD.getMaxX(),targetMFD.size());
			minConfMFD.setName("minConfMFD");
			minConfMFD.setInfo("95% confidence bound based on stdom");
			maxConfMFD.setName("maxConfMFD");
			maxConfMFD.setInfo("95% confidence bound based on stdom");
			for(int i=0;i<mfd.size();i++) {
				double numObs = mfd.getY(i)*numYears;
				double normStdom = 1.0/Math.sqrt(numObs); // assuming Poisson (COV=1)
				minConfMFD.set(i,mfd.getY(i)*(1.0-2.0*normStdom));
				maxConfMFD.set(i,mfd.getY(i)*(1.0+2.0*normStdom));
			}
			ProbModelsPlottingUtils.writeMFD_ComprisonPlot(targetMFD_tectRegMap.get(trt), mfd, minConfMFD, maxConfMFD, plotsDir, trt);
		}


		// make parent section MFD plots
		File parSectMFD_PlotsDir = new File(plotsDir, "parentSectionMFD_Plots");
		if(!parSectMFD_PlotsDir.exists()) parSectMFD_PlotsDir.mkdir();
		Range yAxisRange = new Range(1e-6,0.1); // found by searching for largest Y value
		for(int parID:parentSimPartMFD_FromID_Map.keySet()) {
			IncrementalMagFreqDist targetParMFD = parentTargetPartMFD_FromID_Map.get(parID);
			SummedMagFreqDist mfd = parentSimPartMFD_FromID_Map.get(parID);
			String parentMFD_FileName = parentNameFromID_Map.get(parID).replace(" ","").replace(",","_");
			// the following has incremental plots and rations turned off so I could flip through the results faster
			writeMFD_ComprisonPlot_WithPoissConfBounds(targetParMFD, mfd, (int)numYears, 
					parSectMFD_PlotsDir, parentMFD_FileName, yAxisRange, false);
		}

		// make normalized rup recurrence interval plots
		ArrayList<Double> normalizedRupRecurIntervals = new ArrayList<Double>();
		//			ArrayList<ArrayList<Double>> normalizedRupRecurIntervalsMagDepList = new ArrayList<ArrayList<Double>>();
		HashMap<Double,ArrayList<Double>> normalizedRupRecurIntervalsAperMap = new HashMap<Double,ArrayList<Double>>();

		for(double aper:aperValuesList) {
			normalizedRupRecurIntervalsAperMap.put(aper, new ArrayList<Double>());
		}
		// normalize RIs for subduction zone events
		ArrayList<Double> subductionNormRupRIs = new ArrayList<Double>();

		for(int e=0;e<normRI_ForEventList.size();e++) {
			double normRI = normRI_ForEventList.get(e);
			if(Double.isNaN(normRI))
				continue;
			normalizedRupRecurIntervals.add(normRI);
			if(tectonicRegimes.get(fltSysRupIndexForEventList.get(e)) == TectonicRegionType.SUBDUCTION_INTERFACE)
				subductionNormRupRIs.add(normRI);
			if(numAperValues>0) {
				//					double rupMag = mag_ForEventList.get(e);
				//					double aper = aperModel.getRuptureAperiodicity(rupSetIndex);
				double aper = aperModel.getRuptureAperiodicity(fltSysRupIndexForEventList.get(e));
				normalizedRupRecurIntervalsAperMap.get(aper).add(normRI);

			}
		}
		double aper=Double.NaN;
		if(numAperValues==1)
			aper=aperValuesList.get(0);	// only one value, so include for comparison
		infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedRupRecurIntervals, aper, renewalCalc,
				plotsDir, "Normalized Rupture RIs", "normalizedRupRecurIntervals");		

		// for subduction zones
		infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(subductionNormRupRIs, aper, renewalCalc,
				plotsDir, "Subduction Norm Rup RIs", "normalizedRupRecurIntervals_SubductionZones");		
		
		// now mag-dep:
		if(numAperValues >1) {
			for(double aperVal : aperValuesList) {
				String label = "aper="+aperVal;
				infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedRupRecurIntervalsAperMap.get(aperVal), aperVal, renewalCalc,
						plotsDir, "Norm Rup RIs; "+label, "normRupRecurIntsForTargetAper"+aperVal);
			}
		}


		// make normalized section recurrence interval plots
		aper=Double.NaN;
		infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedSectRecurIntervals, aper, 
				plotsDir, "Normalized Section RIs", "normalizedSectRecurIntervals");	
		// now for subduction zones
		infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedSubductionSectRIs, aper, 
				plotsDir, "Subduction Norm Section RIs", "normalizedSectRIs_SubductionZones");	

		// now mag-dep:
		//			if(numAperValues >1) {
		//				for(int i=0;i<numAperValues;i++) {
		//					String label = magDepAperiodicity.getMagDepAperInfoString(i);
		//					infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedSectRecurIntervalsMagDepList.get(i), aperValues[i], 
		//							otherPlotsDir, "Norm Sect RIs; "+label, "normSectRecurIntsForMagRange"+i);
		//				}
		//			}
		
		// make normalized section hazard rate  plots
		ProbModelsPlottingUtils.writeNormalizedDistHazardRatePlotWithFits(normalizedSectRecurIntervals, 
				plotsDir, "Normalized Section Hazard Rate", "normalizedSectHazardRate");
		// Subduction
		ProbModelsPlottingUtils.writeNormalizedDistHazardRatePlotWithFits(normalizedSubductionSectRIs, 
				plotsDir, "Subduction Section Hazard Rate", "normalizedSectHazardRate_SubductionZones");
		
		// paleo sites norm RIs
//		paleoPlotsDir
		File paleoPlotsDir = new File(plotsDir, "paleoSitesPlots");
		if(!paleoPlotsDir.exists()) paleoPlotsDir.mkdir();
		for(int paleoSiteID : paleoSitesNormRI_List_Map.keySet()) {
			String paleoFileName = paleoSitesNameMap.get(paleoSiteID).replace(" ", "")+"_normRI";
			ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(paleoSitesNormRI_List_Map.get(paleoSiteID), aper, 
					paleoPlotsDir, paleoSitesNameMap.get(paleoSiteID), paleoFileName);	
			paleoFileName = paleoSitesNameMap.get(paleoSiteID).replace(" ", "")+"_hazRate";
			ProbModelsPlottingUtils.writeNormalizedDistHazardRatePlotWithFits(paleoSitesNormRI_List_Map.get(paleoSiteID), 
					paleoPlotsDir, paleoSitesNameMap.get(paleoSiteID), paleoFileName);
		}

		// write infoString
		FileWriter info_fr;
		try {
			info_fr = new FileWriter(new File(resultsDir,"INFO_ForPlots.txt"));
			info_fr.write(infoString);
			info_fr.close();
		} catch (IOException e1) {
			e1.printStackTrace();
		}			

		// plot long-term rate versus time
		if(numYears<1e5)
			ProbModelsPlottingUtils.writeSimExpRateVsTime(nthRupAtEpochMap,totExpRateAtEventTimeList,
				totalLongTermRate, plotsDir);


		// plot simulated versus imposed rup rates
		for(int i=0;i<obsRupRateArray.length;i++) {
			obsRupRateArray[i] = obsRupRateArray[i]/numYears;
		}
		ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(longTermRateOfNthRups, obsRupRateArray, plotsDir, "simVsImposedRupRates", 
				"", "Imposed Rup Rate (/yr)", "Simulated Rup Rate (/yr)",Double.NaN,Double.NaN);


		// plot observed versus imposed section slip rates
		for(int i=0;i<obsSectSlipRateArray.length;i++) {
			obsSectSlipRateArray[i] = obsSectSlipRateArray[i]/numYears;
		}
		ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(longTermSlipRateForSectArray, obsSectSlipRateArray, plotsDir, "simVsImposedSectionSlipRates", 
				"", "Imposed Slip Rate (mm/yr)", "Simulated Slip Rate (mm/yr)", Double.NaN,Double.NaN);				


		// plot observed versus imposed section rates
		double[] numObsOnSectionArray = new double[obsSectRateArray.length];
		for(int i=0;i<obsSectRateArray.length;i++) {
			numObsOnSectionArray[i] = obsSectRateArray[i];
			obsSectRateArray[i] = obsSectRateArray[i]/numYears;
			obsSectRateArrayMlt7pt3[i] = obsSectRateArrayMlt7pt3[i]/numYears;
			obsSectRateArrayMgt7pt3[i] = obsSectRateArrayMgt7pt3[i]/numYears;
		}
		ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(longTermPartRateForSectArray, obsSectRateArray, plotsDir, "simVsImposedSectionPartRates", 
				"", "Imposed Sect Part Rate (/yr)", "Simulated Sect Part Rate (/yr)", Double.NaN,Double.NaN);


		// write map of observed vs imposed section rates
		double[] sectPartRateRatioArray = new double[obsSectRateArray.length];
		double[] sectPartRateRatioObsStdomArray = new double[obsSectRateArray.length];
		double[] sectPartRateRatioExpStdomArray = new double[obsSectRateArray.length];
//		for(int i=0;i<obsSectRateArray.length;i++) {
//			sectPartRateRatioArray[i] = obsSectRateArray[i]/longTermPartRateForSectArray[i];
//			// Compute sigma as Poisson hi to low confidence bound ratio divided by 4.0.
//			// use this for now until PoissonRateFromNinT_Calc is moved out of scratch 
//			double alpha = numObsOnSectionArray[i]+1;  // also called shape parameter
//			double beta = 1d/numYears; 
//			GammaDistribution gd = new GammaDistribution(alpha,beta);
//			sectPartRateRatioSigmaArray[i] = (gd.inverseCumulativeProbability(0.975)/gd.inverseCumulativeProbability(0.025))/4.0;;
//			//				sectPartRateRatioSigmaArray[i] = 0d;
//			//				double low95bound = PoissonRateFromNinT_Calc.getRateForCumulativeProb(numObsOnSectionArray[i], numYears, 0.025);
//			//				double hi95bound = PoissonRateFromNinT_Calc.getRateForCumulativeProb(numObsOnSectionArray[i], numYears, 0.975);
//			//				sectPartRateRatioSigmaArray[i] = (hi95bound/low95bound)4.0;
//		}
		HistogramFunction dist = ProbModelsPlottingUtils.getNormRI_Distribution(normalizedSectRecurIntervals, 0.1);
		double obsCOV=dist.computeCOV();
		for(int i=0;i<obsSectRateArray.length;i++) {
			sectPartRateRatioArray[i] = obsSectRateArray[i]/longTermPartRateForSectArray[i];
			sectPartRateRatioObsStdomArray[i] = obsCOV/Math.sqrt(numObsOnSectionArray[i]);
			sectPartRateRatioExpStdomArray[i] = obsCOV/Math.sqrt(longTermPartRateForSectArray[i]*simDuration);
		}
		ProbModelsPlottingUtils.writeMapOfSimOverTargetPartRates (sectPartRateRatioArray, sectPartRateRatioObsStdomArray,
				sectPartRateRatioExpStdomArray, fltSysRupSet.getFaultSectionDataList(), plotsDir);

		// Turn max source gains into section gains and make map if not poisson
		if(!isPoisson) {
			double[] sectGainsAtMaxRateTimeArray = new double[fltSysRupSet.getNumSections()];
			double[] sectGainsAtMaxAveGainTimeArray = new double[fltSysRupSet.getNumSections()];
			double[] sectLongTermRateArray = new double[fltSysRupSet.getNumSections()];
			for(int n=0; n<erf.getTotNumRupsFromFaultSystem();n++) {
				int[] sectID_Array = sectIndexArrayForSrcList.get(erf.getSrcIndexForNthRup(n));
				for(int s:sectID_Array) {
					// max rate time
					sectGainsAtMaxRateTimeArray[s] += longTermRateOfNthRups[n] * srcGainsAtMaxRateTimeArray[erf.getSrcIndexForNthRup(n)];
					// max ave gain time
					sectGainsAtMaxAveGainTimeArray[s] += longTermRateOfNthRups[n]*srcGainsAtMaxAveGainTimeArray[erf.getSrcIndexForNthRup(n)];
					sectLongTermRateArray[s] += longTermRateOfNthRups[n];
				}
			}
			// turn them into gains
			for(int s=0;s<sectLongTermRateArray.length;s++) {
				sectGainsAtMaxRateTimeArray[s] /= sectLongTermRateArray[s];
				sectGainsAtMaxAveGainTimeArray[s] /= sectLongTermRateArray[s];
			}
			ProbModelsPlottingUtils.writeMapOfSectionProbGains(sectGainsAtMaxRateTimeArray, fltSysRupSet.getFaultSectionDataList(), plotsDir, "mapSectGainsAtMaxRateTime");
			ProbModelsPlottingUtils.writeMapOfSectionProbGains(sectGainsAtMaxAveGainTimeArray, fltSysRupSet.getFaultSectionDataList(), plotsDir, "mapSectGainsAtMaxAveGainTime");
		}


		// write section rates with names
		FileWriter sectRates_fw;
		try {
			sectRates_fw = new FileWriter(new File(resultsDir,"/obsVsImposedSectionPartRates.txt"));
			sectRates_fw.write("sectID\timposedRate\tsimulatedRate\tsimOverImpRateRatio\tsectName\n");
			for(int i=0;i<fltSysRupSet.getNumSections();i++) {
				FaultSection fltData = fltSysRupSet.getFaultSectionData(i);
				sectRates_fw.write(fltData.getSectionId()+"\t"+longTermPartRateForSectArray[i]+"\t"+obsSectRateArray[i]+
						"\t"+sectPartRateRatioArray[i]+"\t"+fltData.getName()+"\n");
			}
			sectRates_fw.close();
		} catch (IOException e1) {
			e1.printStackTrace();
		}


		// OTHER PLOTS BELOW (in "otherPlots" dir)


		// plot ave norm RI along strike
		ProbModelsPlottingUtils.writeNormRI_SlongStrikePlot(normRI_AlongStrike, otherPlotsDir);

		//			// make aveGainVsMagFunction, weighted by rupture rate.  note that these are for all 
		//			//ruptures (not just the one that occurred at each event time)
		//			for(int i=0;i<aveRupProbGainArray.length;i++) aveRupProbGainArray[i] /= numSimulatedRups;
		//			ProbModelsPlottingUtils.writeAveGainVsMagHistPlot(magOfNthRups, aveRupProbGainArray, longTermRateOfNthRups, otherPlotsDir);
		//
		//			// plot ave, min, and max gain of each rupture vs mag (averaged over simulation regardless 
		//			//of whether the event occurred).  Not sure how useful this is. It's a big file
		//			ProbModelsPlottingUtils.writeRupGainMeanMinMaxVsMagPlot(magOfNthRups, aveRupProbGainArray, minRupProbGainArray, maxRupProbGainArray, otherPlotsDir);
		//	
		//			// write out these gains and other stuff (big file)
		//			FileWriter gain_fr;
		//			try {
		//				gain_fr = new FileWriter(new File(otherPlotsDir,"aveRupGainData.txt"));
		//				gain_fr.write("nthRupIndex\taveRupGain\tminRupGain\tmaxRupGain\trupMag\trupLongTermRate\trupCondRI\trupName\n");
		//				for(int i=0;i<aveRupProbGainArray.length;i++) {
		//					gain_fr.write(i+"\t"+aveRupProbGainArray[i]+"\t"+minRupProbGainArray[i]+"\t"+maxRupProbGainArray[i]+"\t"+magOfNthRups[i]
		//							+"\t"+longTermRateOfNthRups[i]+"\t"+aveCondRecurIntervalForFltSysRups[erf.getFltSysRupIndexForNthRup(i)]+"\t"+
		//							erf.getSource(erf.getSrcIndexForNthRup(i)).getName()+"\n");
		//				}
		//				gain_fr.close();
		//			} catch (IOException e1) {
		//				e1.printStackTrace();
		//			}	


		// this makes mag dependent section participation stuff; not sure it's still useful
		ArrayList<String> outStringList = new ArrayList<String>();
		int numSect=fltSysRupSet.getNumSections();
		double[] targetSectRateArrayMlt7pt3 = new double[numSect];
		double[] targetSectRateArrayMgt7pt3 = new double[numSect];
		for(int s=0;s<numSect;s++) {
			double partRateMlow=0;
			double partRateMhigh=0;
			for (int r : fltSysRupSet.getRupturesForSection(s)) {
				double mag = fltSysRupSet.getMagForRup(r);
				if(mag<7.3)
					partRateMlow += fltSysSolution.getRateForRup(r);
				else
					partRateMhigh += fltSysSolution.getRateForRup(r);
			}
			targetSectRateArrayMlt7pt3[s]=partRateMlow;
			targetSectRateArrayMgt7pt3[s]=partRateMhigh;
			outStringList.add(s+"\t"+obsSectRateArray[s]+"\t"+longTermPartRateForSectArray[s]+"\t"+
					(obsSectRateArray[s]/longTermPartRateForSectArray[s])+"\t"+
					targetSectRateArrayMlt7pt3[s]+"\t"+
					obsSectRateArrayMlt7pt3[s]+"\t"+
					obsSectRateArrayMlt7pt3[s]/targetSectRateArrayMlt7pt3[s]+"\t"+
					targetSectRateArrayMgt7pt3[s]+"\t"+
					obsSectRateArrayMgt7pt3[s]+"\t"+
					obsSectRateArrayMgt7pt3[s]/targetSectRateArrayMgt7pt3[s]+"\t"+
					fltSysRupSet.getFaultSectionData(s).getName()+"\n");
		}
		File dataFile2 = new File(resultsDir,"magDepSectRates_magBelowAndAbove7pt3.txt");
		try {
			FileWriter fileWriter = new FileWriter(dataFile2);
			fileWriter.write("secID\tsimRate\ttargetRate\tratio\ttargetLowMrate\tsimLowMrate\tlowRation\ttargetHighMrate\tsimHighMrate\thighRatio\tsectName\n");
			for(String line2:outStringList) {
				fileWriter.write(line2);
			}
			fileWriter.close();
		}catch(Exception e) {
			e.printStackTrace();
		}
		ProbModelsPlottingUtils.writeSimOverImposedVsImposedSecPartRates_Plot(otherPlotsDir, targetSectRateArrayMlt7pt3, 
				obsSectRateArrayMlt7pt3, 10d, numYears, "Mlt7pt3");
		ProbModelsPlottingUtils.writeSimOverImposedVsImposedSecPartRates_Plot(otherPlotsDir, targetSectRateArrayMgt7pt3, 
				obsSectRateArrayMgt7pt3, 10d, numYears, "Mgt7pt3");


		if(verbose) System.out.println("INFO STRING:\n\n"+infoString);
	}
	
	/**
	 * 
	 */
	public static void rupPlotsForMultSimulations(String dirName, String runDirPrefix, String runDirSuffix, 
			int numSims, TimeDepFaultSystemSolutionERF erf, double simDuration) {
		
		String outputInfoString="";
		
		File outputDir = new File(dirName+"/StatsPlotsFor"+numSims+"_Runs");
		if(!outputDir.exists())
			outputDir.mkdir();
		
		FSS_ProbabilityModel probModel = erf.getProbabilityModel();
		UCERF3_ProbabilityModel u3ProbModel = null;
		WG02_ProbabilityModel wgProbModel = null;
		boolean isPoisson = false;
		
		boolean aveRecurIntervals = true; 		// default value applied by WG02
		boolean aveNormTimeSinceLast = true;
		AperiodicityModel aperModel = null;
		EqkProbDistCalc renewalCalc=null;
		if (probModel instanceof UCERF3_ProbabilityModel) {			// U3 calculation type
			u3ProbModel = (UCERF3_ProbabilityModel)probModel;
			aveRecurIntervals = u3ProbModel.getAveragingTypeChoice().isAveRI();
			aveNormTimeSinceLast = u3ProbModel.getAveragingTypeChoice().isAveNTS();
			aperModel = u3ProbModel.getAperiodicityModel();
			renewalCalc = u3ProbModel.getRenewalModelChoice().instance();
		} else if (probModel instanceof WG02_ProbabilityModel) {
			wgProbModel = (WG02_ProbabilityModel)probModel;
			aperModel = wgProbModel.getAperiodicityModel();
			renewalCalc = RenewalModels.BPT.instance();
		}
		else if (probModel instanceof FSS_ProbabilityModel.Poisson) {
			isPoisson = true;
		}
		else
			throw new RuntimeException("Unsupported type of FSS_ProbabilityModel: "+probModel.getName());
		
		
		ArrayList<Double> aperValuesList = new ArrayList<Double>();
		for(int nthRup=0; nthRup<erf.getTotNumRups(); nthRup++) {
			ProbEqkRupture rup = erf.getNthRupture(nthRup);
			int fltSysIndex = erf.getFltSysRupIndexForNthRup(nthRup);
			// aperiodicities list
			if(!isPoisson) {
				double aper =aperModel.getRuptureAperiodicity(fltSysIndex);
				if(!aperValuesList.contains(aper))
					aperValuesList.add(aper);
			}
		}
		int numAperValues = aperValuesList.size();
		
		// temporarily set the forecast as Poisson, to get long-term rates, & no background 
		IncludeBackgroundOption includeBackground = (IncludeBackgroundOption)erf.getParameter(IncludeBackgroundParam.NAME).getValue();
		erf.getParameter(IncludeBackgroundParam.NAME).setValue(IncludeBackgroundOption.EXCLUDE);
		erf.setProbabilityModelChoice(FSS_ProbabilityModels.POISSON);
		erf.updateForecast();
		
		// make the target MFD - 
		SummedMagFreqDist targetMFD=null;
		targetMFD = ERF_Calculator.getTotalMFD_ForERF(erf, 5.05, 9.95, 50, true);
		targetMFD.setName("Target MFD");
		double targetTotMoRate = ERF_Calculator.getTotalMomentRateInRegion(erf, null);
		double targetTotRate = targetMFD.getTotalIncrRate();
		double targetMgt6pt7_Rate = targetMFD.getCumRate(6.75);
		String mfdString = "total rate = "+(float)targetTotRate;
		mfdString += "\ntotal rate >= 6.7 = "+(float)targetMgt6pt7_Rate;
		mfdString += "\ntotal MoRate = "+(float)targetTotMoRate;
		targetMFD.setInfo(mfdString);	
		
		// get HashMap of parent name from parent ID
		HashMap<Integer,String> parentNameFromID_Map = FaultSysSolERF_Calc.getParentSectNameFromID_Map(erf);
		// get HashMap of parent target MFDs
		HashMap<Integer,IncrementalMagFreqDist> parentTargetPartMFD_FromID_Map = new HashMap<Integer,IncrementalMagFreqDist>();
		for(int parID:parentNameFromID_Map.keySet()) {
			String parName = parentNameFromID_Map.get(parID);
			if(parName != null) {
				IncrementalMagFreqDist parMFD = erf.getSolution().calcParticipationMFD_forParentSect(parID, 5.05, 9.95, 50);
				parMFD.setName(parName);
				parMFD.setInfo("Target Participation MFD");
				parentTargetPartMFD_FromID_Map.put(parID,parMFD);
			}
		}


//		// reset ERF to original state
		erf.setCustomProbabilityModel(probModel);
		erf.getParameter(IncludeBackgroundParam.NAME).setValue(includeBackground);
		erf.updateForecast();

		// MFD & MoRate for simulation
		double[] simTotMoRateArray = new double[numSims];
		double[] simTotRateArray = new double[numSims];
		double[] simMgt6pt7_RateArray = new double[numSims];
		double[] wtAveMFD_RatioArray = new double[numSims];
		double[] aveMFD_RatioArray = new double[numSims];

		ArrayList<SummedMagFreqDist> simMFD_List = new ArrayList<SummedMagFreqDist>();
		
		// make HashMap of simulated parent participation MFDs
		HashMap<Integer,ArrayList<SummedMagFreqDist>> parentSimPartMFD_List_FromID_Map = new HashMap<Integer,ArrayList<SummedMagFreqDist>>();
		for(int parID:parentNameFromID_Map.keySet()) {
			String parName = parentNameFromID_Map.get(parID);
			if(parName != null) {
				parentSimPartMFD_List_FromID_Map.put(parID,new ArrayList<SummedMagFreqDist>());
			}
		}
	
		ArrayList<Double> normalizedRupRecurIntervals = new ArrayList<Double>();
		HashMap<Double,ArrayList<Double>> normalizedRupRecurIntervalsAperMap = new HashMap<Double,ArrayList<Double>>();
		for(double aper:aperValuesList) {
			normalizedRupRecurIntervalsAperMap.put(aper, new ArrayList<Double>());
		}
		
		FaultSystemRupSet rupSet = erf.getSolution().getRupSet();

		// read file
		for(int i=1;i<=numSims;i++) {
			try {
				SummedMagFreqDist simMFD = new SummedMagFreqDist(5.05,9.95,50);
				
				HashMap<Integer,SummedMagFreqDist> parentSimPartMFD_FromID_Map = new HashMap<Integer,SummedMagFreqDist>();
				for(int parID:parentNameFromID_Map.keySet()) {
					String parName = parentNameFromID_Map.get(parID);
					if(parName != null) {
						SummedMagFreqDist parMFD = new SummedMagFreqDist(5.05,9.95,50);
						parMFD.setName(parName+" (ID="+parID+")");
						parMFD.setInfo("Simulated Participation MFD");
						parentSimPartMFD_FromID_Map.put(parID,parMFD);
					}
				}

				File dataFile = new File(dirName+"/"+runDirPrefix+i+runDirSuffix+"/sampledEventsData.txt");
				
				BufferedReader reader = new BufferedReader(scratch.UCERF3.utils.UCERF3_DataUtils.getReader(dataFile.toURL()));
//		        Path filePath = Paths.get("/Users/field/Library/CloudStorage/OneDrive-DOI/Field_Other/ERF_Coordination/LongTermTD_2026/Analysis/bptSimulationsU3/Run"+i+"_100k/obsVsImposedSectionPartRates.txt"); 
//		        Charset asciiCharset = Charset.forName("US-ASCII");
//		        BufferedReader reader = Files.newBufferedReader(filePath, asciiCharset);

		        reader.readLine(); // skip header
				int n=0;
				String line;
				while ((line = reader.readLine()) != null) {
					String[] st = StringUtils.split(line,"\t");
					int nthRupIndex = Integer.valueOf(st[0]);
					int fssRupIndex = Integer.valueOf(st[1]);
					double year = Double.valueOf(st[2]);	
					long epoch = Long.valueOf(st[3]);	
					double normRupRI = Double.valueOf(st[4]);	
					double rupMag = Double.valueOf(st[5]);	
					double rupArea = Double.valueOf(st[6]);
					simTotMoRateArray[i-1] += MagUtils.magToMoment(rupMag)/simDuration;	
					simTotRateArray[i-1] += 1.0/simDuration;
					if(rupMag>=6.7)
						simMgt6pt7_RateArray[i-1] += 1.0/simDuration;
					simMFD.addResampledMagRate(rupMag, 1.0, true);
					
					// add to parent participation MFDs
					List<Integer> parID_list = rupSet.getParentSectionsForRup(fssRupIndex);
					for(int parID:parID_list) {
						if(parentNameFromID_Map.get(parID)==null)
							continue; // we aren't including faults with null parent names
						parentSimPartMFD_FromID_Map.get(parID).addResampledMagRate(rupMag, 1.0, true);
					}

					
					if(!Double.isNaN(normRupRI)) {
						normalizedRupRecurIntervals.add(normRupRI);
						if(numAperValues>0) {
							double aper = aperModel.getRuptureAperiodicity(fssRupIndex);
							normalizedRupRecurIntervalsAperMap.get(aper).add(normRupRI);
						}
					}

				}
				simMFD.scale(1.0/simDuration);
				simMFD_List.add(simMFD);
				
				// scale each parent section MFD and add to the simulation list
				for(int parID:parentSimPartMFD_FromID_Map.keySet()) {
					parentSimPartMFD_FromID_Map.get(parID).scale(1.0/simDuration);
					parentSimPartMFD_List_FromID_Map.get(parID).add(parentSimPartMFD_FromID_Map.get(parID));
				}
				
				wtAveMFD_RatioArray[i-1] += getWtAveMFD_Ratio(simMFD, targetMFD);
				aveMFD_RatioArray[i-1] += getAveMFD_Ratio(simMFD, targetMFD);
				
			reader.close();
			} catch (Exception e) {
				ExceptionUtils.throwAsRuntimeException(e);
			}
		}
		
		outputInfoString += getStatsString("Tot Mo Rate", simTotMoRateArray, targetTotMoRate);
		outputInfoString += getStatsString("Tot Rate", simTotRateArray, targetTotRate);
		outputInfoString += getStatsString("Tot Mgt6.7 Rate", simMgt6pt7_RateArray, targetMgt6pt7_Rate);
		outputInfoString += getStatsString("Ave MFD Ratio (wted)", wtAveMFD_RatioArray, 1.0);
		outputInfoString += getStatsString("Ave MFD Ratio (non-wted)", aveMFD_RatioArray, 1.0);
				
		
		// MFD plots
		ProbModelsPlottingUtils.writeMFD_ComprisonPlot(targetMFD, simMFD_List, outputDir);
		
		// Parent Section MPF Plots
		File parMFD_PlotsDir = new File(outputDir, "ParentMFD_Plots");
		if(!parMFD_PlotsDir.exists()) parMFD_PlotsDir.mkdir();
		System.out.println("Num mags outside incremental parent section MFD confidence bounds (out of total in second column)");
		for(int parID:parentSimPartMFD_List_FromID_Map.keySet()) {
			ProbModelsPlottingUtils.writeMFD_ComprisonPlot(parentTargetPartMFD_FromID_Map.get(parID), 
					parentSimPartMFD_List_FromID_Map.get(parID), parMFD_PlotsDir, parentNameFromID_Map.get(parID));
		}
		System.out.println("Done with mags outside confidence bounds.");
		
		double aper=Double.NaN;
		String infoString="";
		if(numAperValues==1)
			aper=aperValuesList.get(0);	// only one value, so include for comparison
		infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedRupRecurIntervals, aper, renewalCalc,
				outputDir, "Normalized Rupture RIs", "normalizedRupRecurIntervals");		

		// now mag-dep:
		if(numAperValues >1) {
			for(double aperVal : aperValuesList) {
				String label = "aper="+aperVal;
				infoString += ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(normalizedRupRecurIntervalsAperMap.get(aperVal), aperVal, renewalCalc,
						outputDir, "Norm Rup RIs; "+label, "normRupRecurIntsForTargetAper"+aperVal);
			}
		}
		outputInfoString += infoString+"\n";
		
		FileWriter infoFile_fw;
		try {
			infoFile_fw = new FileWriter(new File(outputDir,"/INFO_ForRupPlots.txt"));
			infoFile_fw.write(outputInfoString);
			infoFile_fw.close();
		} catch (IOException e1) {
			e1.printStackTrace();
		}
	}
	
	
	public static String getStatsString(String title, double[] dataArray, double targetVal) {
		DescriptiveStatistics stats = new DescriptiveStatistics(dataArray);
		String str=title+":\n\tSim Mean = "+ (float)stats.getMean();
		str += "\n\tTarget = "+ (float)targetVal;
		str += "\n\tSim Vs Target (Ratio) Stats:"+
		"\n\t\tMean = "+(float)(stats.getMean()/targetVal) +
		"\n\t\tStdev = "+(float)(stats.getStandardDeviation()/targetVal) +
		"\n\t\tStdom = "+(float)((stats.getStandardDeviation()/Math.sqrt((double)dataArray.length))/targetVal) +
		"\n\t\tMin = "+(float)(stats.getMin()/targetVal) +
		"\n\t\tMax = "+(float)(stats.getMax()/targetVal) + "\n";
		return str;
	}

	/**
	 * This computes the average ratio of mfd/targetMFD, wted by the square root of the expected
	 * number of samples at each magnitude.
	 * @param mfd
	 * @param targetMFD
	 * @return
	 */
	public static double getWtAveMFD_Ratio(EvenlyDiscretizedFunc mfd, EvenlyDiscretizedFunc targetMFD) {
		double ratioSum = 0;
		double totWt=0;
		for(int i=0;i<mfd.size();i++) {
			double wt = Math.sqrt(targetMFD.getY(i)); // square root of the expected number of observations
			if(targetMFD.getY(i)>0) {
// System.out.println(targetMFD.getX(i)+"\t"+wt); // HERE
				ratioSum += wt*mfd.getY(i)/targetMFD.getY(i);
				totWt += wt;
			}
		}
		return ratioSum/totWt;
	}
	
	
	public static double getAveMFD_Ratio(EvenlyDiscretizedFunc mfd, EvenlyDiscretizedFunc targetMFD) {
		double ratioSum = 0, num = 0;
		for(int i=0;i<mfd.size();i++) {
			if(targetMFD.getY(i)>0) {
				ratioSum += mfd.getY(i)/targetMFD.getY(i);
				num += 1;
			}
		}
		return ratioSum/num;
	}

	
	
	/**
	 * 
	 */
	public static void sectPlotsForMultSimulations(String dirName, String runDirPrefix, String runDirSuffix, 
			int numSims, FaultSystemSolution sol, double simDuration) {
		
		String outputInfoString="";
		
		File outputDir = new File(dirName+"/StatsPlotsFor"+numSims+"_Runs");
		if(!outputDir.exists())
			outputDir.mkdir();
		
		int numSections = 0;
		ArrayList<double[]> simRateArrayList = new ArrayList<double[]>();
		ArrayList<double[]> ratioArrayList = new ArrayList<double[]>();
		double[] targetRateArray=null;
		String[] sectNameArray=null;
		double totMeanRatio = 0, minSectRatio=Double.MAX_VALUE, maxSectRatio=0;

		ArrayList<HistogramFunction> aveSectNormRI_HistList = new ArrayList<HistogramFunction>();
		int maxHistSize=0;
		for(int i=1;i<=numSims;i++) {
			
			// section RI histograms
			HistogramFunction hist = readFirstFuncFromTxtFile(dirName+"/"+runDirPrefix+i+runDirSuffix+"/plots/normalizedSectRecurIntervals.txt", 0.05,0.10);
			aveSectNormRI_HistList.add(hist);
			if(maxHistSize<hist.size())
				maxHistSize=hist.size();

			try {
				File dataFile = new File(dirName+"/"+runDirPrefix+i+runDirSuffix+"/obsVsImposedSectionPartRates.txt");
//				System.out.println(dataFile);

				// compute numSections & create arrays if first simulation
				if(i==1) {
					BufferedReader reader = new BufferedReader(scratch.UCERF3.utils.UCERF3_DataUtils.getReader(dataFile.toURL()));
					String line;
			        reader.readLine(); // skip header
					while ((line = reader.readLine()) != null)
						numSections+=1;
//					System.out.println("numSections="+numSections);
					outputInfoString+="numSections="+numSections+"\n";
					targetRateArray = new double[numSections];
					sectNameArray = new String[numSections];
				}
				
				double[] simRateArray = new double[numSections];
				double[] ratioArray = new double[numSections];
				BufferedReader reader = new BufferedReader(scratch.UCERF3.utils.UCERF3_DataUtils.getReader(dataFile.toURL()));
//		        Path filePath = Paths.get("/Users/field/Library/CloudStorage/OneDrive-DOI/Field_Other/ERF_Coordination/LongTermTD_2026/Analysis/bptSimulationsU3/Run"+i+"_100k/obsVsImposedSectionPartRates.txt"); 
//		        Charset asciiCharset = Charset.forName("US-ASCII");
//		        BufferedReader reader = Files.newBufferedReader(filePath, asciiCharset);

		        reader.readLine(); // skip header
				int s=0;
				String line;
				while ((line = reader.readLine()) != null) {
					String[] st = StringUtils.split(line,"\t");
					int sectIndex = Integer.valueOf(st[0]);
					targetRateArray[s] = Double.valueOf(st[1]);
					simRateArray[s] = Double.valueOf(st[2]);
					double ratio = Double.valueOf(st[3]);
					ratioArray[s] = ratio;
					totMeanRatio += ratio;
					sectNameArray[s] = st[4];
					if(s != sectIndex)
						throw new RuntimeException("bad index");
					s+=1;
				}
				simRateArrayList.add(simRateArray);
				ratioArrayList.add(ratioArray);
				
				reader.close();
			} catch (Exception e) {
				ExceptionUtils.throwAsRuntimeException(e);
			}
		}
		totMeanRatio /= (numSections*numSims);
		outputInfoString+="totMeanRatio="+totMeanRatio+"\n";


		double[] simRateMeanArray = new double[numSections];
		double[] simRateStdevArray = new double[numSections];
		double[] simRateStdomArray = new double[numSections];
		double[] ratioMeanArray = new double[numSections];
		double[] ratioStdevArray = new double[numSections];
		double[] ratioStdomArray = new double[numSections];
		double[] ratioMeanFirstHalf = new double[numSections];
		double[] ratioMeanLastHalf = new double[numSections];
//		double[] simNormError = new double[numSections];
		double[] simFractStdom = new double[numSections];

		double minMeanRatio = Double.MAX_VALUE; // min ave among sections
		double maxMeanRatio = -Double.MAX_VALUE; // max ave among sections
		double minMeanRate = Double.MAX_VALUE;
		double maxFractError = -Double.MAX_VALUE;
		int indexForMaxFractError=-1;
		HistogramFunction ratioHist = new HistogramFunction(0d,16d,401);
		HistogramFunction ratioHistWted = new HistogramFunction(0d,16d,161);
		for(int s=0;s<numSections;s++) {
			DescriptiveStatistics simRateStats = new DescriptiveStatistics();
			DescriptiveStatistics ratioStats = new DescriptiveStatistics();
			for(int i=0;i<numSims;i++) {
				simRateStats.addValue(simRateArrayList.get(i)[s]);
				ratioStats.addValue(ratioArrayList.get(i)[s]);
				if(i<numSims/2)
					ratioMeanFirstHalf[s]+=ratioArrayList.get(i)[s]/((numSims/2)); //*totMeanRatio);
				else
					ratioMeanLastHalf[s]+=ratioArrayList.get(i)[s]/((numSims/2)); //*totMeanRatio);
			}
			simRateMeanArray[s] = simRateStats.getMean();
			if(minMeanRate>simRateMeanArray[s]) minMeanRate=simRateMeanArray[s];
			simRateStdevArray[s] = simRateStats.getStandardDeviation();
			simRateStdomArray[s] = simRateStdevArray[s]/Math.sqrt(numSims);
			ratioMeanArray[s] = ratioStats.getMean();
			if(minMeanRatio>ratioMeanArray[s]) minMeanRatio=ratioMeanArray[s];
			if(maxMeanRatio<ratioMeanArray[s]) maxMeanRatio=ratioMeanArray[s];
			ratioStdevArray[s] = ratioStats.getStandardDeviation();
			ratioStdomArray[s] = ratioStats.getStandardDeviation()/Math.sqrt(numSims);
//			simNormError[s] = (simRateMeanArray[s]/1.088-targetRateArray[s])/simRateStdomArray[s];
			simFractStdom[s] = simRateStdomArray[s]/simRateMeanArray[s];
			if(maxFractError<simFractStdom[s]) {
				maxFractError=simFractStdom[s];
				indexForMaxFractError=s;
			}
			if(minSectRatio>ratioMeanArray[s]) minSectRatio=ratioMeanArray[s];
			if(maxSectRatio<ratioMeanArray[s]) maxSectRatio=ratioMeanArray[s];
			if(ratioMeanArray[s]<ratioHist.getMaxX()) {
				ratioHist.add(ratioMeanArray[s], 1.0);
				ratioHistWted.add(ratioMeanArray[s], ratioMeanArray[s]/ratioStdomArray[s]);
			}
		}
		ratioHist.normalizeBySumOfY_Vals();
		ratioHistWted.normalizeBySumOfY_Vals();
//		System.out.println("minMeanRate="+minMeanRate+"\tN="+(float)minMeanRate*1e6);
//		System.out.println("maxFractStdom="+maxFractError+"\ttargetRate="+targetRateArray[indexForMaxFractError]);
//		System.out.println("minSectRatio="+minSectRatio+"\nmaxSectRatio="+maxSectRatio);
//		System.out.println("ratioHist:\n"+ratioHist);
//		System.out.println("ratioHistWted:\n"+ratioHistWted);
		
		outputInfoString+="minMeanRate="+minMeanRate+"\tN="+(float)minMeanRate*1e6+"\n";
		outputInfoString+="maxFractStdom="+maxFractError+"\ttargetRate="+targetRateArray[indexForMaxFractError]+"\n";
		outputInfoString+="minSectRatio="+minSectRatio+"\nmaxSectRatio="+maxSectRatio+"\n";
		outputInfoString+="\nratioHist:\n"+ratioHist+"\n";
		outputInfoString+="\nratioHistWted:\n"+ratioHistWted+"\n";
				
		// following used to verify calculation in Excel
//		System.out.println("Values for maxFractStdom:");
//		for(int i=0;i<numSims;i++) {
//			System.out.println(simRateArrayList.get(i)[indexForMaxFractError]);
//		}
		
		
		PearsonsCorrelation pCorr = new PearsonsCorrelation();
		double corrCoeff = pCorr.correlation(ratioMeanFirstHalf, ratioMeanLastHalf);
		outputInfoString += "PearsonsCorrelation Coeff for first vs second half = "+corrCoeff+"\n";

		ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(ratioMeanFirstHalf, ratioMeanLastHalf, outputDir, "RatioSimFirstHalf_vs_RatioSimLastHalf_SectionPartRates", 
				"", "RatioSimFirstHalf Sect Part Rate (/yr)", "RatioSimLastHalf Sect Part Rate (/yr)", 0.5,2.0);


		ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(targetRateArray, simRateMeanArray, outputDir, "aveSimVsImposedSectionPartRates", 
				"", "Imposed Sect Part Rate (/yr)", "Ave Simulated Sect Part Rate (/yr)", Double.NaN,Double.NaN);

//		ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(targetArray, ratioMeanArray, outputDir, "aveSimVsImposedRatioSectionPartRates", 
//				"", "Imposed Sect Part Rate (/yr)", "AveSimulated/Imposed Sect Part Rate (/yr)", Double.NaN,Double.NaN);
//		
		DefaultXY_DataSet ratioFunc = new DefaultXY_DataSet(targetRateArray,ratioMeanArray);
		ratioFunc.setInfo("minMeanRatio="+(float)minMeanRatio+"\nmaxMeanRatio="+(float)maxMeanRatio);
		ArrayList<XY_DataSet> funcs = new ArrayList<XY_DataSet>();
		funcs.add(ratioFunc);
		ArrayList<PlotCurveCharacterstics> plotChars = new ArrayList<PlotCurveCharacterstics>();
		plotChars.add(new PlotCurveCharacterstics(PlotSymbol.FILLED_CIRCLE, 0.5f, Color.RED));
		Range xAxisRange = new Range(1e-5,4e-2);
		Range yAxisRange = new Range(0,2);
		boolean logX = true;
		boolean logY = false;
		double widthInches = 7.0; // inches
		double heightInches = 6.0; // inches
		boolean popupWindow = false;
		ProbModelsPlottingUtils.writeAndOrPlotFuncs(funcs,plotChars,"","Imposed Sect Part Rate (/yr)","AveSimulated/Imposed Sect Part Rate (/yr)",xAxisRange,yAxisRange,
				logX,logY,widthInches,heightInches, new File(outputDir,"aveSimVsImposedRatioSectionPartRates"), popupWindow);

		
		ArrayList<XY_DataSet> histFuncs = new ArrayList<XY_DataSet>();
		ratioHist.setInfo("mean="+(float)ratioHist.computeMean()+"\nCOV="+(float)ratioHist.computeCOV());
		histFuncs.add(ratioHist);
		ArrayList<PlotCurveCharacterstics> histPlotChars = new ArrayList<PlotCurveCharacterstics>();
		histPlotChars.add(new PlotCurveCharacterstics(PlotLineType.HISTOGRAM, 1f, Color.GRAY));
		ProbModelsPlottingUtils.writeAndOrPlotFuncs(
				histFuncs, 
				histPlotChars, 
				"",
				"Section Ratio",
				"PDF",
				new Range(0.5,1.5),
				new Range(0,1.1*ratioHist.getMaxY()),
				false,
				false,
				4d,
				3d,
				new File(outputDir,"sectRateRatiosHistogram"), 
				false);

		
		// make aveSectNormRI_Hist here so it can be used in what follows (this is plotted below)
		HistogramFunction aveSectNormRI_Hist = new HistogramFunction(0.05,maxHistSize,0.10);
		for(HistogramFunction hist:aveSectNormRI_HistList) {
			for(int n=0;n<hist.size();n++)
				aveSectNormRI_Hist.add(n,hist.getY(n)/(double)numSims);
		}

		// comute exected fractional stdom for each section
		double[] expFractStdom = new double[simFractStdom.length];
		double sectCOV = aveSectNormRI_Hist.computeCOV();
		for(int i=0;i<simFractStdom.length;i++) {
			expFractStdom[i] = sectCOV/Math.sqrt(targetRateArray[i]*numSims*simDuration);
		}
		
		// plot computed normalized stdom as a function or rate for each section
		DefaultXY_DataSet stdomVsRateFunc = new DefaultXY_DataSet(targetRateArray,simFractStdom);
		ArrayList<XY_DataSet> funcs2 = new ArrayList<XY_DataSet>();
		funcs2.add(stdomVsRateFunc);
		// make the predicted stdom curve
		DefaultXY_DataSet predStdomVsRateFunc = new DefaultXY_DataSet(targetRateArray,expFractStdom);
		predStdomVsRateFunc.setInfo("Curve predicted from ave section COV and expected number of observations");
		funcs2.add(predStdomVsRateFunc);
		plotChars.add(new PlotCurveCharacterstics(PlotSymbol.FILLED_CIRCLE, 0.5f, Color.BLACK));
		xAxisRange = new Range(1e-5,4e-2);
		yAxisRange = null;
		logX = true;
		logY = false;
		widthInches = 7.0; // inches
		heightInches = 6.0; // inches
		popupWindow = false;
		ProbModelsPlottingUtils.writeAndOrPlotFuncs(funcs2,plotChars,"","Imposed Sect Part Rate (/yr)","simFractStdom",xAxisRange,yAxisRange,
				logX,logY,widthInches,heightInches, new File(outputDir,"simFractStdomVsImposedRatioSectionPartRates"), popupWindow);

		
		
		DefaultXY_DataSet ratioVsNormStdomFunc = new DefaultXY_DataSet(simFractStdom,ratioMeanArray);
		ArrayList<XY_DataSet> funcs3 = new ArrayList<XY_DataSet>();
		funcs3.add(ratioVsNormStdomFunc);
		xAxisRange = new Range(0,0.005);
		yAxisRange = new Range(0.8,1.2);
		logX = false;
		logY = false;
		widthInches = 7.0; // inches
		heightInches = 6.0; // inches
		popupWindow = false;
		ProbModelsPlottingUtils.writeAndOrPlotFuncs(funcs3,plotChars,"","simFractStdom","AveSimulated/Imposed Sect Part Rate (/yr)",xAxisRange,yAxisRange,
				logX,logY,widthInches,heightInches, new File(outputDir,"simRateRatioVsSimFractStdom"), popupWindow);

		// look only at data with very small fractStdom (0.5%)
		int num =0;
		double fractStdomThresh=0.005;
		for(int s=0;s<simFractStdom.length;s++)
			if(simFractStdom[s]<fractStdomThresh) num+=1;
		double[] subsetObsRate = new double[num];
		double[] subsetTargetRate = new double[num];
		double[] subsetRatioMeanFirst5 = new double[num];
		double[] subsetRatioMeanLast5 = new double[num];

		num=0;
		double aveRatio=0;
		double wtAveRatio=0;
		double totWt=0;
		for(int s=0;s<simFractStdom.length;s++) {
			if(simFractStdom[s]<fractStdomThresh) {
				subsetObsRate[num] = simRateMeanArray[s];
				subsetTargetRate[num] = targetRateArray[s];
				aveRatio+=subsetObsRate[num]/subsetTargetRate[num];
				subsetRatioMeanFirst5[num] = ratioMeanFirstHalf[s];
				subsetRatioMeanLast5[num] = ratioMeanLastHalf[s];
				num+=1;
			}
			wtAveRatio += (simRateMeanArray[s]/targetRateArray[s])/(simFractStdom[s]*simFractStdom[s]);
			totWt += 1/(simFractStdom[s]*simFractStdom[s]);
		}
		aveRatio /= subsetObsRate.length;
		wtAveRatio /= totWt;
//		System.out.println("Select data are defined as having a simFractStdom less than "+fractStdomThresh);
//		System.out.println("aveRatio for select data: "+aveRatio);
//		System.out.println("wtAveRatio: "+ wtAveRatio);
		outputInfoString += "Select data are defined as having a simFractStdom less than "+fractStdomThresh+"\n";
		outputInfoString += "aveRatio for select data: "+aveRatio+"\n";
		outputInfoString += "wtAveRatio: "+ wtAveRatio+"\n";

		ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(subsetTargetRate, subsetObsRate, outputDir, "selectAveSimVsImposedSectionPartRates", 
				"", "Select Imposed Part Rate (/yr)", "Select Ave Sim Part Rate (/yr)", Double.NaN,Double.NaN);

		ProbModelsPlottingUtils.writeSimVsImposedRateScatterPlot(subsetRatioMeanFirst5, subsetRatioMeanLast5, outputDir, "selectRatioSimFirstHalf_vs_RatioSimLastHalf_SectionPartRates", 
				"", "Select RatioSimFirstHalf Sect Part Rate (/yr)", "Select RatioSimLastHalf Sect Part Rate (/yr)", 0.5,2.0);

		
//		Plot aveSectNormRI_Hist
//		System.out.println("maxHistSize="+maxHistSize);
//		System.out.println(aveSectNormRI_Hist);
		ArrayList<EvenlyDiscretizedFunc> funcList = new ArrayList<EvenlyDiscretizedFunc>();
		funcList.add(aveSectNormRI_Hist);
		// now make the list of best-fit functions for the plot
		funcList.addAll(ProbModelsPlottingUtils.getRenewalModelFunctionFitsToDist(aveSectNormRI_Hist));
		aveSectNormRI_Hist.setName("Norm Sect RI Dist");
		String info = "ObsMean, ObsCOV, bestFitBPTmean, bestFitBPTaper, bestFitWeibullmean, bestFitWeibullAper\n"+
				(float)aveSectNormRI_Hist.computeMean()+", "+(float)aveSectNormRI_Hist.computeCOV();
		EvenlyDiscretizedFunc bptDist = (EvenlyDiscretizedFunc)funcList.get(1);
		info += ", "+bptDist.getInfo().split("\n")[1];
		EvenlyDiscretizedFunc weibullDist = (EvenlyDiscretizedFunc)funcList.get(3);
		info += ", "+weibullDist.getInfo().split("\n")[1];
		aveSectNormRI_Hist.setInfo(info);
		ProbModelsPlottingUtils.writeNormalizedDistPlotWithFits(funcList, outputDir, "Ave Normalized Section RIs", 
				"aveSectNormRI_Hist");

		//make hazard rate plot
		EvenlyDiscretizedFunc hazardRate = getHazardRateFuncFromPDF(aveSectNormRI_Hist);
		ArrayList<XY_DataSet> hazRatefuncs = new ArrayList<XY_DataSet>();
		plotChars = new ArrayList<PlotCurveCharacterstics>();
		for(HistogramFunction hist:aveSectNormRI_HistList) {
			hazRatefuncs.add(getHazardRateFuncFromPDF(hist));
			plotChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 1f, Color.PINK));
		}
		hazRatefuncs.add(hazardRate);
		plotChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 2f, Color.RED));
		//BPT & Weibull tests
		HistogramFunction bptHist =new HistogramFunction(bptDist.getMinX(),bptDist.size(), bptDist.getDelta());
		for(int i=0;i<bptHist.size();i++)
			bptHist.set(i,bptDist.getY(i));
		bptHist.setInfo(bptDist.getInfo());
		bptHist.setName(bptDist.getName());
		hazRatefuncs.add(getHazardRateFuncFromPDF(bptHist));
		HistogramFunction weibullHist =new HistogramFunction(weibullDist.getMinX(),weibullDist.size(), weibullDist.getDelta());
		for(int i=0;i<weibullDist.size();i++)
			weibullHist.set(i,weibullDist.getY(i));
		weibullHist.setInfo(weibullDist.getInfo());
		weibullHist.setName(weibullDist.getName());
		hazRatefuncs.add(getHazardRateFuncFromPDF(weibullHist));
		plotChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 1f, Color.BLACK));
		plotChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 1f, Color.GREEN));
		String xAxisLabel = "Norm Time Since Last (yrs)";
		String yAxisLabel = "Hazard Rate";
		xAxisRange = new Range(0, 5);
		yAxisRange = new Range(0, 5);
		logX = false;
		logY = false;
		widthInches = 7; // inches
		heightInches = 6; // inches
		popupWindow = false;
		ProbModelsPlottingUtils.writeAndOrPlotFuncs(hazRatefuncs,plotChars,"",xAxisLabel,yAxisLabel,xAxisRange,yAxisRange,
				logX,logY,widthInches,heightInches, new File(outputDir,"aveSectHazardRateFunc"), popupWindow);

		
		
		// make map
		try {
			FaultSystemRupSet rupSet = sol.getRupSet();
			List<? extends FaultSection> subSects = rupSet.getFaultSectionDataList();
			Color[] sectColorArray = new Color[subSects.size()];
			GeographicMapMaker mapMaker = new GeographicMapMaker(subSects);
			mapMaker.setWriteGeoJSON(true);
			mapMaker.clearSectScalars();
			
			List<Color> sectColorList = new ArrayList<>();
			for (int i=0;i<ratioMeanArray.length;i++) {
				Color color = Color.black; // default if ration unconstrained
				if(expFractStdom[i]<0.02 && simFractStdom[i]<0.02) {
//					color = ProbModelsPlottingUtils.getRatioMapColor(ratioMeanArray[i], simFractStdom[i]);
					color = ProbModelsPlottingUtils.getRatioMapColor(ratioMeanArray[i]/totMeanRatio, simFractStdom[i]);
				}
				sectColorList.add(color);
			}
			outputInfoString+="\nRatio values in sectPartRatioMap are corrected by totMeanRatio\n\n";
			mapMaker.plotSectColors(sectColorList, null, null);
			mapMaker.setSectNaNChar(new PlotCurveCharacterstics(PlotLineType.SOLID, 1f, new Color(0, 0, 255)));
			mapMaker.plot(outputDir, "sectPartRatioMap", " ");
		} catch (IOException e) {
			e.printStackTrace();
		}
		
		// make map scale
		ProbModelsPlottingUtils.plotScaleForSectRatioWithUncert(outputDir);
		
//		System.out.println("totMeanRatio="+totMeanRatio+"\nminMeanSectRatio="+minMeanRatio+"\nmaxMeanSectRatio="+maxMeanRatio);
		outputInfoString += "totMeanRatio="+totMeanRatio+"\nminMeanSectRatio="+minMeanRatio+"\nmaxMeanSectRatio="+maxMeanRatio+"\n";

		
		FileWriter sectRates_fw;
		FileWriter infoFile_fw;
		try {
			sectRates_fw = new FileWriter(new File(outputDir,"/AveSectionPartRatesData.csv"));
			sectRates_fw.write("sectID,simRate,targetRate,ratio,simFractStdom,sectName\n");
			for(int i=0;i<targetRateArray.length;i++) {
				String sectName = sectNameArray[i].replace(","," ");
				sectRates_fw.write(i+","+simRateMeanArray[i]+","+targetRateArray[i]+","+ratioMeanArray[i]+","+simFractStdom[i]+","+sectName+"\n");
			}
			sectRates_fw.close();
			
			infoFile_fw = new FileWriter(new File(outputDir,"/INFO_ForSectPlots.txt"));
			infoFile_fw.write(outputInfoString);
			infoFile_fw.close();

		} catch (IOException e1) {
			e1.printStackTrace();
		}

	}

	/**
	 * The number of points in the function can be variable
	 * @param fileName
	 * @param startX
	 * @param deltaX
	 * @return
	 */
	private static HistogramFunction readFirstFuncFromTxtFile(String fileName, double startX, double deltaX) {
		HistogramFunction hist = null;
		try {
			File dataFile = new File(fileName);
			
			String lineMarker = "Data[x,y]:";
			boolean foundIt = false;
			ArrayList<Double> yValsList = new ArrayList<Double>();
			int numX = 0;
			
//			System.out.println("Reading file "+fileName);
			
			double testX = startX;
			
			BufferedReader reader = new BufferedReader(scratch.UCERF3.utils.UCERF3_DataUtils.getReader(dataFile.toURL()));
			String line;
			while ((line = reader.readLine()) != null) {
				if(!foundIt || line.contains(lineMarker)) {
					if(line.contains(lineMarker)) {
//						System.out.println("FOUND IT");
						foundIt=true;
					}
					continue;
				}
				String[] st = line.trim().split("\\s+");
				if(st.length == 2) {
					numX+=1;
					double ratioX = testX/Double.valueOf(st[0]);
					if( ratioX<0.9999 || ratioX> 1.0001)
						throw new RuntimeException("Problem with x-axis values");
					yValsList.add(Double.valueOf(st[1]));
//					System.out.println(Double.valueOf(st[0])+", "+Double.valueOf(st[1]));
					testX += deltaX;					
				}
				else
					break;
			}
			if(numX != yValsList.size())
				throw new RuntimeException("Problem with number of x-axis values");
			hist = new HistogramFunction(startX,numX,deltaX);
			for(int i=0;i<yValsList.size();i++)
				hist.set(i,yValsList.get(i));
//			System.out.println(hist);

		} catch (Exception e) {
			ExceptionUtils.throwAsRuntimeException(e);
		}
		return hist;
	}


	public static EvenlyDiscretizedFunc getHazardRateFuncFromPDF(HistogramFunction pdf) {
		HistogramFunction cdf = pdf.getCumulativeDistFunctionWithHalfBinOffset();
		cdf.scale(1.0/cdf.getMaxY());
		EvenlyDiscretizedFunc hazardRate = pdf.deepClone();
		for(int i=0;i<hazardRate.size();i++)
			hazardRate.set(i,pdf.getY(i)/(1.0-cdf.getInterpolatedY(pdf.getX(i))));
		return hazardRate;
	}
	
	
	/**
	 * Move this to ProbModelsPlottingUtils when the latter is moved out of opensha-dev
	 * 
	 * @param targetMFD
	 * @param obsMFD
	 * @param numYears
	 * @param outputDir
	 * @param faultName
	 * @param yAxisRange
	 */
	public static void writeMFD_ComprisonPlot_WithPoissConfBounds(IncrementalMagFreqDist targetMFD, IncrementalMagFreqDist obsMFD,
			int numYears, File outputDir, String faultName, Range yAxisRange, boolean includeRatios) {

		String faultNameForFile = null;
		if(faultName != null && !faultName.equals("")) 
			faultNameForFile = faultName.replace(" ","").replace(",","_");

		double maxX = Math.ceil(targetMFD.getMaxMagWithNonZeroRate()/0.5)*0.5;
		double minX = Math.floor(targetMFD.getMinMagWithNonZeroRate()/0.5)*0.5;
		
		EvenlyDiscretizedFunc targetCumMFD = targetMFD.getCumRateDistWithOffset();
		EvenlyDiscretizedFunc obsCumMFD = obsMFD.getCumRateDistWithOffset();
		
		EvenlyDiscretizedFunc minConfMFD = new EvenlyDiscretizedFunc(obsMFD.getMinX(),obsMFD.getMaxX(),obsMFD.size());
		EvenlyDiscretizedFunc maxConfMFD = new EvenlyDiscretizedFunc(obsMFD.getMinX(),obsMFD.getMaxX(),obsMFD.size());
		minConfMFD.setName("minConfMFD");
		minConfMFD.setInfo("Lower 95% confidence bound based on stdom");
		maxConfMFD.setName("maxConfMFD");
		maxConfMFD.setInfo("Upper 95% confidence bound based on stdom");

		EvenlyDiscretizedFunc minConfCumMFD = new EvenlyDiscretizedFunc(obsCumMFD.getMinX(),obsCumMFD.getMaxX(),obsCumMFD.size());
		EvenlyDiscretizedFunc maxConfCumMFD = new EvenlyDiscretizedFunc(obsCumMFD.getMinX(),obsCumMFD.getMaxX(),obsCumMFD.size());
		minConfCumMFD.setName("minConfCumMFD");
		minConfCumMFD.setInfo("Lower 95% confidence bound based on stdom");
		maxConfCumMFD.setName("maxConfCumMFD");
		maxConfCumMFD.setInfo("Upper 95% confidence bound based on stdom");

		for(int i=0;i<obsMFD.size();i++) {
			int numObs = (int)Math.round(obsMFD.getY(i)*numYears);				
			if(targetMFD.getY(i)>0) {
				double[] rateArray = PoissonRateFromNinT_Calc.getRatesFor95PercentConfBounds(numObs, numYears);
				minConfMFD.set(i,rateArray[0]);
				maxConfMFD.set(i,rateArray[1]);					
			}
			else {
				minConfMFD.set(i,0.0);
				maxConfMFD.set(i,0.0);					
			}
		}
		
		for(int i=0;i<obsCumMFD.size();i++) {
			int numObs = (int)Math.round(obsCumMFD.getY(i)*numYears);				
			if(targetCumMFD.getY(i)>0) {
				double[] rateArray = PoissonRateFromNinT_Calc.getRatesFor95PercentConfBounds(numObs, numYears);
				minConfCumMFD.set(i,rateArray[0]);
				maxConfCumMFD.set(i,rateArray[1]);					
			}
			else {
				minConfCumMFD.set(i,0.0);
				maxConfCumMFD.set(i,0.0);					
			}
		}
		
		UncertainArbDiscFunc obdsUncertMFD = new UncertainArbDiscFunc(obsMFD,minConfMFD,maxConfMFD,UncertaintyBoundType.CONF_95);
		UncertainArbDiscFunc obdsUncertCumMFD = new UncertainArbDiscFunc(obsCumMFD,minConfCumMFD,maxConfCumMFD,UncertaintyBoundType.CONF_95);
		ArrayList<XY_DataSet> funcs = new ArrayList<XY_DataSet>();
		funcs.add(targetMFD);
		funcs.add(obdsUncertMFD);
		funcs.add(obdsUncertMFD);
//		funcs.add(obsMFD);
//		funcs.add(minConfMFD);
//		funcs.add(maxConfMFD);
		funcs.add(targetCumMFD);
		funcs.add(obdsUncertCumMFD);
		funcs.add(obdsUncertCumMFD);
//		funcs.add(obsCumMFD);
//		funcs.add(minConfCumMFD);
//		funcs.add(maxConfCumMFD);
		ArrayList<PlotCurveCharacterstics> plotChars = new ArrayList<PlotCurveCharacterstics>();
		plotChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 1f, Color.BLACK));
		plotChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 1f, Color.RED));
		plotChars.add(new PlotCurveCharacterstics(PlotLineType.SHADED_UNCERTAIN_TRANS, 1f, new Color(255,128,128)));
//		plotChars.add(new PlotCurveCharacterstics(PlotLineType.DOTTED, 1f, Color.RED));
		plotChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 2f, Color.BLACK));
		plotChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 2f, Color.RED));
		plotChars.add(new PlotCurveCharacterstics(PlotLineType.SHADED_UNCERTAIN_TRANS, 2f, new Color(255,128,128)));
//		plotChars.add(new PlotCurveCharacterstics(PlotLineType.DOTTED, 2f, Color.RED));

		String plotName = faultName+" MFD Comparsion";
		String xAxisLabel = "Magnitude";
		String yAxisLabel = "Rate (per year)";
		Range xAxisRange = new Range(minX,maxX);
		boolean logX = false;
		boolean logY = true;
		double widthInches = 7; // inches
		double heightInches = 6; // inches
		String fileNamePrefix = "magFreqDists";
		if(faultNameForFile != null)
			fileNamePrefix = faultNameForFile+"_"+fileNamePrefix;
		boolean popupWindow = false;
		ProbModelsPlottingUtils.writeAndOrPlotFuncs(funcs,plotChars,plotName,xAxisLabel,yAxisLabel,xAxisRange,yAxisRange,
				logX,logY,widthInches,heightInches, new File(outputDir,fileNamePrefix), popupWindow);
		
		
		// make ratio plot
		if(includeRatios) {
			EvenlyDiscretizedFunc obsRatioMFD = new EvenlyDiscretizedFunc(targetMFD.getMinX(),targetMFD.getMaxX(),targetMFD.size());
			EvenlyDiscretizedFunc minConfRatioMFD = new EvenlyDiscretizedFunc(targetMFD.getMinX(),targetMFD.getMaxX(),targetMFD.size());
			EvenlyDiscretizedFunc maxConfRatioMFD = new EvenlyDiscretizedFunc(targetMFD.getMinX(),targetMFD.getMaxX(),targetMFD.size());
			EvenlyDiscretizedFunc targetRatioMFD = new EvenlyDiscretizedFunc(targetMFD.getMinX(),targetMFD.getMaxX(),targetMFD.size());
			minConfRatioMFD.setName("minConfRatioMFD");
			minConfRatioMFD.setInfo("Lower 95% confidence bound based on stdom");
			maxConfRatioMFD.setName("maxConfRatioMFD");
			maxConfRatioMFD.setInfo("Upper 95% confidence bound based on stdom");
			for(int m=0;m<targetMFD.size();m++) {
				targetRatioMFD.set(m,targetMFD.getY(m)/targetMFD.getY(m));
				obsRatioMFD.set(m,obsMFD.getY(m)/targetMFD.getY(m));
				minConfRatioMFD.set(m,minConfMFD.getY(m)/targetMFD.getY(m));
				maxConfRatioMFD.set(m,maxConfMFD.getY(m)/targetMFD.getY(m));
			}
			funcs = new ArrayList<XY_DataSet>();
			funcs.add(targetRatioMFD);
			funcs.add(obsRatioMFD);
			funcs.add(minConfRatioMFD);
			funcs.add(maxConfRatioMFD);
			plotName = "MFD Ratio (to target)";
			yAxisLabel = "Ratio";
			yAxisRange = new Range(0,2);
			logY = false;
			fileNamePrefix = "magFreqDistRatio";
			if(faultNameForFile != null)
				fileNamePrefix = faultNameForFile+"_"+fileNamePrefix;
			ProbModelsPlottingUtils.writeAndOrPlotFuncs(funcs,plotChars,plotName,xAxisLabel,yAxisLabel,xAxisRange,yAxisRange,
					logX,logY,widthInches,heightInches, new File(outputDir,fileNamePrefix), popupWindow);
		}
	}



	public static void main(String[] args) {

	}

}
