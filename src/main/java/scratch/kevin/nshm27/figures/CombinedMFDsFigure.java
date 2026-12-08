package scratch.kevin.nshm27.figures;

import static scratch.kevin.nshm27.figures.NSHM27_PaperPaths.*;

import java.awt.Color;
import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

import org.jfree.chart.plot.DatasetRenderingOrder;
import org.jfree.chart.ui.RectangleAnchor;
import org.jfree.data.Range;
import org.opensha.commons.util.ColorUtils;
import org.opensha.commons.data.CSVFile;
import org.opensha.commons.data.function.ArbDiscrEmpiricalDistFunc;
import org.opensha.commons.data.function.DiscretizedFunc;
import org.opensha.commons.data.function.EvenlyDiscretizedFunc;
import org.opensha.commons.data.function.LightFixedXFunc;
import org.opensha.commons.data.uncertainty.UncertainArbDiscFunc;
import org.opensha.commons.data.uncertainty.UncertainBoundedIncrMagFreqDist;
import org.opensha.commons.data.xyz.GriddedGeoDataSet;
import org.opensha.commons.geo.Region;
import org.opensha.commons.gui.plot.HeadlessGraphPanel;
import org.opensha.commons.gui.plot.PlotCurveCharacterstics;
import org.opensha.commons.gui.plot.PlotLineType;
import org.opensha.commons.gui.plot.PlotSpec;
import org.opensha.commons.gui.plot.PlotSymbol;
import org.opensha.commons.gui.plot.PlotUtils;
import org.opensha.sha.earthquake.faultSysSolution.FaultSystemSolution;
import org.opensha.sha.earthquake.faultSysSolution.modules.BranchRegionalMFDs;
import org.opensha.sha.earthquake.faultSysSolution.modules.BranchRegionalMFDs.MFDType;
import org.opensha.sha.earthquake.faultSysSolution.modules.GridSourceList;
import org.opensha.sha.earthquake.faultSysSolution.modules.RegionsOfInterest;
import org.opensha.sha.earthquake.faultSysSolution.util.FaultSysTools;
import org.opensha.sha.earthquake.nshmp.seismicity.SeismicityRateFileLoader;
import org.opensha.sha.earthquake.nshmp.seismicity.SeismicityRateFileLoader.Direct;
import org.opensha.sha.earthquake.nshmp.seismicity.SeismicityRateFileLoader.PureGR;
import org.opensha.sha.earthquake.param.IncludeBackgroundOption;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_DeclusteringAlgorithms;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_SeisBValueMethod;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_SeisRateModelBranch;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_SeisRateModelEpoch;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_SeisRateModelEpochCatalog;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_SeisRateModelSamples;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_SeisSmoothingAlgorithms;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_VolcanicSeisRateModel;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_RegionLoader;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_SeisPDF_Loader;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_SeismicityDataFiles;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_RegionLoader.NSHM27_MapRegions;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_RegionLoader.NSHM27_SeismicityRegions;
import org.opensha.sha.faultSurface.FaultSection;
import org.opensha.sha.magdist.GutenbergRichterMagFreqDist;
import org.opensha.sha.magdist.IncrementalMagFreqDist;
import org.opensha.sha.magdist.SummedMagFreqDist;
import org.opensha.sha.util.TectonicRegionType;

import com.google.common.base.Preconditions;
import com.google.common.primitives.Doubles;

import net.mahdilamb.colormap.Colors;

public class CombinedMFDsFigure {

	public static void main(String[] args) throws IOException {
		EvenlyDiscretizedFunc refMFD = FaultSysTools.initEmptyMFD(4.99, 11.99);
//		Range xRange = new Range(5d, 9.5d);
//		Range yRange = new Range (1e-6, 3e1);
		Range xRange = new Range(6d, 9.5d);
		Range yRange = new Range (1e-6, 1e1);
		double fullWidth = PlotUtils.DEFAULT_USABLE_PAGE_WIDTH;
		double fullHeight = fullWidth*0.75;
		double halfWidth = PlotUtils.DEFAULT_USABLE_PAGE_WIDTH/2d;
		double halfHeight = halfWidth*0.75;
		
		boolean includeGR_b1 = false;
		
		File outputDir = new File(FIGURES_DIR, "combined_mfds");
		Preconditions.checkState(outputDir.exists() || outputDir.mkdir());
		
		Color fractileBase = Color.DARK_GRAY;
		PlotCurveCharacterstics extremaChar = new PlotCurveCharacterstics(PlotLineType.SHADED_UNCERTAIN, 1f,
				ColorUtils.transparent(fractileBase, 50));
		PlotCurveCharacterstics bounds95Char = new PlotCurveCharacterstics(PlotLineType.SHADED_UNCERTAIN, 1f,
				ColorUtils.transparent(fractileBase, 70));
		PlotCurveCharacterstics bounds68Char = new PlotCurveCharacterstics(PlotLineType.SHADED_UNCERTAIN, 1f,
				ColorUtils.transparent(fractileBase, 100));
		double[] fractiles = {0d, 0.025, 0.16, 0.5, 0.84, 0.975, 1d};
		String fractileLabel = "p[0, 2.5, 16, 84, 97.5, 100]";
		
//		double[] csvMags = { 6d, 7d, 7.5d, 8d, 8.5d, 9d };
		double[] csvMags = { 6d, 7d, 8d, 9d };
		List<String> csvRateHeader = new ArrayList<>();
		List<String> csvRIHeader = new ArrayList<>();
		csvRateHeader.add("Model Component");
		csvRIHeader.add("Model Component");
		for (double mag : csvMags) {
			csvRateHeader.add("M>"+oDF.format(mag)+" rate");
			csvRIHeader.add("M>"+oDF.format(mag)+" RI");
		}
		
		for (NSHM27_SeismicityRegions seisReg : NSHM27_SeismicityRegions.values()) {
//		for (NSHM27_SeismicityRegions seisReg : new NSHM27_SeismicityRegions[] {NSHM27_SeismicityRegions.AMSAM}) {
			FaultSystemSolution sol = getSolution(seisReg);
			GridSourceList gridList = sol.requireModule(GridSourceList.class);
			TectonicRegionType[] trts = NSHM27_RegionLoader.getTRTs(seisReg);
			
			for (boolean mapRegion : new boolean[] {false,true}) {
				Region reg;
				if (mapRegion)
					reg = NSHM27_MapRegions.valueOf(seisReg.name()).load();
				else
					reg = seisReg.load();
				
				IncrementalMagFreqDist fullObsMean = null;
				EvenlyDiscretizedFunc fullObsMeanCml = null;
				
				for (boolean interfaceOnly : new boolean[] {false, true}) {
					boolean[] includeObsBools = mapRegion ? new boolean[] {true} : new boolean[] {true, false};
					for (boolean includeObs : includeObsBools) {
						CSVFile<String> rateCSV = null;
						CSVFile<String> riCSV = null;
						if (!interfaceOnly) {
							rateCSV = new CSVFile<>(true);
							rateCSV.addLine(csvRateHeader);
							riCSV = new CSVFile<>(true);
							riCSV.addLine(csvRIHeader);
						}
						TectonicRegionType targetTRT = interfaceOnly ? TectonicRegionType.SUBDUCTION_INTERFACE : null;
						List<IncrementalMagFreqDist> indvIncrFuncs = new ArrayList<>();
						List<PlotCurveCharacterstics> indvChars = new ArrayList<>();
						
						SummedMagFreqDist gridSum = new SummedMagFreqDist(refMFD.getMinX(), refMFD.getMaxX(), refMFD.size());
						SummedMagFreqDist faultSum = new SummedMagFreqDist(refMFD.getMinX(), refMFD.getMaxX(), refMFD.size());
						
						for (TectonicRegionType trt : trts) {
							if (interfaceOnly && trt != TectonicRegionType.SUBDUCTION_INTERFACE)
								continue;
							Color gridColor = getColor(trt, IncludeBackgroundOption.ONLY);
							Color faultColor = getColor(trt, IncludeBackgroundOption.EXCLUDE);
							Color sumColor = getColor(trt, IncludeBackgroundOption.INCLUDE);
							String trtName = NSHM27_RegionLoader.getNameForTRT(trt);
							
							IncrementalMagFreqDist gridMFD = loadGridded(gridList, trt, refMFD, reg);
							IncrementalMagFreqDist faultMFD = loadFault(sol, trt, refMFD, reg);
							
							processCSVs(faultMFD, trtName+" (on-fault)", csvMags, rateCSV, riCSV);
							processCSVs(gridMFD, trtName+" (gridded)", csvMags, rateCSV, riCSV);
							
							if (faultMFD != null) {
								if (!interfaceOnly) {
									SummedMagFreqDist sum = new SummedMagFreqDist(refMFD.getMinX(), refMFD.getMaxX(), refMFD.size());
									sum.addIncrementalMagFreqDist(gridMFD);
									sum.addIncrementalMagFreqDist(faultMFD);
									
									sum.setName(trtName+" (combined)");
									indvIncrFuncs.add(sum);
									indvChars.add(new PlotCurveCharacterstics(PlotLineType.SHORT_DASHED, 2f, sumColor));
									
									processCSVs(sum, trtName+" (combined)", csvMags, rateCSV, riCSV);
								}
								
								faultMFD.setName(trtName+" (on-fault)");
								indvIncrFuncs.add(faultMFD);
								indvChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 2f, faultColor));
								faultSum.addIncrementalMagFreqDist(faultMFD);
							}
							
							gridMFD.setName(trtName+" (gridded)");
							indvIncrFuncs.add(gridMFD);
							indvChars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 2f, gridColor));
							gridSum.addIncrementalMagFreqDist(gridMFD);
						}
						
						List<IncrementalMagFreqDist> incrFuncs = new ArrayList<>();
						List<DiscretizedFunc> cmlFuncs = new ArrayList<>();
						List<PlotCurveCharacterstics> chars = new ArrayList<>();
						
						SummedMagFreqDist mfdSum = new SummedMagFreqDist(refMFD.getMinX(), refMFD.getMaxX(), refMFD.size());
						mfdSum.addIncrementalMagFreqDist(gridSum);
						mfdSum.addIncrementalMagFreqDist(faultSum);
						if (interfaceOnly)
							mfdSum.setName("Total interface");
						else
							mfdSum.setName("Total");
						incrFuncs.add(mfdSum);
						cmlFuncs.add(mfdSum.getCumRateDistWithOffset());
						chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 3f, Color.BLACK));
						
						processCSVs(mfdSum, "Total", csvMags, rateCSV, riCSV);
						
						// uncertainty for legend
						IncrementalMagFreqDist emptyFunc = new IncrementalMagFreqDist(refMFD.getMinX(), refMFD.size(), refMFD.getDelta());
						UncertainBoundedIncrMagFreqDist emptyUnceratain = new UncertainBoundedIncrMagFreqDist(emptyFunc, emptyFunc, emptyFunc, null);
						emptyUnceratain.setName(fractileLabel);
						incrFuncs.add(emptyUnceratain);
						cmlFuncs.add(emptyUnceratain);
						chars.add(bounds68Char);
						
						// individual components
						for (int i=0; i<indvIncrFuncs.size(); i++) {
							IncrementalMagFreqDist mfd = indvIncrFuncs.get(i);
							incrFuncs.add(mfd);
							cmlFuncs.add(mfd.getCumRateDistWithOffset());
							chars.add(indvChars.get(i));
						}
						
						double pdfInRegion = 1;
						if (mapRegion) {
							double totRate = 0d;
							double totRateInRegion = 0d;
							
							double m1 = -1;
							
							for (TectonicRegionType trt : trts) {
								if (interfaceOnly && trt != TectonicRegionType.SUBDUCTION_INTERFACE)
									continue;
								
								double rate;
								if (trt == TectonicRegionType.VOLCANIC) {
									rate = NSHM27_VolcanicSeisRateModel.Branches.PREFFERRED.getRate(seisReg);
								} else {
									rate = 0d;
									double weightSum = 0d;
									for (NSHM27_SeisBValueMethod bMethod : NSHM27_SeisBValueMethod.values()) {
										double weight = bMethod.getNodeWeight();
										if (weight == 0d)
											continue;
										PureGR rateModel = (PureGR)NSHM27_SeisRateModelBranch.loadMixtureRateModel(seisReg, trt, bMethod).getMeanRecord();
										if (m1 < 0)
											m1 = rateModel.M1;
										else
											Preconditions.checkState(m1 == rateModel.M1);
										rate += rateModel.rateAboveM1*weight;
										weightSum += weight;
									}
									rate /= weightSum;
								}
								
								GriddedGeoDataSet pdf;
								if (trt == TectonicRegionType.SUBDUCTION_SLAB)
									pdf = NSHM27_SeisPDF_Loader.load3D(seisReg,
											trt, NSHM27_DeclusteringAlgorithms.AVERAGE, NSHM27_SeisSmoothingAlgorithms.AVERAGE).sum2D();
								else if (trt == TectonicRegionType.VOLCANIC)
									pdf = NSHM27_SeisPDF_Loader.loadVolcanic(seisReg);
								else
									pdf = NSHM27_SeisPDF_Loader.load2D(seisReg,
											trt, NSHM27_DeclusteringAlgorithms.AVERAGE, NSHM27_SeisSmoothingAlgorithms.AVERAGE);
								
								double fractInRegion = 0d;
								for (int i=0; i<pdf.size(); i++)
									if (reg.contains(pdf.getLocation(i)))
										fractInRegion += pdf.get(i);
								
								totRate += rate;
								totRateInRegion += rate * fractInRegion; 
							}
							
							pdfInRegion = totRateInRegion / totRate;
							System.out.println("PDF fract in region: "+(float)totRateInRegion+" / "+(float)totRate+" = "+(float)pdfInRegion);
						}
						
						if (includeObs) {
							List<PureGR> samples = new ArrayList<>();
							List<Double> weights = new ArrayList<>();
							NSHM27_SeisRateModelEpochCatalog epochCatalog;
							
							if (targetTRT == null)
								// union
								epochCatalog = NSHM27_SeisRateModelEpochCatalog.loadUnion(seisReg);
							else
								epochCatalog = NSHM27_SeisRateModelEpochCatalog.load(seisReg, targetTRT);
							double epochWeightSum = 0d;
							for (NSHM27_SeisRateModelEpoch epoch : epochCatalog.getEpochs()) {
								for (NSHM27_SeisBValueMethod bMethod : NSHM27_SeisBValueMethod.values()) {
									double weight = epoch.getNodeWeight() * bMethod.getNodeWeight();
									if (weight == 0d)
										continue;
									List<PureGR> mySamples;
									if (targetTRT == null)
										// union
										mySamples = NSHM27_SeisRateModelSamples.loadUnionSamples(seisReg, epoch, bMethod);
									else
										mySamples = NSHM27_SeisRateModelSamples.loadOrigSamples(seisReg, epoch, targetTRT, bMethod);
									epochWeightSum += weight;
									double weightEach = weight/mySamples.size();
									samples.addAll(mySamples);
									weights.addAll(Collections.nCopies(mySamples.size(), weightEach));
								}
							}
							if ((float)epochWeightSum != 1f) {
								double scalar = 1d/epochWeightSum;
								for (int i=0; i<weights.size(); i++)
									weights.set(i, weights.get(i)*scalar);
							}
							double[] weightsArray = Doubles.toArray(weights);
							double[][] incrVals = new double[refMFD.size()][samples.size()];
							double[][] cmlVals = new double[refMFD.size()][samples.size()];
							double obsB = 0d;
							IncrementalMagFreqDist obsIncrMean = new IncrementalMagFreqDist(refMFD.getMinX(), refMFD.getMaxX(), refMFD.size());
							EvenlyDiscretizedFunc obsCmlMean = obsIncrMean.getCumRateDistWithOffset();
							for (int s=0; s<samples.size(); s++) {
								PureGR sample = samples.get(s);
								GutenbergRichterMagFreqDist gr = new GutenbergRichterMagFreqDist(refMFD.getMinX(), refMFD.size(), refMFD.getDelta());
								// this sets shape, min/max
								// subtract a tiny amount from mMax so that if it's exactly at a bin edge, e.g. 7.9, it rounds down, e.g. to 7.85
								gr.setAllButTotCumRate(refMFD.getMinX(), refMFD.getMaxX(), 1e16, sample.b);
								// this scales it to match
								// similarly, add a tiny amount to M1 so that if it's exactly at a bin edge (which it should be as it's determined
								// using cumulative binning), it rounds up to the incremental bin for that cumulative edge
								gr.scaleToCumRate(refMFD.getClosestXIndex(sample.M1+0.001), sample.rateAboveM1*pdfInRegion);
								
								EvenlyDiscretizedFunc cml = gr.getCumRateDistWithOffset();
								
								obsB += sample.b * weightsArray[s];
								
								for (int m=0; m<refMFD.size(); m++) {
									double incrRate = gr.getY(m);
									double cmlRate = cml.getY(m);
									obsIncrMean.set(m, Math.fma(weightsArray[s], incrRate, obsIncrMean.getY(m)));
									obsCmlMean.set(m, Math.fma(weightsArray[s], cmlRate, obsCmlMean.getY(m)));
									incrVals[m][s] = incrRate;
									cmlVals[m][s] = cmlRate;
								}
							}
							
							
							if (!interfaceOnly) {
								fullObsMean = obsIncrMean;
								fullObsMeanCml = obsCmlMean;
							}
							
							IncrementalMagFreqDist obsIncrLow = new IncrementalMagFreqDist(refMFD.getMinX(), refMFD.size(), refMFD.getDelta());
							IncrementalMagFreqDist obsIncrHigh = new IncrementalMagFreqDist(refMFD.getMinX(), refMFD.size(), refMFD.getDelta());
							EvenlyDiscretizedFunc obsCmlLow = obsIncrLow.getCumRateDistWithOffset();
							EvenlyDiscretizedFunc obsCmlHigh = obsIncrHigh.getCumRateDistWithOffset();
							for (int m=0; m<refMFD.size(); m++) {
								LightFixedXFunc incrPDF = ArbDiscrEmpiricalDistFunc.calcQuickNormCDF(incrVals[m], weightsArray);
								LightFixedXFunc cmlPDF = ArbDiscrEmpiricalDistFunc.calcQuickNormCDF(cmlVals[m], weightsArray);
								obsIncrLow.set(m, ArbDiscrEmpiricalDistFunc.calcFractileFromNormCDF(incrPDF, 0.025));
								obsIncrHigh.set(m, ArbDiscrEmpiricalDistFunc.calcFractileFromNormCDF(incrPDF, 0.975));
								obsCmlLow.set(m, ArbDiscrEmpiricalDistFunc.calcFractileFromNormCDF(cmlPDF, 0.025));
								obsCmlHigh.set(m, ArbDiscrEmpiricalDistFunc.calcFractileFromNormCDF(cmlPDF, 0.975));
							}
							
							// observed seismicity
							
							if (includeGR_b1) {
								// add a b=1 line
								GutenbergRichterMagFreqDist gr1incr = new GutenbergRichterMagFreqDist(refMFD.getMinX(), refMFD.size(), refMFD.getDelta());
								GutenbergRichterMagFreqDist gr1cml = new GutenbergRichterMagFreqDist(refMFD.getMinX()-0.5*refMFD.getDelta(), refMFD.size(), refMFD.getDelta());
								gr1incr.setAllButTotCumRate(gr1incr.getMinX(), gr1incr.getMaxX(), 1e16, 1d);
								gr1cml.setAllButTotCumRate(gr1cml.getMinX(), gr1cml.getMaxX(), 1e16, 1d);
								int scaleIndex = refMFD.getClosestXIndex(xRange.getLowerBound()+0.01);
								gr1incr.scaleToIncrRate(scaleIndex, mfdSum.getY(scaleIndex));
								gr1cml.scaleToIncrRate(scaleIndex, mfdSum.getCumRate(scaleIndex));
								gr1incr.setName("GR b=1");
								gr1cml.setName(gr1incr.getName());
//								IncrementalMagFreqDist grClone = gr1incr.deepClone();
//								grClone.setName(null);
//								incrFuncs.add(grClone);
//								grClone = gr1cml.deepClone();
//								grClone.setName(null);
//								cmlFuncs.add(grClone);
//								chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 1f, Color.WHITE));
//								incrFuncs.add(gr1incr);
//								cmlFuncs.add(gr1cml);
//								chars.add(new PlotCurveCharacterstics(PlotLineType.SHORT_DASHED, 1f, Color.DARK_GRAY));
								incrFuncs.add(gr1incr);
								cmlFuncs.add(gr1cml);
								chars.add(new PlotCurveCharacterstics(PlotLineType.DOTTED, 1f, Color.DARK_GRAY));
							}
							
//							double obsB = ((PureGR)NSHM27_SeisRateModelBranch.PREFFERRED.getRateRecord(seisReg, NSHM27_SeisClassificationMethod.PROFACE, null)).b;
//							IncrementalMagFreqDist obsIncrMean = NSHM27_SeisRateModelBranch.PREFFERRED.build(
//									seisReg, NSHM27_SeisClassificationMethod.PROFACE, null, refMFD, refMFD.getMaxX());
//							EvenlyDiscretizedFunc obsCmlMean = obsIncrMean.getCumRateDistWithOffset();
							
							if (mapRegion) {
								obsIncrMean.setName("Observed mean (scaled to region) (b="+twoDF.format(obsB)+")");
							} else {
								obsIncrLow.setName(null);
								incrFuncs.add(obsIncrLow);
								obsCmlLow.setName(null);
								cmlFuncs.add(obsCmlLow);
								chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 1f, OBS_RATE_COLOR));
								
								obsIncrHigh.setName(null);
								incrFuncs.add(obsIncrHigh);
								obsCmlHigh.setName(null);
								cmlFuncs.add(obsCmlHigh);
								chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 1f, OBS_RATE_COLOR));
								
								obsIncrMean.setName("Observed mean & 95% (b="+twoDF.format(obsB)+")");
							}
							
//							obsIncrMean.setName(obsIncrMean.getName()+", b="+(float)obsB);
							
							incrFuncs.add(obsIncrMean);
							obsCmlMean.setName(obsIncrMean.getName());
							cmlFuncs.add(obsCmlMean);
							chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 2f, OBS_RATE_COLOR));
							
							if (interfaceOnly) {
								fullObsMean.setName("Observed total mean");
								incrFuncs.add(fullObsMean);
								fullObsMeanCml.setName(fullObsMean.getName());
								cmlFuncs.add(fullObsMeanCml);
								chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 1.5f, Colors.tab_lightbrown));
							}
							
							processCSVsWithCml(obsCmlMean, "Observed", csvMags, rateCSV, riCSV);
							processCSVsWithCml(obsCmlLow, "Observed (2.5 %-ile)", csvMags, rateCSV, riCSV);
							processCSVsWithCml(obsCmlHigh, "Observed (97.5 %-ile)", csvMags, rateCSV, riCSV);
							
							if (!mapRegion) {
								// add direct rate to the cumulative plots
								
								List<Direct> directs;
								if (targetTRT == null)
									directs = NSHM27_SeismicityDataFiles.loadUnionDirectRates(seisReg);
								else
									directs = NSHM27_SeismicityDataFiles.loadDirectRates(seisReg, targetTRT);
								Direct direct = SeismicityRateFileLoader.locateMean(directs);
								EvenlyDiscretizedFunc directFunc = direct.cumulativeDist.deepClone();
								// clear the extrapolation above the last observation
								for (int i=directFunc.getClosestXIndex(direct.maxObsCmlMag)+1; i<directFunc.size(); i++)
									directFunc.set(i, 0d);
								directFunc.setName("Direct observed");
								
								IncrementalMagFreqDist empty = new IncrementalMagFreqDist(0d, 0d, 1);
								empty.setName(null);
								incrFuncs.add(empty);
								cmlFuncs.add(directFunc);
								chars.add(new PlotCurveCharacterstics(PlotSymbol.FILLED_CIRCLE, 5f, Colors.tab_red.darker()));
								
//								// and again on top (which is on bottom)
//								directFunc = directFunc.deepClone();
//								directFunc.setName(null);
//								incrFuncs.add(0, empty);
//								cmlFuncs.add(0, directFunc);
//								chars.add(0, new PlotCurveCharacterstics(PlotSymbol.CIRCLE, 5f, Colors.tab_red.darker()));
							}
						}
						
						if (interfaceOnly && !mapRegion) {
							// add 2012
							IncrementalMagFreqDist incr2012 = PriorModelMFDLoader2012.getInterfaceIncremental(seisReg, refMFD);
							EvenlyDiscretizedFunc cml2012 = incr2012.getCumRateDistWithOffset();
							
							incrFuncs.add(incr2012);
							cmlFuncs.add(cml2012);
							chars.add(new PlotCurveCharacterstics(PlotLineType.DASHED, 3f, PRIOR_2012_COLOR));
						}
						
						// locate uncertainties
						BranchRegionalMFDs regMFDs = sol.requireModule(BranchRegionalMFDs.class);
						RegionsOfInterest roi = sol.getRupSet().requireModule(RegionsOfInterest.class);
						Preconditions.checkArgument(roi.getRegions().size() == regMFDs.getNumRegions());
						int regionIndex = -1;
						for (int r=0; r<regMFDs.getNumRegions(); r++) {
							Region tmpReg = roi.getRegions().get(r);
							if (roi.getTRTs().get(r) == targetTRT && tmpReg.equalsRegion(reg)) {
								regionIndex = r;
								break;
							}
						}
						Preconditions.checkState(regionIndex >= 0);
						IncrementalMagFreqDist[] incrFractiles = regMFDs.calcRegionalIncrementalFractiles(MFDType.SUM, regionIndex, fractiles);
						UncertainBoundedIncrMagFreqDist incrExtrema = new UncertainBoundedIncrMagFreqDist(incrFractiles[3], incrFractiles[0], incrFractiles[6], null);
						UncertainBoundedIncrMagFreqDist incr95 = new UncertainBoundedIncrMagFreqDist(incrFractiles[3], incrFractiles[1], incrFractiles[5], null);
						UncertainBoundedIncrMagFreqDist incr68 = new UncertainBoundedIncrMagFreqDist(incrFractiles[3], incrFractiles[2], incrFractiles[4], null);
						EvenlyDiscretizedFunc[] cmlFractiles = regMFDs.calcRegionalCumulativeFractiles(MFDType.SUM, regionIndex, fractiles);
						UncertainArbDiscFunc cmlExtrema = new UncertainArbDiscFunc(cmlFractiles[3], cmlFractiles[0], cmlFractiles[6]);
						UncertainArbDiscFunc cml95 = new UncertainArbDiscFunc(cmlFractiles[3], cmlFractiles[1], cmlFractiles[5]);
						UncertainArbDiscFunc cml68 = new UncertainArbDiscFunc(cmlFractiles[3], cmlFractiles[2], cmlFractiles[4]);
						
						processCSVsWithCml(cmlFractiles[0], "Total (minimum)", csvMags, rateCSV, riCSV);
						processCSVsWithCml(cmlFractiles[1], "Total (2.5 %-ile)", csvMags, rateCSV, riCSV);
						processCSVsWithCml(cmlFractiles[2], "Total (16 %-ile)", csvMags, rateCSV, riCSV);
						processCSVsWithCml(cmlFractiles[3], "Total (50 %-ile)", csvMags, rateCSV, riCSV);
						processCSVsWithCml(cmlFractiles[4], "Total (84 %-ile)", csvMags, rateCSV, riCSV);
						processCSVsWithCml(cmlFractiles[5], "Total (97.5 %-ile)", csvMags, rateCSV, riCSV);
						processCSVsWithCml(cmlFractiles[6], "Total (maximum)", csvMags, rateCSV, riCSV);

						incrExtrema.setName(null);
						incrFuncs.add(incrExtrema);
						cmlExtrema.setName(null);
						cmlFuncs.add(cmlExtrema);
						chars.add(extremaChar);

						incr95.setName(null);
						incrFuncs.add(incr95);
						cml95.setName(null);
						cmlFuncs.add(cml95);
						chars.add(bounds95Char);

						incr68.setName(null);
						incrFuncs.add(incr68);
						cml68.setName(null);
						cmlFuncs.add(cml68);
						chars.add(bounds68Char);
						
						RectangleAnchor anchor = RectangleAnchor.TOP_RIGHT;
//						RectangleAnchor anchor = RectangleAnchor.BOTTOM_LEFT;
						
						String title = seisReg.getTitleCaseAcronym();
						if (mapRegion)
							title += " Map Region";
						if (interfaceOnly)
							title += " (interface)";
//						else
//							title += " overall";
						
						PlotSpec incrPlot = new PlotSpec(incrFuncs, chars, title, "Magnitude", "Incremental rate (1/yr)");
						incrPlot.setLegendInset(anchor);
						
						PlotSpec cmlPlot = new PlotSpec(cmlFuncs, chars, title, "Magnitude", "Cumulative rate (1/yr)");
						cmlPlot.setLegendInset(anchor);
						
						HeadlessGraphPanel gp = PlotUtils.initPrintHeadless();
						
						gp.setRenderingOrder(DatasetRenderingOrder.REVERSE);
						
						String prefix = seisReg.name();
						if (mapRegion)
							prefix += "_map_region";
						if (interfaceOnly)
							prefix += "_interface";
						if (!includeObs) {
							prefix += "_no_obs";
						} else {
							gp.drawGraphPanel(incrPlot, false, true, xRange, yRange);
							
//							PlotUtils.writePrintPlots(outputDir, prefix+"_incr_half", gp, halfWidth, halfHeight, 150, true, true, false);
							PlotUtils.writePrintPlots(outputDir, prefix+"_incr", gp, fullWidth, fullHeight, 150, true, true, false);
						}
						
						gp.drawGraphPanel(cmlPlot, false, true, xRange, yRange);
						
//						PlotUtils.writePrintPlots(outputDir, prefix+"_cml_half", gp, halfWidth, halfHeight, 150, true, true, false);
						PlotUtils.writePrintPlots(outputDir, prefix+"_cml", gp, fullWidth, fullHeight, 150, true, true, false);
						
						if (rateCSV != null) {
							rateCSV.writeToFile(new File(outputDir, prefix+"_cml_rates.csv"));
							riCSV.writeToFile(new File(outputDir, prefix+"_cml_ris.csv"));
						}
					}
				}
			}
		}
	}
	
	private static IncrementalMagFreqDist loadGridded(GridSourceList gridList,
			TectonicRegionType trt, EvenlyDiscretizedFunc refMFD, Region reg) {
		SummedMagFreqDist mfdSum = new SummedMagFreqDist(refMFD.getMinX(), refMFD.getMaxX(), refMFD.size());
		boolean regCheck = reg != null && !gridList.getGriddedRegion().equalsRegion(reg);
		for (int l=0; l<gridList.getNumLocations(); l++) {
			if (regCheck && !reg.contains(gridList.getLocation(l)))
				continue;
			IncrementalMagFreqDist mfd = gridList.getMFD(trt, l);
			if (mfd != null)
				mfdSum.addIncrementalMagFreqDist(mfd);
		}
		return mfdSum;
	}
	
	private static IncrementalMagFreqDist loadFault(FaultSystemSolution sol,
			TectonicRegionType trt, EvenlyDiscretizedFunc refMFD, Region reg) {
		SummedMagFreqDist mfdSum = new SummedMagFreqDist(refMFD.getMinX(), refMFD.getMaxX(), refMFD.size());
		double[] fractsInReg = sol.getRupSet().getFractSectsInsideRegion(reg, false);
		
		for (int s=0; s<sol.getRupSet().getNumSections(); s++) {
			FaultSection sect = sol.getRupSet().getFaultSectionData(s);
			if (sect.getTectonicRegionType() == trt) {
				IncrementalMagFreqDist mfd = sol.calcNucleationMFD_forSect(
						s, refMFD.getMinX(), refMFD.getMaxX(), refMFD.size());
				mfdSum.addIncrementalMagFreqDist(mfd, fractsInReg[s]);
			}
		}
		if (mfdSum.calcSumOfY_Vals() > 0d)
			return mfdSum;
		return null;
	}
	
	private static void processCSVs(IncrementalMagFreqDist mfd, String name, double[] mags,
			CSVFile<String> rateCSV, CSVFile<String> riCSV) {
		if (mfd == null || rateCSV == null)
			return;
		EvenlyDiscretizedFunc cml = mfd.getCumRateDistWithOffset();
		processCSVsWithCml(cml, name, mags, rateCSV, riCSV);
	}
	
	private static void processCSVsWithCml(EvenlyDiscretizedFunc cmlMFD, String name, double[] mags,
			CSVFile<String> rateCSV, CSVFile<String> riCSV) {
		if (cmlMFD == null || rateCSV == null)
			return;
		List<String> rateLine = new ArrayList<>();
		List<String> riLine = new ArrayList<>();
		rateLine.add(name);
		riLine.add(name);
		for (double mag : mags) {
			int index = cmlMFD.getClosestXIndex(mag);
			double rate = cmlMFD.getY(index);
			rateLine.add((float)rate+"");
			double ri = 1d/rate;
			if (ri > 10d)
				riLine.add((int)Math.round(ri)+"");
			else if (ri > 1d)
				riLine.add(oDF.format(ri));
			else if (ri > 0.1)
				riLine.add(twoDF.format(ri));
			else
				riLine.add((float)ri+"");
		}
		rateCSV.addLine(rateLine);
		riCSV.addLine(riLine);
	}
}
