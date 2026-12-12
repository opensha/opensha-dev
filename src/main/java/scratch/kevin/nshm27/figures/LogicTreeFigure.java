package scratch.kevin.nshm27.figures;

import static scratch.kevin.nshm27.figures.NSHM27_PaperPaths.*;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.opensha.commons.data.sampling.CategoricalSamplingDimension;
import org.opensha.commons.data.sampling.ContinuousSamplingDimension;
import org.opensha.commons.data.sampling.InactiveSamplingDimension;
import org.opensha.commons.data.sampling.SamplingDimension;
import org.opensha.commons.logicTree.LogicTree;
import org.opensha.commons.logicTree.LogicTreeBranch;
import org.opensha.commons.logicTree.LogicTreeFigureWriter;
import org.opensha.commons.logicTree.LogicTreeLevel;
import org.opensha.commons.logicTree.LogicTreeNode;
import org.opensha.commons.logicTree.sampling.LogicTreePointSetMapper;
import org.opensha.commons.logicTree.sampling.SamplingMethod;
import org.opensha.sha.earthquake.faultSysSolution.RupSetFaultModel;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_InterfaceFaultModels;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_LogicTree;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.logicTree.NSHM27_ModelRegimeNode;
import org.opensha.sha.earthquake.rupForecastImpl.nshm27.util.NSHM27_RegionLoader.NSHM27_SeismicityRegions;
import org.opensha.sha.util.TectonicRegionType;

import com.google.common.base.Preconditions;

import scratch.kevin.latex.LaTeXUtils;
import scratch.kevin.latex.LaTeXUtils.UniqueDynvalTable;

public class LogicTreeFigure {
	
	public static void main(String[] args) throws IOException {
		File outputDir = new File(FIGURES_DIR, "logic_trees");
		Preconditions.checkState(outputDir.exists() || outputDir.mkdir());
		
//		int samples = 10000;
		int samples = 8192;
		boolean useLevelWeights = true;
		
		TectonicRegionType[] trts = {TectonicRegionType.SUBDUCTION_INTERFACE, TectonicRegionType.SUBDUCTION_SLAB,
				TectonicRegionType.ACTIVE_SHALLOW};
		
		SamplingMethod samplingMethod = SamplingMethod.MONTE_CARLO;
		
		UniqueDynvalTable dynvals = LaTeXUtils.initDynvalTable();
		
		dynvals.put("logic.tree.samples", LaTeXUtils.groupedIntNumber(samples));
		if (isPowerOfTwo(samples))
			dynvals.put("logic.tree.pow2.exponent", getPow2Exponent(samples));
		
		for (NSHM27_SeismicityRegions seisReg : NSHM27_SeismicityRegions.values()) {
			for (TectonicRegionType trt : trts) {
				LogicTree<LogicTreeNode> tree = NSHM27_LogicTree.buildLogicTree(seisReg, trt, samples, true, samplingMethod);
				tree = stripInactive(tree);
				
				String dynvalPrefix = "logic.tree."+seisReg.name().toLowerCase()+"."+trtKey(trt);
				writeLevelStats(dynvals, dynvalPrefix, tree);
				
				LogicTreeFigureWriter ltFig = new LogicTreeFigureWriter(tree, false, useLevelWeights);
				ltFig.write(outputDir, seisReg.name()+"_"+trt.name(), true, true);
				
				boolean doSeparate = trt == TectonicRegionType.SUBDUCTION_INTERFACE
						|| (trt == TectonicRegionType.ACTIVE_SHALLOW && seisReg == NSHM27_SeismicityRegions.GNMI);
				if (doSeparate) {
					List<LogicTreeLevel<? extends LogicTreeNode>> levels = NSHM27_LogicTree.buildLevels(seisReg, trt, useLevelWeights, true, false, false);
					levels = stripInactiveLevels(levels);
					tree = LogicTree.buildSampled(levels, samples, 123456l, NSHM27_InterfaceFaultModels.regionDefault(seisReg));
					writeLevelStats(dynvals, dynvalPrefix+".inversion", tree);
					
					ltFig = new LogicTreeFigureWriter(tree, false, useLevelWeights);
					ltFig.write(outputDir, seisReg.name()+"_"+trt.name()+"_inversion", true, true);
					
					// include common with gridded
					levels = NSHM27_LogicTree.buildLevels(seisReg, trt, useLevelWeights, false, true, true);
					levels = stripInactiveLevels(levels);
					tree = LogicTree.buildSampled(levels, samples, 123456l);
					writeLevelStats(dynvals, dynvalPrefix+".gridded", tree);
					
					ltFig = new LogicTreeFigureWriter(tree, false, useLevelWeights);
					ltFig.write(outputDir, seisReg.name()+"_"+trt.name()+"_gridded", true, true);
				}
			}
			
			LogicTree<LogicTreeNode> multiTree = NSHM27_LogicTree.buildMultiRegimeTree(seisReg, samples, true, samplingMethod);
			LogicTree<LogicTreeNode> unrolled = stripInactive(LogicTree.unrollTRTs(multiTree));
			
			writeLevelStats(dynvals, "logic.tree."+seisReg.name().toLowerCase()+".combined", unrolled);
			
			LogicTreeFigureWriter ltFig = new LogicTreeFigureWriter(unrolled, false, useLevelWeights);
			ltFig.write(outputDir, seisReg.name()+"_combined", true, true);
		}
		
		LaTeXUtils.writeDynvalTable(dynvals, new File(outputDir, "dynvals.csv"));
	}
	
	private static void writeLevelStats(UniqueDynvalTable dynvals, String prefix, LogicTree<LogicTreeNode> tree) {
		dynvals.put(prefix+".levels", tree.getLevels().size());
		List<SamplingDimension> dims = new LogicTreePointSetMapper<>(tree.getLevels()).getSamplingDimensions();
		assertNoInactive(tree.getLevels(), dims);
		dynvals.put(prefix+".categorical", numCategorical(dims));
		dynvals.put(prefix+".continuous", numContinuous(dims));
	}
	
	private static int numCategorical(List<SamplingDimension> dimensions) {
		return countDimensionType(dimensions, CategoricalSamplingDimension.class);
	}
	
	private static int numInactive(List<SamplingDimension> dimensions) {
		return countDimensionType(dimensions, InactiveSamplingDimension.class);
	}
	
	private static int numContinuous(List<SamplingDimension> dimensions) {
		return countDimensionType(dimensions, ContinuousSamplingDimension.class);
	}
	
	private static void assertNoInactive(List<? extends LogicTreeLevel<?>> levels, List<SamplingDimension> dimensions) {
		Preconditions.checkState(levels.size() == dimensions.size());
		for (int l=0; l<levels.size(); l++) {
			LogicTreeLevel<?> level = levels.get(l);
			SamplingDimension dim = dimensions.get(l);
			Preconditions.checkState(!(dim instanceof InactiveSamplingDimension), "Level %s is inactive: ", l, level.getName());
		}
	}
	
	private static int countDimensionType(List<SamplingDimension> dimensions, Class<? extends SamplingDimension> clazz) {
		int count = 0;
		for (SamplingDimension dimension : dimensions) {
			if (clazz.isAssignableFrom(dimension.getClass()))
				count++;
		}
		return count;
	}
	
	public static boolean isPowerOfTwo(int n) {
		return n > 0 && (n & (n - 1)) == 0;
	}
	
	public static int getPow2Exponent(int n) {
		Preconditions.checkState(isPowerOfTwo(n));
		return Integer.numberOfTrailingZeros(n); // e.g., 16 -> 4
	}
	
	private static List<LogicTreeLevel<? extends LogicTreeNode>> stripFaultModels(List<LogicTreeLevel<? extends LogicTreeNode>> levels) {
		List<LogicTreeLevel<? extends LogicTreeNode>> ret = new ArrayList<>();
		
		for (LogicTreeLevel<? extends LogicTreeNode> level : levels) {
			if (RupSetFaultModel.class.isAssignableFrom(level.getType()))
				continue;
			ret.add(level);
		}
		
		return ret;
	}
	
	public static LogicTree<LogicTreeNode> stripInactive(LogicTree<LogicTreeNode> tree) {
		List<LogicTreeLevel<? extends LogicTreeNode>> modLevels = stripInactiveLevels(tree.getLevels());
		if (modLevels.size() < tree.getLevels().size())
			return buildStrippedTree(tree, modLevels);
		return tree;
	}
	
	public static List<LogicTreeLevel<? extends LogicTreeNode>> stripInactiveLevels(
			List<? extends LogicTreeLevel<? extends LogicTreeNode>> origLevels) {
		List<SamplingDimension> dimensions = new LogicTreePointSetMapper<>(origLevels).getSamplingDimensions();
		List<LogicTreeLevel<? extends LogicTreeNode>> levels = new ArrayList<>();
		for (int l=0; l<dimensions.size(); l++)
			if (!(dimensions.get(l) instanceof InactiveSamplingDimension))
				levels.add(origLevels.get(l));
		return levels;
	}
	
	public static LogicTree<LogicTreeNode> stripFaultModels(LogicTree<LogicTreeNode> tree) {
		List<LogicTreeLevel<? extends LogicTreeNode>> levels = stripFaultModels(tree.getLevels());
		return buildStrippedTree(tree, levels);
	}
	
	private static List<LogicTreeLevel<? extends LogicTreeNode>> stripModelLevel(List<LogicTreeLevel<? extends LogicTreeNode>> levels) {
		List<LogicTreeLevel<? extends LogicTreeNode>> ret = new ArrayList<>();
		
		for (LogicTreeLevel<? extends LogicTreeNode> level : levels) {
			if (NSHM27_ModelRegimeNode.class.isAssignableFrom(level.getType()))
				continue;
			ret.add(level);
		}
		
		return ret;
	}
	
	public static LogicTree<LogicTreeNode> stripModelLevel(LogicTree<LogicTreeNode> tree) {
		List<LogicTreeLevel<? extends LogicTreeNode>> levels = stripModelLevel(tree.getLevels());
		return buildStrippedTree(tree, levels);
	}
	
	private static LogicTree<LogicTreeNode> buildStrippedTree(LogicTree<LogicTreeNode> tree,
			List<LogicTreeLevel<? extends LogicTreeNode>> levels) {
		List<LogicTreeBranch<LogicTreeNode>> branches = new ArrayList<>(tree.size());
		int[] levelIndexes = new int[levels.size()];
		Arrays.fill(levelIndexes, -1);
		List<LogicTreeLevel<? extends LogicTreeNode>> origLevels = tree.getLevels();
		for (int i=0; i<levelIndexes.length; i++) {
			LogicTreeLevel<? extends LogicTreeNode> level = levels.get(i);
			for (int l=0; l<origLevels.size(); l++) {
				LogicTreeLevel<? extends LogicTreeNode> origLevel = origLevels.get(l);
				if (level == origLevel) {
					Preconditions.checkState(levelIndexes[i] == -1);
					levelIndexes[i] = l;
				}
			}
			Preconditions.checkState(levelIndexes[i] >= 0);
		}
		for (LogicTreeBranch<LogicTreeNode> branch : tree) {
			List<LogicTreeNode> values = new ArrayList<>(levels.size());
			for (int i=0; i<levels.size(); i++)
				values.add(branch.getValue(levelIndexes[i]));
			Preconditions.checkState(values.size() == levels.size());
			LogicTreeBranch<LogicTreeNode> modBranch = new LogicTreeBranch<>(levels, values);
			modBranch.setOrigBranchWeight(branch.getOrigBranchWeight());
			branches.add(modBranch);
		}
		return LogicTree.fromExisting(levels, branches);
	}

}
