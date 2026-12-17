# Breakdown of read overlaps by region/biotype, one facet per sample.
# Usage: Rscript plotReadToBiotypeBreakdownStats.R <input.tsv> <spikeInCategory: wSpikeIns|woSpikeIns> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
library(ggplot2)
library(cowplot)
library(plyr)
library(scales)
library(gridExtra)
library(grid)
library(ggplotify)
library(data.table)

args <- commandArgs(trailingOnly=TRUE)
inputFile <- args[1]
spikeInCategory <- args[2]
singleSample <- as.logical(args[3])
outputs <- args[4:8]
samples <- args[-(1:8)]

scriptDir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)))
source(file.path(scriptDir, 'plotUtils.R'))

btPalette <- if (spikeInCategory == 'woSpikeIns') simpleBiotypesPaletteWoSpikeIns else simpleBiotypesPalette

dat <- read.table(inputFile, header=T, as.is=T, sep='\t')
dat <- subset(dat, sample_name %in% samples)

wXyPlot = xyPlotWidth(dat)
hXyPlot = xyPlotHeight()

dat$biotype=factor(dat$biotype, levels=names(btPalette), ordered=TRUE)  #otherwise the manual scale is not ordered correctly and "drop=FALSE" (include categories in scale that are absent from data frame) is ignored

plotBase <- ggplot(data=dat, aes(x=1, y=readOverlapsPercent, fill=biotype)) +
geom_bar(stat='identity') + scale_fill_manual(values=btPalette, drop = FALSE) + ylab('% read overlaps') + xlab('') + guides(fill = guide_legend(title='Region/biotype')) +
scale_y_continuous(labels = scales::percent) + coord_cartesian(ylim=c(0,1)) +
pubQualityTheme(themeSize, lineSize, minorLineSize) +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot)
