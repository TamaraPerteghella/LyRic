# Percentage of capture targeted regions detected, one facet per sample.
# Usage: Rscript plotTargetCoverageStats.R <input.tsv> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
library(ggplot2)
library(cowplot)
library(plyr)
library(scales)
library(gridExtra)
library(grid)
library(ggplotify)

args <- commandArgs(trailingOnly=TRUE)
inputFile <- args[1]
singleSample <- as.logical(args[2])
outputs <- args[3:7]
samples <- args[-(1:7)]

scriptDir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)))
source(file.path(scriptDir, 'plotUtils.R'))

dat <- read.table(inputFile, header=T, as.is=T, sep='\t')
dat <- subset(dat, sample_name %in% samples)

wXyPlot = xyPlotWidth(dat) * 1.2
hXyPlot = xyPlotHeight() * 1.2

plotBase <- ggplot(dat, aes(x=1, y=percentDetectedTargets, fill=targetType)) +
geom_bar(width=0.75,stat='identity', position=position_dodge(width=0.9)) +
scale_fill_manual(values=longPalette) +
geom_hline(aes(yintercept=1), linetype='dashed', alpha=0.7, size=lineSize) +
geom_text(size=geom_textSize, aes(group=targetType, y=0.01, label = paste(sep='',percent(percentDetectedTargets),' / ','(',comma(detectedTargets),')')), angle=90, size=2.5, hjust=0, vjust=0.5, position = position_dodge(width=0.9)) +
ylab('% targeted regions detected') +
xlab('') +
scale_y_continuous(limits = c(0, 1), labels = scales::percent)+
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank()) +
pubQualityTheme(themeSize, lineSize, minorLineSize)

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot)
