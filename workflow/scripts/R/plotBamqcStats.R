# Sequencing error rates per mapped base (all error classes, and deletions only), one facet per sample.
# Usage: Rscript plotBamqcStats.R <input.tsv> <singleSample: TRUE|FALSE> <5 allErrors output plots> <5 deletionsOnly output plots> <sample_name>...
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
singleSample <- as.logical(args[2])
outputsAllErrors <- args[3:7]
outputsDeletionsOnly <- args[8:12]
samples <- args[-(1:12)]

scriptDir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)))
source(file.path(scriptDir, 'plotUtils.R'))

dat <- read.table(inputFile, header=T, as.is=T, sep='\t')
dat <- subset(dat, sample_name %in% samples)

wXyPlot = xyPlotWidth(dat)
hXyPlot = xyPlotHeight()

plotBase <- ggplot(data=dat, aes(x=1, y=errorRate, fill=errorCategory)) +
geom_bar(stat='identity') + scale_fill_manual(values=c(deletions = '#bfbfbf', insertions = '#ffa64d', mismatches = '#1a1aff')) + ylab('# Errors per mapped base') + xlab('') + guides(fill = guide_legend(title='Error class')) +
scale_y_continuous(labels = label_scientific(digits = 1)) +
pubQualityTheme(themeSize, lineSize, minorLineSize) +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())

saveFacetedPlots(plotBase, outputsAllErrors, singleSample, wXyPlot, hXyPlot)


datDeletionsOnly <- subset(dat, errorCategory=='deletions')

plotBase <- ggplot(data=datDeletionsOnly, aes(x=1, y=errorRate, fill=errorCategory)) +
geom_bar(stat='identity') + scale_fill_manual(values=c(deletions = '#bfbfbf')) + ylab('# Errors per mapped base') + xlab('') + guides(fill = guide_legend(title='Error class')) +
scale_y_continuous(labels = label_scientific(digits = 1)) +
pubQualityTheme(themeSize, lineSize, minorLineSize) +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())

saveFacetedPlots(plotBase, outputsDeletionsOnly, singleSample, wXyPlot, hXyPlot)
