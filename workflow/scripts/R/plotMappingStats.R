# Percentage of mapped long reads per sample.
# Usage: Rscript plotMappingStats.R <input.tsv> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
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

wXyPlot = xyPlotWidth(dat)
hXyPlot = xyPlotHeight()

plotBase <- ggplot(data=dat, aes(x=1, y=percentMappedReads, fill=sample_name)) +
geom_bar(width=0.75,stat='identity', position=position_dodge(width=0.9)) +
scale_fill_manual(values=rep('#b3b3b3', length(unique(dat$sample_name))), name=NULL, labels=NULL) +
geom_hline(aes(yintercept=1), linetype='dashed', alpha=0.7, size=lineSize)+
geom_text(aes(group=sample_name, y=0.01, label = paste(sep='',percent(percentMappedReads),'\n','(',comma(mappedReads),')')), angle=90, size=geom_textSize, hjust=0, vjust=0.5, position = position_dodge(width=0.9)) +
scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
xlab ('') +
pubQualityTheme(themeSize, lineSize, minorLineSize) + theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot)
