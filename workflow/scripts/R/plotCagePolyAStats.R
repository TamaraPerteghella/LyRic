# Number of TMs by 5' (CAGE) and 3' (polyA) end support, one facet per sample.
# Usage: Rscript plotCagePolyAStats.R <input.tsv> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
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

dat$category<-factor(dat$category, ordered=TRUE, levels=rev(c('cageOnly', 'cageAndPolyA', 'polyAOnly', 'noCageNoPolyA')))
plotBase <- ggplot(dat[order(dat$category), ], aes(x=1, y=count, fill=category)) +
geom_bar(stat='identity') +
ylab('# TMs') +
scale_y_continuous(labels=comma)+
scale_fill_manual (values=c(cageOnly='#e5b3e5', cageAndPolyA='#C453C4', polyAOnly = '#b3e0ff', noCageNoPolyA='#a6a6a6'), labels = c(cageOnly = '5´-complete only', cageAndPolyA = '5´+3´-complete', polyAOnly = '3´-complete only', noCageNoPolyA = '5´+3´-incomplete'))+
xlab('') +
guides(fill = guide_legend(title='Category'))+
pubQualityTheme(themeSize, lineSize, minorLineSize) +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot)
