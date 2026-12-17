# Detection status of each SIRV by molarity and length.
# Usage: Rscript plotSirvDetectionStats.R <input.tsv> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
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

palette <- c('end-to-end' = '#00e600', 'absent' = '#666666', 'partial' = '#ff0066')
dat <- read.table(inputFile, header=T, as.is=T, sep='\t')
dat <- subset(dat, sample_name %in% samples)

wXyPlot = xyPlotWidth(dat)
hXyPlot = xyPlotHeight()

plotBase <- ggplot(dat, aes(x=concentration, y=length, color=detectionStatus)) + geom_point(alpha=0.8, shape=18) +
coord_trans(x='log2') +
scale_color_manual(values=palette) +
xlab('SIRV molarity (fmol/uL)') +
ylab('SIRV length (nt)') +
pubQualityTheme(themeSize, lineSize, minorLineSize)

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot)
