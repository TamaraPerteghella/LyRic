# Number of mapped reads by HCGM and splicing status, one facet per sample.
# Usage: Rscript plotAllHiSSStats.R <input.tsv> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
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
dat$category<-factor(dat$category, ordered=TRUE, levels=rev(c('HCGM-mono', 'HCGM-spliced', 'nonHCGM-mono', 'nonHCGM-spliced')))
dat <- subset(dat, sample_name %in% samples)

wXyPlot = xyPlotWidth(dat)
hXyPlot = xyPlotHeight()

plotBase <- ggplot(dat[order(dat$category), ], aes(x=1, y=count, fill=category)) +
geom_bar(stat='identity') +
scale_fill_manual(values=c('HCGM-mono' = '#9ce2bb', 'HCGM-spliced' = '#39c678', 'nonHCGM-mono' = '#fda59b', 'nonHCGM-spliced' = '#fa341e')) +
ylab('# mapped reads') +
xlab('') +
guides(fill = guide_legend(title='Category'))+
scale_y_continuous(labels=scientific)+
pubQualityTheme(themeSize, lineSize, minorLineSize) +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot)
