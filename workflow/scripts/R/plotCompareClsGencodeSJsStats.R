# Splice junctions of the TMs common with / novel w.r.t. GENCODE, one facet per sample.
# Usage: Rscript plotCompareClsGencodeSJsStats.R <input.tsv> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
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
outputs <- args[3:7]
samples <- args[-(1:7)]

scriptDir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)))
source(file.path(scriptDir, 'plotUtils.R'))

dat <- read.table(inputFile, header=T, as.is=T, sep='\t')
dat <- subset(dat, sample_name %in% samples)

wXyPlot = xyPlotWidth(dat)
hXyPlot = xyPlotHeight()

dat$category<-factor(dat$category, ordered=TRUE, levels=rev(c('common', 'novel')))

plotBase <- ggplot(dat[order(dat$category), ], aes(x=1, y=count, fill=category)) +
geom_bar(stat='identity') +
scale_fill_manual (values=c(annOnly='#7D96A2',common='#83A458', novel='#B8CF7E'), labels=c(annOnly='Only in GENCODE', common='In sample+GENCODE', novel='Only in sample')) +
ylab('# Splice Junctions')+
geom_text(position = 'stack', size=geom_textSize, aes(y = count, label = paste(sep='',percent(round(percent, digits=2)),' / ','(',comma(count),')'), hjust = 0.5, vjust = 1))+
pubQualityTheme(themeSize, lineSize, minorLineSize) +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot)
