# Number of novel intronic and intergenic loci w.r.t. GENCODE, one facet per sample.
# Usage: Rscript plotNovelIntergenicLociStats.R <input.tsv> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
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

dat$category<-factor(dat$category, ordered=TRUE, levels=rev(c('intronic', 'intergenic')))
plotBase <- ggplot(dat[order(dat$category), ], aes(x=1, y=count, fill=category)) +
geom_bar(stat='identity') +
ylab('# Novel loci') +
scale_y_continuous(labels=comma)+
scale_fill_manual (values=c(intronic='#8cd9b3', intergenic='#00b386'))+
xlab('') +
guides(fill = guide_legend(title='Category\n(w.r.t. GENCODE)'))+
geom_text(position = 'stack', size=geom_textSize, aes( y = count, label = comma(count), hjust = 0.5, vjust = 1))+
pubQualityTheme(themeSize, lineSize, minorLineSize)  +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot)
