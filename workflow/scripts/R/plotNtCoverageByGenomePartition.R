# Number of genomic nucleotides covered by TMs, by GENCODE genome partition, one facet per sample.
# Usage: Rscript plotNtCoverageByGenomePartition.R <input.tsv> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
library(ggplot2)

library(cowplot)
library(dplyr)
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

dat <- filter(dat, splicingStatus=='all')
dat <- select(dat, -splicingStatus)


dat$partition<-factor(dat$partition, ordered=TRUE)
plotBase <- ggplot(dat[order(dat$partition), ], aes(x=1, y=nt_coverage_count, fill=partition)) +
geom_bar(stat='identity') +
ylab('# genomic nts covered') +
xlab('') +
scale_fill_manual (values=c(intron='#d98c8c', intergenic='#33ccff', CDS='#00e64d', exonOfNCT='#6666ff', exonOfPseudo='#e066ff', UTR='#999966'))+
guides(fill = guide_legend(title='Category\n(w.r.t. GENCODE)'))+
pubQualityTheme(themeSize, lineSize, minorLineSize)  +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot)
