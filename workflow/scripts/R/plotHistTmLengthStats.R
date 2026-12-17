# Mature RNA length histogram of TMs, FL TMs and GENCODE protein-coding transcripts, one facet per sample.
# Usage: Rscript plotHistTmLengthStats.R <input.tsv.gz> <splicingStatus: all|spliced|unspliced> <singleSample: TRUE|FALSE> <5 output plots> <sample_name>...
library(ggplot2)
library(cowplot)
library(dplyr)
library(scales)
library(gridExtra)
library(grid)
library(ggplotify)
library(data.table)

args <- commandArgs(trailingOnly=TRUE)
inputFile <- args[1]
splicingStatus <- args[2]
singleSample <- as.logical(args[3])
outputs <- args[4:8]
samples <- args[-(1:8)]

scriptDir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)))
source(file.path(scriptDir, 'plotUtils.R'))

palette <- c('GENCODE_protein_coding' = '#009900', 'CLS_TMs' = '#cc9966', 'CLS_FL_TMs' = '#cc00cc')
dat<-fread(inputFile, header=T, sep='\t')
dat <- subset(dat, sample_name %in% samples)

wXyPlot = xyPlotWidth(dat) * 1.2
hXyPlot = xyPlotHeight()

if (splicingStatus == 'spliced') {
  dat <- subset(dat, spliced==1)
} else if (splicingStatus == 'unspliced') {
  dat <- subset(dat, spliced==0)
} else if (splicingStatus != 'all') {
  stop('Invalid splicing status: ', splicingStatus)
}

dat %>%
  group_by(sample_name, category) %>%
  summarise(med=median(mature_RNA_length)) -> datSumm

summaryStats = transform(datSumm, LabelM = comma(round(med, digits = 0)))

geom_textSize = geom_textSize + 1


plotBase <- ggplot(dat, aes(x=mature_RNA_length, fill=category)) +
geom_histogram(binwidth=100, alpha=0.35, position='identity') +
geom_vline(data=summaryStats, aes(xintercept=med, color=category), size=lineSize, show.legend=FALSE) +
geom_text(data = summaryStats[summaryStats$category=='CLS_TMs',], aes(label = LabelM, x = Inf, y = Inf, color=category), hjust=1.2, vjust=1,  size=geom_textSize, show.legend=FALSE) +
geom_text(data = summaryStats[summaryStats$category=='CLS_FL_TMs',], aes(label = LabelM, x = Inf, y = Inf, color=category), hjust=1.2, vjust=2.1,  size=geom_textSize, show.legend=FALSE) +

coord_cartesian(xlim=c(0, 3000)) +
scale_x_continuous(labels=comma)+
scale_color_manual(values=palette, name='Category', labels = c('GENCODE_protein_coding' = 'GENCODE\nprotein-coding', 'CLS_TMs'='TMs', 'CLS_FL_TMs'='FL TMs')) +
scale_fill_manual(values=palette, name='Category', labels = c('GENCODE_protein_coding' = 'GENCODE\nprotein-coding', 'CLS_TMs'='TMs', 'CLS_FL_TMs'='FL TMs')) +

xlab('Mature RNA length') +
pubQualityTheme(themeSize, lineSize, minorLineSize) +
theme(axis.text.x = element_text(angle = 45, hjust = 1))

saveFacetedPlots(plotBase, outputs, singleSample, wXyPlot, hXyPlot, yxWidthFactor=1.2)
