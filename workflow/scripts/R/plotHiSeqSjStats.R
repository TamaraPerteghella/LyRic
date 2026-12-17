# Number of splice junctions detected in short (HiSeq) reads per sample.
# Usage: Rscript plotHiSeqSjStats.R <all.hiSeq.SJs.stats.tsv> <output plot>
library(ggplot2)
library(plyr)
library(scales)

args <- commandArgs(trailingOnly=TRUE)
inputFile <- args[1]
outputFile <- args[2]

scriptDir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)))
source(file.path(scriptDir, 'plotUtils.R'))

themeSize=9
lineSize=0.175
minorLineSize=lineSize/2

dat <- read.table(inputFile, header=F, as.is=T, sep='\t')
colnames(dat)<-c('sample_name', 'totalSJs')
ggplot(dat, aes(x=sample_name, y=totalSJs), fill='#BCB5B5') +
geom_bar(width=0.75,stat='identity', position=position_dodge(width=0.9)) +
xlab ('sample') +
pubQualityTheme(themeSize, lineSize, minorLineSize) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(outputFile, width=7, height=9)
