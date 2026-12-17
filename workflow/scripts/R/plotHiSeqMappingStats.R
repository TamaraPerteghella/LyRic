# Percentage of mapped short (HiSeq) reads per sample.
# Usage: Rscript plotHiSeqMappingStats.R <all.hiSeq.mapping.stats.tsv> <output plot>
library(ggplot2)
library(plyr)
library(scales)

args <- commandArgs(trailingOnly=TRUE)
inputFile <- args[1]
outputFile <- args[2]

scriptDir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)))
source(file.path(scriptDir, 'plotUtils.R'))

themeSize = 9
lineSize=0.175
minorLineSize=lineSize/2

dat <- read.table(inputFile, header=F, as.is=T, sep='\t')
colnames(dat)<-c('sample_name', 'totalReads', 'mappedReads', 'percentMappedReads')
ggplot(dat, aes(x=sample_name, y=percentMappedReads), fill='#b0a19d') +
geom_bar(width=0.75,stat='identity', position=position_dodge(width=0.9)) +
geom_hline(aes(yintercept=1), linetype='dashed', alpha=0.7)+
geom_text(aes(group=sample_name, y=0.01, label = paste(sep='',percent(percentMappedReads),' / ','(',comma(mappedReads),')')), angle=90, size=5, hjust=0, vjust=0.5, position = position_dodge(width=0.9)) +
scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
xlab ('sample') +
theme_bw(base_size=17) +
pubQualityTheme(themeSize, lineSize, minorLineSize) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(outputFile, width=7, height=9)
