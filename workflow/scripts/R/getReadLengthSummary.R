# Number of reads and median, mean and max read length per sample.
# Usage: Rscript getReadLengthSummary.R <readlength.tsv.gz> <output.tsv>
library(data.table)
library(tidyverse)

args <- commandArgs(trailingOnly=TRUE)
inputFile <- args[1]
outputFile <- args[2]

dat<-fread(inputFile, header=T, sep='\t')
dat %>%
 group_by(sample_name) %>%
 summarise(n=n(), median=median(length), mean=mean(length), max=max(length)) -> datSumm

write_tsv(datSumm, outputFile)
