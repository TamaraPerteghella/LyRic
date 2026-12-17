# Median and max mature RNA length per sample and category.
# Usage: Rscript aggHistTmLengthSummaryStats.R <matureRNALength.stats.tsv.gz> <output.tsv>
library(tidyverse)
library(data.table)

args <- commandArgs(trailingOnly=TRUE)
inputFile <- args[1]
outputFile <- args[2]

dat<-fread(inputFile, header=T, sep='\t')
dat %>%
  group_by(sample_name, category) %>%
  summarise(med=median(mature_RNA_length), max=max(mature_RNA_length)) -> datSumm
write_tsv(datSumm, outputFile)
