# Venn diagram of CAGE- vs DHS-supported TM 5' ends.
# Usage: Rscript plotDhsVsCage5primeComparisonStats.R <output.pdf> <# CAGE-supported> <# DHS-supported> <# both>
args <- commandArgs(trailingOnly=TRUE)
outputFile <- args[1]
area1 <- as.numeric(args[2])
area2 <- as.numeric(args[3])
crossArea <- as.numeric(args[4])

pdf(file=outputFile, bg = 'white')
  library(VennDiagram)
  venn.plot <- draw.pairwise.venn(
  area1=area1,
  area2=area2,
  cross.area=crossArea,
  fill = c('#ff8000', '#0086b3'),
  cat.pos=c(-20,20),
  col='black',
  alpha=0.6,
  fontfamily = rep('Helvetica', 3),
  cat.fontfamily = rep('Helvetica', 2),
  cat.fontface = rep('bold.italic', 2),
  euler.d=TRUE,
  scaled=TRUE,
  cex=3,
  cat.cex=2,
  cat.dist = c(0.05, 0.05),
  cat.col= c('#ff8000', '#0086b3'),
  lty = rep('blank', 2),
  category=c('CAGE-supported', 'DHS-supported')
)
dev.off()
