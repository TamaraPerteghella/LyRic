# TM length vs. length of the matching GENCODE transcript, with marginal densities:
# by TM splicing status, and for all TMs.
# Usage: Rscript plotTmVsGencodeLengthStats.R <input.tsv> <5 bySplicingStatus output plots> <5 all output plots> <sample_name>...
library(ggplot2)

library(cowplot)
library(dplyr)
library(scales)
library(gridExtra)
library(grid)
library(ggplotify)
library(ggExtra)

args <- commandArgs(trailingOnly=TRUE)
inputFile <- args[1]
outputsBySS <- args[2:6]
outputsAll <- args[7:11]
samples <- args[-(1:11)]

scriptDir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)))
source(file.path(scriptDir, 'plotUtils.R'))

# Save the five plot files of returnPlotFilenames() (commons.smk), in this order:
# legend only, plot without marginal densities, plot with marginal densities (twice), and the latter without legend.
saveMarginalPlots <- function(pXy, outputs, wXyPlot, hXyPlot) {
  legend <- get_legend(pXy)
  pXyNoLegend <- pXy + theme(legend.position='none')
  pXyMar <- ggMarginal(pXy, groupColour = TRUE, groupFill = TRUE, xparams = list(size=0.1), yparams = list(size=0.1))
  pXyMarNoLegend <- ggMarginal(pXyNoLegend, groupColour = TRUE, groupFill = TRUE, xparams = list(size=0.1), yparams = list(size=0.1))

  legendOnly <- grid.arrange(legend)

  hLegendOnly <- convertUnit(sum(legend$heights), 'in', valueOnly=TRUE)
  wLegendOnly <- convertUnit(sum(legend$widths), 'in', valueOnly=TRUE)

  hXyNoLegendPlot<- hXyPlot
  wXyNoLegendPlot<- wXyPlot - wLegendOnly

  save_plot(outputs[1], legendOnly, base_width=wLegendOnly, base_height=hLegendOnly)
  save_plot(outputs[2], pXy, base_width=wXyPlot, base_height=hXyPlot)

  save_plot(outputs[3], pXyMar, base_width=wXyPlot, base_height=hXyPlot)
  save_plot(outputs[4], pXyMar, base_width=wXyPlot, base_height=hXyPlot)

  save_plot(outputs[5], pXyMarNoLegend, base_width=wXyNoLegendPlot, base_height=hXyNoLegendPlot)
}

dat <- read.table(inputFile, header=T, as.is=T, sep='\t')
palette <- c('unspliced' = '#cc3300', 'spliced' = '#0099cc', 'all' = '#666666')
dat$len <- as.numeric(dat$len)
dat$ref_match_len <- as.numeric(dat$ref_match_len)

dat <- subset(dat, sample_name %in% samples)

datAll <- subset(dat, splicingStatus=='all')

wXyPlot = horizontalFacets(dat) * 2.5 + 2
hXyPlot = 1 * 2.5

dat %>%
  group_by(splicingStatus) %>%
  summarise(n=n()) -> datSumm

summaryStats = transform(datSumm, Label = paste0('N= ', comma(n)) )

pXy <- ggplot(dat, aes(x=ref_match_len, y=len, color=splicingStatus)) +
geom_abline(intercept=0, alpha=0.09, size=lineSize) +
geom_point(alpha=0.1,size=0.5, stroke = 0) +
scale_y_log10(limits=c(100,10000)) +
scale_x_log10(limits=c(100, 20000)) +
geom_smooth() +
annotate(x=100, y=10000,  label=paste('Pearson: ', round(cor(datAll$len, datAll$ref_match_len, method='pearson'),2)), geom='text', size=geom_textSize, color='#666666', hjust=0, vjust=1) +
annotate(x=100, y=7000,     label=paste('Spearman: ', round(cor(datAll$len, datAll$ref_match_len, method='spearman'),2)), geom='text', size=geom_textSize, color='#666666', hjust=0, vjust=1) +

geom_text(data = summaryStats[summaryStats$splicingStatus=='all',], aes(label = Label, x = 100, y = 2000), hjust=0, vjust=-1,    size=geom_textSize, show.legend=FALSE) +
geom_text(data = summaryStats[summaryStats$splicingStatus=='unspliced',], aes(label = Label, x = 100, y = 2000), hjust=0, vjust=0,  size=geom_textSize, show.legend=FALSE) +
geom_text(data = summaryStats[summaryStats$splicingStatus=='spliced',], aes(label = Label, x = 100, y = 2000), hjust=0, vjust=1,  size=geom_textSize, show.legend=FALSE) +

guides(color = guide_legend(title='TM splicing\nstatus'))+
xlab('Annotated length\n(mature RNA, nts)') +
ylab('TM length\n(mature RNA, nts)') +
scale_color_manual(values=palette) +
pubQualityTheme(themeSize, lineSize, minorLineSize) + theme(legend.position='left')

saveMarginalPlots(pXy, outputsBySS, wXyPlot, hXyPlot)

pXy <- ggplot(datAll, aes(x=ref_match_len, y=len, color=splicingStatus)) +
geom_abline(intercept=0, alpha=0.09, size=lineSize) +
geom_point(alpha=0.1,size=0.5, stroke = 0) +
scale_y_log10(limits=c(100,10000)) +
scale_x_log10(limits=c(100, 20000)) +
geom_smooth() +
annotate(x=100, y=10000,  label=paste('Pearson: ', round(cor(datAll$len, datAll$ref_match_len, method='pearson'),2)), geom='text', size=geom_textSize, color='#666666', hjust=0, vjust=1) +
annotate(x=100, y=7000,     label=paste('Spearman: ', round(cor(datAll$len, datAll$ref_match_len, method='spearman'),2)), geom='text', size=geom_textSize, color='#666666', hjust=0, vjust=1) +
geom_text(data = summaryStats[summaryStats$splicingStatus=='all',], aes(label = Label, x = 100, y = 2000), hjust=0, vjust=-1,    size=geom_textSize, show.legend=FALSE) +

guides(color = guide_legend(title='TM splicing\nstatus'))+
xlab('Annotated length\n(mature RNA, nts)') +
ylab('TM length\n(mature RNA, nts)') +
scale_color_manual(values=palette) +
pubQualityTheme(themeSize, lineSize, minorLineSize) + theme(legend.position='left')

saveMarginalPlots(pXy, outputsAll, wXyPlot, hXyPlot)
