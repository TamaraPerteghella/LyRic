# Settings and helpers shared by LyRic's statistics plot scripts.
# Source it after loading ggplot2:
#   scriptDir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)))
#   source(file.path(scriptDir, 'plotUtils.R'))

# text and line sizes:
geom_textSize <- 1.4
themeSize <- (14/5) * geom_textSize
# https://stackoverflow.com/questions/25061822/ggplot-geom-text-font-size-control/25062509
lineSize <- geom_textSize/8
minorLineSize <- lineSize/2

# consistent ggplot2 theme across plots:
pubQualityTheme <- function(themeSize, lineSize, minorLineSize) {
  theme(axis.text= element_text(size=themeSize*1.8), axis.ticks = element_line(size=lineSize), axis.line = element_line(colour = '#595959', size=lineSize), axis.title=element_text(size = themeSize*2), panel.grid.major = element_line(colour='#d9d9d9', size=lineSize),panel.grid.minor = element_line(colour='#e6e6e6', size=minorLineSize),panel.border = element_blank(),panel.background = element_blank(), strip.background = element_rect(colour='#737373',fill='white'), legend.key.size=unit(0.5,'line'), legend.title=element_text(size=themeSize*1.2), legend.text=element_text(size=themeSize), strip.text = element_text(size = themeSize))
}

# generic long color palette:
longPalette <- c('#8dd3c7','#ffffb3','#80ff80','#ff4dff','#bebada','#fb8072','#80b1d3','#fdb462','#b3de69','#fccde5','#d9d9d9','#bc80bd','#ccebc5','#ffed6f','#c4ff4d','#ff66a3')

# color palettes for GENCODE simplified biotypes:
simpleBiotypesPalette <- c('lncRNA' = '#66ccff',  'nonExonic' = '#6666ff',  'protein_coding' = '#ff8c66', miRNA = '#808000', 'misc_RNA' = '#99ff99','pseudogene' = '#d98cb3', 'rRNA' = '#d9d9d9', 'ERCC' = '#8dd3c7', 'SIRV' = '#399384')
simpleBiotypesPaletteWoSpikeIns <- c('lncRNA' = '#66ccff',  'nonExonic' = '#6666ff',  'protein_coding' = '#ff8c66', miRNA = '#808000', 'misc_RNA' = '#99ff99','pseudogene' = '#d98cb3', 'rRNA' = '#d9d9d9')

# number of samples, i.e. of facets side by side in the "xy" plots:
horizontalFacets <- function(dat) length(unique(dat$sample_name))

# default size (inches) of the "xy" plots:
xyPlotWidth <- function(dat) (horizontalFacets(dat) * 0.9) + 1.7
xyPlotHeight <- function() (1 * 0.6) + 1.7

# Facet plotBase by sample, side by side ("xy") and stacked ("yx"), and save the
# five files listed by returnPlotFilenames() (commons.smk), in this order:
# legend only, xy with legend, xy without legend, yx with legend, yx without legend.
# singleSample: TRUE when the plot shows one sample, whose facet label is then hidden.
# The yx plot is hXyPlot * yxWidthFactor wide and wXyPlot high.
saveFacetedPlots <- function(plotBase, outputs, singleSample, wXyPlot, hXyPlot, yxWidthFactor = 1) {
  pXy <- plotBase + facet_grid( . ~ sample_name, scales='free_y')
  pYx <- plotBase + facet_grid( sample_name ~ ., scales='free_y')
  if (singleSample) {
    pXy <- pXy + theme(strip.text.x = element_blank(), strip.text.y = element_blank())
    pYx <- pYx + theme(strip.text.x = element_blank(), strip.text.y = element_blank())
  }

  legend <- cowplot::get_legend(pXy)

  pXyNoLegend <- pXy + theme(legend.position='none')
  pYxNoLegend <- pYx + theme(legend.position='none')

  pdf(NULL)

  legendOnly <- gridExtra::grid.arrange(legend)

  hLegendOnly <- grid::convertUnit(sum(legend$heights), 'in', valueOnly=TRUE)
  wLegendOnly <- grid::convertUnit(sum(legend$widths), 'in', valueOnly=TRUE)

  hYxPlot <- wXyPlot
  wYxPlot <- hXyPlot * yxWidthFactor

  hXyNoLegendPlot <- hXyPlot
  wXyNoLegendPlot <- wXyPlot - wLegendOnly

  hYxNoLegendPlot <- hYxPlot
  wYxNoLegendPlot <- wYxPlot - wLegendOnly

  cowplot::save_plot(outputs[1], legendOnly, base_width=wLegendOnly, base_height=hLegendOnly)
  cowplot::save_plot(outputs[2], pXy, base_width=wXyPlot, base_height=hXyPlot)
  cowplot::save_plot(outputs[3], pXyNoLegend, base_width=wXyNoLegendPlot, base_height=hXyNoLegendPlot)
  cowplot::save_plot(outputs[4], pYx, base_width=wYxPlot, base_height=hYxPlot)
  cowplot::save_plot(outputs[5], pYxNoLegend, base_width=wYxNoLegendPlot, base_height=hYxNoLegendPlot)
}
