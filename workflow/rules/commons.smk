def returnPlotFilenames(basename):
    ###################################
    ### produce sets of plot filenames
    ###################################
    plotsList = []
    for comb in itertools.product(["legendOnly"], plotFormat):
        plotsList.append(basename + "." + comb[0] + "." + comb[1])
    for comb in itertools.product(["xy", "yx"], ["wLegend", "woLegend"], plotFormat):
        plotsList.append(basename + "." + comb[0] + "." + comb[1] + "." + comb[2])
    return plotsList


def multi_figures(plotUnit, splicing_status=None):
    ################################################
    ### return ggplot figure settings as dictionary
    ### plotUnit is a sample (one plot per sample) or a group of samples
    ### (see PLOT_UNITS; one facet per sample): data are filtered on sample_name
    ################################################
    samples = PLOT_UNITS[plotUnit]
    figure_settings = dict()
    figure_settings["hideXaxisLabels"] = (
        "theme(axis.ticks.x = element_blank(), axis.text.x = element_blank()) +"
    )
    figure_settings["splicingStatusFilterString"] = ""
    if splicing_status is not None:
        if splicing_status == "spliced":
            figure_settings["splicingStatusFilterString"] = (
                "dat <- subset(dat, spliced==1)\n"
            )
        elif splicing_status == "unspliced":
            figure_settings["splicingStatusFilterString"] = (
                "dat <- subset(dat, spliced==0)\n"
            )
        elif splicing_status == "all":
            figure_settings["splicingStatusFilterString"] = ""
        else:
            quit("Error. Invalid value for splicing_status in function multi_figures.")
    if plotUnit in samples:
        figure_settings["technameFilterString"] = (
            "dat <- subset(dat, sample_name=='" + plotUnit + "')\n"
        )
        # a single facet needs no sample label
        removeFacetLabels = """
plotFacetXy <- parse(text =paste(plotFacetXy, " + theme(strip.text.x = element_blank(), strip.text.y = element_blank())"))
plotFacetYx <- parse(text=paste(plotFacetYx, " + theme(strip.text.x = element_blank(), strip.text.y = element_blank())"))
"""
    else:
        figure_settings["technameFilterString"] = (
            "dat <- subset(dat, sample_name %in% c("
            + ", ".join("'" + s + "'" for s in samples)
            + "))\n"
        )
        removeFacetLabels = ""
    figure_settings["substSeqTechString"] = ""
    figure_settings["substSampleRepString"] = ""
    figure_settings["capDesignFilterString"] = ""
    figure_settings["sizeFracFilterString"] = ""
    figure_settings["sampleRepFilterString"] = ""
    figure_settings["graphDimensions"] = """

horizCats <- length(unique(dat$sample_name))
vertCats <- 1

wXyPlot = (horizCats * 0.9) +1.7
hXyPlot = (vertCats * 0.6) + 1.7

geom_textSize=1.4
themeSize = (14/5) * geom_textSize
# https://stackoverflow.com/questions/25061822/ggplot-geom-text-font-size-control/25062509
lineSize=geom_textSize/8
minorLineSize=lineSize/2

"""

    figure_settings["facetPlotSetup"] = """
plotFacetXy <- parse(text =paste(plotBase, "facet_grid( . ~ sample_name, scales='free_y')"))
plotFacetYx <- parse(text=paste(plotBase, "facet_grid( sample_name ~ ., scales='free_y')"))

{}

pXy <- eval(plotFacetXy)
pYx <- eval(plotFacetYx)

legend <- get_legend(pXy)

pXyNoLegend <- pXy + theme(legend.position='none')
pYxNoLegend <- pYx + theme(legend.position='none')

pdf(NULL)

legendOnly <- grid.arrange(legend)
pXyGrob <- as.grob(pXy)
pYxGrob <- as.grob(pYx)
pXyNoLegendGrob <- as.grob(pXyNoLegend)
pYxNoLegendGrob <- as.grob(pYxNoLegend)


hLegendOnly <- convertUnit(sum(legend$heights), 'in', valueOnly=TRUE)
wLegendOnly <- convertUnit(sum(legend$widths), 'in', valueOnly=TRUE)


hYxPlot <- wXyPlot
wYxPlot <- hXyPlot

hXyNoLegendPlot<- hXyPlot
wXyNoLegendPlot<- wXyPlot - wLegendOnly

hYxNoLegendPlot<- hYxPlot
wYxNoLegendPlot<- wYxPlot - wLegendOnly
""".format(removeFacetLabels)
    return figure_settings


def isBamInput(sample):
    return sampleAnnotDict[sample]["absolute_path"].endswith(".bam")


def getReadsFastq(wildcards):
    ################################################
    ### FASTQ of a sample: the input file itself, or
    ### the reads extracted from it if it is a BAM
    ################################################
    if isBamInput(wildcards.sample):
        return "output/fastqs/fromBam/" + wildcards.sample + ".fastq.gz"
    return sampleAnnotDict[wildcards.sample]["absolute_path"]


def getUnfilteredBam(wildcards):
    ################################################
    ### read alignments of a sample: the input file
    ### itself if it is a BAM, or minimap2's output
    ################################################
    if isBamInput(wildcards.sample):
        return sampleAnnotDict[wildcards.sample]["absolute_path"]
    return "output/mappings/longReadMapping/unfiltered/" + wildcards.sample + ".bam"


def getMergedSampleReps(wildcards):
    #######################################################################
    ### return list of input files to merge into grouped samples
    #######################################################################
    inputFiles = []
    for comb in itertools.product(
        sampleRepGroupIdToSampleReps[wildcards.groupedSampleRepBasename],
        wildcards.minReadSupport,
    ):
        inputFiles.append(
            "output/mappings/mergedReads/"
            + comb[0]
            + ".HiSS.tmerge.min"
            + comb[1]
            + "reads.splicing_status-all.endSupport-all.gff.gz"
        )
    return inputFiles
