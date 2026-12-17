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


def plotUnitSamples(plotUnit):
    ################################################
    ### samples shown in the plots of plotUnit, a sample (one plot
    ### per sample) or a group of samples (see PLOT_UNITS; one facet per sample)
    ################################################
    return PLOT_UNITS[plotUnit]


def isSingleSamplePlot(plotUnit):
    ################################################
    ### "TRUE" if plotUnit is a sample (its facet label is then hidden), else "FALSE";
    ### passed to the R plot scripts
    ################################################
    return "TRUE" if plotUnit in PLOT_UNITS[plotUnit] else "FALSE"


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
