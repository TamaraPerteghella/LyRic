# mapping of long reads:
rule longReadMapping:
    input:
        reads=lambda wildcards: sampleAnnotDict[wildcards.sample]["absolute_path"],
        genome=lambda wildcards: config["GENOMESDIR"]
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".sorted.fa",
        qc="output/fastqs/"
        + "qc/{sample}.dupl.txt",
    threads: 12
    params:
        minimap_preset=lambda wildcards: MINIMAP_PRESETS[
            sampleAnnotDict[wildcards.sample]["tech"].lower()
        ],
    output:
        temp("output/mappings/longReadMapping/unfiltered/{sample}.bam"),
    conda:
        "../envs/minimap2_env.yml"
    shell:
        """
uuidTmpOut=$(uuidgen)

echoerr "Mapping"

minimap2 --MD -x {params.minimap_preset} -t {threads} -L -a {input.genome} {input.reads} | samtools view -b - > {TMPDIR}/$uuidTmpOut
echoerr "Mapping done"
mv {TMPDIR}/$uuidTmpOut {output}
        """


# entry point of samples given as BAM, and next step after longReadMapping for the others
rule filterBam:
    input:
        bam=getUnfilteredBam,
        genome=lambda wildcards: config["GENOMESDIR"]
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".sorted.genome",
        qc="output/fastqs/"
        + "qc/{sample}.dupl.txt",
    threads: 2
    output:
        bam="output/mappings/longReadMapping/{sample}.bam",
        bai="output/mappings/longReadMapping/{sample}.bam.bai",
        # secondary and supplementary alignments: stored, not used downstream
        secondaryBam="output/mappings/longReadMapping/secondary/{sample}.bam",
        secondaryBai="output/mappings/longReadMapping/secondary/{sample}.bam.bai",
    conda:
        "../envs/minimap2_env.yml"
    shell:
        r"""
uuid=$(uuidgen)
uuidTmpOut=$(uuidgen)

# put sequences in the same order as in the genome file (required by bedtools -sorted),
# and check that reads were mapped to that genome
samtools view -H {input.bam} > {TMPDIR}/$uuid.header
awk 'BEGIN{{FS="\t"}}
NR==FNR{{name[++n]=$1; size[$1]=$2; next}}
$1=="@HD"{{print; next}}
$1=="@SQ"{{
    sn=""; ln=""
    for(i=2; i<=NF; i++){{if($i ~ /^SN:/) sn=substr($i,4); if($i ~ /^LN:/) ln=substr($i,4)}}
    if(!(sn in size) || size[sn]!=ln){{print "ERROR: sequence "sn" (length "ln") of the BAM header is not in {input.genome}" > "/dev/stderr"; bad=1}}
    sq[sn]=$0; next
}}
{{other[++m]=$0}}
END{{
    if(bad) exit 1
    for(i=1; i<=n; i++) if(name[i] in sq) print sq[name[i]]
    for(i=1; i<=m; i++) print other[i]
}}' {input.genome} {TMPDIR}/$uuid.header > {TMPDIR}/$uuid.sam

cp {TMPDIR}/$uuid.sam {TMPDIR}/$uuid.secondary.sam

echoerr "Creating/sorting BAM"
# keep primary alignments only: remove secondary, unmapped and supplementary alignments
samtools view -F 256 -F4 -F 2048 {input.bam} >> {TMPDIR}/$uuid.sam
# secondary, then supplementary (non-secondary) alignments
samtools view -f 256 {input.bam} >> {TMPDIR}/$uuid.secondary.sam
samtools view -f 2048 -F 256 {input.bam} >> {TMPDIR}/$uuid.secondary.sam

# -m is per thread: share 75% of the job's memory between threads, the rest is for overhead
cat {TMPDIR}/$uuid.sam | samtools sort -T {TMPDIR}  --threads {threads}  -m $(( {resources.mem_mb} * 3 / 4 / {threads} ))M - > {TMPDIR}/$uuidTmpOut
cat {TMPDIR}/$uuid.secondary.sam | samtools sort -T {TMPDIR}  --threads {threads}  -m $(( {resources.mem_mb} * 3 / 4 / {threads} ))M - > {TMPDIR}/$uuidTmpOut.secondary
rm {TMPDIR}/$uuid.sam {TMPDIR}/$uuid.secondary.sam {TMPDIR}/$uuid.header
echoerr "Done creating/sorting BAM"
#sleep 200s
samtools index {TMPDIR}/$uuidTmpOut
samtools index {TMPDIR}/$uuidTmpOut.secondary

mv {TMPDIR}/$uuidTmpOut {output.bam}
mv {TMPDIR}/$uuidTmpOut.bai {output.bai}
mv {TMPDIR}/$uuidTmpOut.secondary {output.secondaryBam}
mv {TMPDIR}/$uuidTmpOut.secondary.bai {output.secondaryBai}
        """


rule makeBigWigs:
    input:
        "output/mappings/longReadMapping/{sample}.bam",
    output:
        "output/mappings/longReadMapping/bigWig/{sample}.bw",
    conda:
        "../envs/xtools_env.yml"
    shell:
        """
uuid=$(uuidgen)
bamCoverage --normalizeUsing CPM  -b {input} -o {TMPDIR}/$uuid.bw
mv {TMPDIR}/$uuid.bw {output}
        """


rule bamqc:
    input:
        "output/mappings/longReadMapping/{sample}.bam",
    output:
        "output/mappings/longReadMapping/bamqc/{sample}/genome_results.txt",
    threads: 2
    conda:
        "../envs/qualimap_env.yml"
    shell:
        """
 unset DISPLAY # for JAVA
 # Java heap: 75% of the job's memory, the rest is for JVM overhead
 qualimap bamqc -bam  {input} -outdir $(dirname {output}) -nt {threads} --java-mem-size=$(( {resources.mem_mb} * 3 / 4 ))M

        """


rule getBamqcStats:
    input:
        "output/mappings/longReadMapping/bamqc/{sample}/genome_results.txt",
    output:
        "output/statsFiles/"
        + "tmp/{sample}.sequencingError.stats.tsv",
    shell:
        """
uuid=$(uuidgen)
qualimapReportToTsv.pl {input}    | cut -f2,3 |grep -v globalErrorRate| sed 's/PerMappedBase//' |awk -v t={wildcards.sample} '{{print t"\t"$1"\t"$2}}' > {TMPDIR}/$uuid

mv {TMPDIR}/$uuid {output}
        """


rule aggBamqcStats:
    input:
        lambda wildcards: expand(
            "output/statsFiles/"
            + "tmp/{sample}.sequencingError.stats.tsv",
            sample=SAMPLES,
        ),
    output:
        "output/statsFiles/" + "all.sequencingError.stats.tsv",
    shell:
        """
uuid=$(uuidgen)
echo -e "sample_name\terrorCategory\terrorRate" > {TMPDIR}/$uuid
cat {input} | sort >> {TMPDIR}/$uuid
mv {TMPDIR}/$uuid {output}

        """


rule plotBamqcStats:
    input:
        "output/statsFiles/" + "all.sequencingError.stats.tsv",
    output:
        allErrors=returnPlotFilenames(
            "output/plots/"
            + "sequencingError.stats/{plotUnit}.sequencingError.allErrors.stats"
        ),
        deletionsOnly=returnPlotFilenames(
            "output/plots/"
            + "sequencingError.stats/{plotUnit}.sequencingError.deletionsOnly.stats"
        ),
    conda:
        "../envs/R_env.yml"
    params:
        filterDat=lambda wildcards: multi_figures(wildcards.plotUnit),
    shell:
        r"""
cat << 'R_SCRIPT' | R --slave
library(ggplot2)
library(cowplot)
library(plyr)
library(scales)
library(gridExtra)
library(grid)
library(ggplotify)
library(data.table)

dat <- read.table('{input}', header=T, as.is=T, sep='\t')
{params.filterDat[technameFilterString]}
{params.filterDat[capDesignFilterString]}

{params.filterDat[sizeFracFilterString]}
{params.filterDat[sampleRepFilterString]}
{params.filterDat[substSeqTechString]}
{params.filterDat[substSampleRepString]}
{params.filterDat[graphDimensions]}

plotBase <- "p <- ggplot(data=dat, aes(x=1, y=errorRate, fill=errorCategory)) +
geom_bar(stat='identity') + scale_fill_manual(values=c(deletions = '#bfbfbf', insertions = '#ffa64d', mismatches = '#1a1aff')) + ylab('# Errors per mapped base') + xlab('') + guides(fill = guide_legend(title='Error class')) +
scale_y_continuous(labels = label_scientific(digits = 1)) +

{params.filterDat[hideXaxisLabels]}
{GGPLOT_PUB_QUALITY} +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank()) +
"

{params.filterDat[facetPlotSetup]}

save_plot('{output.allErrors[0]}', legendOnly, base_width=wLegendOnly, base_height=hLegendOnly)
save_plot('{output.allErrors[1]}', pXy, base_width=wXyPlot, base_height=hXyPlot)

save_plot('{output.allErrors[2]}', pXyNoLegend, base_width=wXyNoLegendPlot, base_height=hXyNoLegendPlot)
save_plot('{output.allErrors[3]}', pYx, base_width=wYxPlot, base_height=hYxPlot)

save_plot('{output.allErrors[4]}', pYxNoLegend, base_width=wYxNoLegendPlot, base_height=hYxNoLegendPlot)


datDeletionsOnly <- subset(dat, errorCategory=='deletions')

plotBase <- "p <- ggplot(data=datDeletionsOnly, aes(x=1, y=errorRate, fill=errorCategory)) +
geom_bar(stat='identity') + scale_fill_manual(values=c(deletions = '#bfbfbf')) + ylab('# Errors per mapped base') + xlab('') + guides(fill = guide_legend(title='Error class')) +
scale_y_continuous(labels = label_scientific(digits = 1)) +

{params.filterDat[hideXaxisLabels]}
{GGPLOT_PUB_QUALITY} +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank()) +
"

{params.filterDat[facetPlotSetup]}

save_plot('{output.deletionsOnly[0]}', legendOnly, base_width=wLegendOnly, base_height=hLegendOnly)
save_plot('{output.deletionsOnly[1]}', pXy, base_width=wXyPlot, base_height=hXyPlot)

save_plot('{output.deletionsOnly[2]}', pXyNoLegend, base_width=wXyNoLegendPlot, base_height=hXyNoLegendPlot)
save_plot('{output.deletionsOnly[3]}', pYx, base_width=wYxPlot, base_height=hYxPlot)

save_plot('{output.deletionsOnly[4]}', pYxNoLegend, base_width=wYxNoLegendPlot, base_height=hYxNoLegendPlot)
R_SCRIPT
        """


rule getMappingStats:
    input:
        bams="output/mappings/longReadMapping/{sample}.bam",
        fastqs=getReadsFastq,
    output:
        basic="output/statsFiles/"
        + "tmp/{sample}.mapping.stats.tsv",
        spikeIns="output/statsFiles/"
        + "tmp/{sample}.mapping.spikeIns.stats.tsv",
    conda:
        "../envs/xtools_env.yml"
    shell:
        """
uuidTmpOutB=$(uuidgen)
uuidTmpOutS=$(uuidgen)
totalReads=$(zcat {input.fastqs} | fastq2tsv.pl | wc -l)
mappedReads=$(samtools view  -F 4 {input.bams}|cut -f1|sort -T {TMPDIR} |uniq|wc -l)
erccMappedReads=$(samtools view -F 4 {input.bams}|cut -f3| tgrep ERCC- | wc -l)
sirvMappedReads=$(samtools view -F 4 {input.bams}|cut -f3| tgrep SIRV | wc -l)
echo -e "{wildcards.sample}\t$totalReads\t$mappedReads" | awk '{{print $0"\t"$3/$2}}' > {TMPDIR}/$uuidTmpOutB
mv {TMPDIR}/$uuidTmpOutB {output.basic}
echo -e "{wildcards.sample}\t$totalReads\t$erccMappedReads\t$sirvMappedReads" | awk '{{print $0"\t"$3/$2"\t"$4/$2}}' > {TMPDIR}/$uuidTmpOutS
mv {TMPDIR}/$uuidTmpOutS {output.spikeIns}

        """


rule aggMappingStats:
    input:
        lambda wildcards: expand(
            "output/statsFiles/"
            + "tmp/{sample}.mapping.stats.tsv",
            sample=SAMPLES,
        ),
    output:
        "output/statsFiles/" + "all.basic.mapping.stats.tsv",
    shell:
        """
uuidTmpOut=$(uuidgen)
echo -e "sample_name\ttotalReads\tmappedReads\tpercentMappedReads" > {TMPDIR}/$uuidTmpOut
cat {input} | sort -T {TMPDIR}    >> {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}

        """


rule plotMappingStats:
    input:
        "output/statsFiles/" + "all.basic.mapping.stats.tsv",
    output:
        returnPlotFilenames(
            "output/plots/"
            + "lrMapping.basic.stats/{plotUnit}.lrMapping.basic.stats"
        ),
    params:
        filterDat=lambda wildcards: multi_figures(wildcards.plotUnit),
    conda:
        "../envs/R_env.yml"
    shell:
        r"""
cat << 'R_SCRIPT' | R --slave
library(ggplot2)

library(cowplot)
library(plyr)
library(scales)
library(gridExtra)
library(grid)
library(ggplotify)
dat <- read.table('{input}', header=T, as.is=T, sep='\t')
{params.filterDat[technameFilterString]}
{params.filterDat[capDesignFilterString]}

{params.filterDat[sizeFracFilterString]}
{params.filterDat[sampleRepFilterString]}
{params.filterDat[substSeqTechString]}
{params.filterDat[substSampleRepString]}
{params.filterDat[graphDimensions]}

plotBase <- "p <- ggplot(data=dat, aes(x=1, y=percentMappedReads, fill=sample_name)) +
geom_bar(width=0.75,stat='identity', position=position_dodge(width=0.9)) +
scale_fill_manual(values=rep('#b3b3b3', length(unique(dat$sample_name))), name=NULL, labels=NULL) +
geom_hline(aes(yintercept=1), linetype='dashed', alpha=0.7, size=lineSize)+
geom_text(aes(group=sample_name, y=0.01, label = paste(sep='',percent(percentMappedReads),'\n','(',comma(mappedReads),')')), angle=90, size=geom_textSize, hjust=0, vjust=0.5, position = position_dodge(width=0.9)) +
scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
xlab ('') +
{GGPLOT_PUB_QUALITY} + theme(axis.ticks.x = element_blank(), axis.text.x = element_blank()) + "

{params.filterDat[facetPlotSetup]}

save_plot('{output[0]}', legendOnly, base_width=wLegendOnly, base_height=hLegendOnly)
save_plot('{output[1]}', pXy, base_width=wXyPlot, base_height=hXyPlot)

save_plot('{output[2]}', pXyNoLegend, base_width=wXyNoLegendPlot, base_height=hXyNoLegendPlot)
save_plot('{output[3]}', pYx, base_width=wYxPlot, base_height=hYxPlot)

save_plot('{output[4]}', pYxNoLegend, base_width=wYxNoLegendPlot, base_height=hYxNoLegendPlot)
R_SCRIPT
        """


rule aggSpikeInsMappingStats:
    input:
        lambda wildcards: expand(
            "output/statsFiles/"
            + "tmp/{sample}.mapping.spikeIns.stats.tsv",
            sample=SAMPLES,
        ),
    output:
        "output/statsFiles/" + "all.spikeIns.mapping.stats.tsv",
    shell:
        r"""
uuidTmpOut=$(uuidgen)
echo -e "sample_name\tcategory\tcount\tpercent" > {TMPDIR}/$uuidTmpOut
cat {input} | awk '{{print $1"\tSIRVs\t"$4"\t"$6"\n"$1"\tERCCs\t"$3"\t"$5}}' | sort -T {TMPDIR}  >> {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}

        """


rule plotSpikeInsMappingStats:
    input:
        "output/statsFiles/" + "all.spikeIns.mapping.stats.tsv",
    output:
        returnPlotFilenames(
            "output/plots/"
            + "lrMapping.spikeIns.stats/{plotUnit}.lrMapping.spikeIns.stats"
        ),
    params:
        filterDat=lambda wildcards: multi_figures(wildcards.plotUnit),
    conda:
        "../envs/R_env.yml"
    shell:
        r"""
cat << 'R_SCRIPT' | R --slave
library(ggplot2)
library(cowplot)
library(plyr)
library(scales)
library(gridExtra)
library(grid)
library(ggplotify)

dat <- read.table('{input}', header=T, as.is=T, sep='\t')
{params.filterDat[technameFilterString]}
{params.filterDat[capDesignFilterString]}

{params.filterDat[sizeFracFilterString]}
{params.filterDat[sampleRepFilterString]}
{params.filterDat[substSeqTechString]}
{params.filterDat[substSampleRepString]}
{params.filterDat[graphDimensions]}

maxY <- max(dat$percent)
plotBase <- "p <- ggplot(data=dat, aes(x=1, y=percent, fill=category)) +
geom_bar(stat='identity', position=position_dodge()) +
geom_text(position = position_dodge(width = 0.9), size=geom_textSize, aes(y = 0, label = paste(sep='',percent(percent),'\n','(',comma(count),')')), hjust = 0, vjust = 0.5, angle=90) +
scale_fill_manual(values=c('ERCCs' = '#e4b5ff', 'SIRVs' = '#5edba9')) +
ylab('% reads mapped on\nspike-in sequences') +
xlab('') +
guides(fill = guide_legend(title='Spike-in set'))+
scale_y_continuous(labels=percent)+
expand_limits(y=c(0,maxY))+
{params.filterDat[hideXaxisLabels]}
{GGPLOT_PUB_QUALITY} +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank()) +
"

{params.filterDat[facetPlotSetup]}

save_plot('{output[0]}', legendOnly, base_width=wLegendOnly, base_height=hLegendOnly)
save_plot('{output[1]}', pXy, base_width=wXyPlot, base_height=hXyPlot)

save_plot('{output[2]}', pXyNoLegend, base_width=wXyNoLegendPlot, base_height=hXyNoLegendPlot)
save_plot('{output[3]}', pYx, base_width=wYxPlot, base_height=hYxPlot)

save_plot('{output[4]}', pYxNoLegend, base_width=wYxNoLegendPlot, base_height=hYxNoLegendPlot)
R_SCRIPT
        """


rule checkOnlyOneHit:
    input:
        "output/mappings/longReadMapping/{sample}.bam",
    output:
        "output/mappings/longReadMapping/qc/{sample}.bam.dupl.txt",
    conda:
        "../envs/xtools_env.yml"
    shell:
        """
uuidTmpOut=$(uuidgen)
samtools view {input} | cut -f1 | sort -T {TMPDIR} | uniq -dc > {TMPDIR}/$uuidTmpOut
count=$(cat {TMPDIR}/$uuidTmpOut | wc -l)
if [ $count -gt 0 ]; then echo "$count duplicate read IDs found"; mv {input} {input}.dup.bkp; exit 1; fi
mv {TMPDIR}/$uuidTmpOut {output}

        """


rule readBamToBed:
    input:
        "output/mappings/longReadMapping/{sample}.bam",
    output:
        "output/mappings/readBamToBed/{sample}.bed.gz",
    conda:
        "../envs/xtools_env.yml"
    shell:
        r"""
uuidTmpOut=$(uuidgen)
#remove mappings with ultra-short exons after bamtobed

bedtools bamtobed -i {input} -bed12 | perl -ne '$line=$_; @line=split ("\t", $line); @blockSizes=split(",", $line[10]); $allExonsOK=1; foreach $block (@blockSizes){{if ($block<2){{$allExonsOK=0; last;}}}}; if ($allExonsOK==1){{print $line}}'| sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n  | gzip > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}

        """


rule readBedToGff:
    input:
        "output/mappings/readBamToBed/{sample}.bed.gz",
    output:
        "output/mappings/readBedToGff/{sample}.gff.gz",
    shell:
        """
uuidTmpOut=$(uuidgen)
zcat {input} | bed12togff | sort -T {TMPDIR}  -k1,1 -k4,4n -k5,5n  | gzip > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule getReadBiotypeClassification:
    input:
        reads="output/mappings/longReadMapping/{sample}.bam",
        ann=lambda wildcards: "output/annotations/simplified/"
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".gencode.collapsed.simplified_biotypes.gtf",
    output:
        "output/mappings/longReadMapping/reads2biotypes/{sample}.reads2biotypes.{spikeInCategories}.tsv.gz",
    conda:
        "../envs/xtools_env.yml"
    params:
        grepSpikeIns=lambda wildcards: (
            '| grep -vP "^ERCC" | grep -vP "^SIRV"'
            if wildcards.spikeInCategories == "woSpikeIns"
            else ""
        ),
    shell:
        r"""
uuidTmpOut=$(uuidgen)
# keep only the attributes used below (they are repeated for each read/exon overlap)
awk 'BEGIN{{FS=OFS="\t"}} {{attributes=""; if(match($9, /gene_id "[^"]+";/)) attributes=substr($9, RSTART, RLENGTH); if(match($9, /gene_type "[^"]+";/)) attributes=attributes" "substr($9, RSTART, RLENGTH); $9=attributes; print}}' {input.ann} > {TMPDIR}/$uuidTmpOut.ann.gtf
bedtools intersect -split -wao -bed -a {input.reads} -b {TMPDIR}/$uuidTmpOut.ann.gtf {params.grepSpikeIns} |perl -lane '$line=$_; $gid="NA"; $gt="nonExonic"; if($line=~/gene_id "(\S+)";/){{$gid=$1}}; if ($line=~/gene_type "(\S+)";/){{$gt=$1}}; print "$F[3]\t$gid\t$gt\t$F[-1]"'|cut -f1,3|sort -T {TMPDIR} |uniq | gzip > {TMPDIR}/$uuidTmpOut.2
mv  {TMPDIR}/$uuidTmpOut.2 {output}
        """


rule getReadToBiotypeBreakdownStats:
    input:
        "output/mappings/longReadMapping/reads2biotypes/{sample}.reads2biotypes.{spikeInCategories}.tsv.gz",
    output:
        "output/statsFiles/"
        + "tmp/{sample}.readToBiotypeBreakdown.{spikeInCategories}.stats.tsv",
    shell:
        r"""
totalPairs=$(zcat {input} | wc -l)
zcat {input} | cut -f2| sort -T {TMPDIR} |uniq -c |ssv2tsv | awk -v t={wildcards.sample} -v tp=$totalPairs '{{print t"\t"$2"\t"$1"\t"$1/tp}}' > {output}
        """


rule aggReadToBiotypeBreakdownStats:
    input:
        lambda wildcards: expand(
            "output/statsFiles/"
            + "tmp/{sample}.readToBiotypeBreakdown.{spikeInCategories}.stats.tsv",
            sample=SAMPLES,
            spikeInCategories=wildcards.spikeInCategories,
        ),
    output:
        "output/statsFiles/"
        + "all.readToBiotypeBreakdown.{spikeInCategories}.stats.tsv",
    shell:
        r"""
uuidTmpOut=$(uuidgen)
echo -e "sample_name\tbiotype\treadOverlapsCount\treadOverlapsPercent" > {TMPDIR}/$uuidTmpOut
cat {input} | sort -T {TMPDIR}    >> {TMPDIR}/$uuidTmpOut
mv  {TMPDIR}/$uuidTmpOut {output}

        """


rule plotReadToBiotypeBreakdownStats:
    input:
        "output/statsFiles/"
        + "all.readToBiotypeBreakdown.{spikeInCategories}.stats.tsv",
    output:
        returnPlotFilenames(
            "output/plots/"
            + "readToBiotypeBreakdown.stats/{plotUnit}_{spikeInCategories}.readToBiotypeBreakdown.stats"
        ),
    conda:
        "../envs/R_env.yml"
    params:
        filterDat=lambda wildcards: multi_figures(wildcards.plotUnit),
        BtPalette=lambda wildcards: (
            simpleBiotypes_Rpalette_woSpikeins
            if wildcards.spikeInCategories == "woSpikeIns"
            else simpleBiotypes_Rpalette
        ),
    shell:
        r"""
cat << 'R_SCRIPT' | R --slave
library(ggplot2)
library(cowplot)
library(plyr)
library(scales)
library(gridExtra)
library(grid)
library(ggplotify)
library(data.table)

dat <- read.table('{input}', header=T, as.is=T, sep='\t')
{params.filterDat[technameFilterString]}
{params.filterDat[capDesignFilterString]}

{params.filterDat[sizeFracFilterString]}
{params.filterDat[sampleRepFilterString]}
{params.filterDat[substSeqTechString]}
{params.filterDat[substSampleRepString]}
{params.filterDat[graphDimensions]}

dat$biotype=factor(dat$biotype, levels=names({params.BtPalette}), ordered=TRUE)  #otherwise the manual scale is not ordered correctly and "drop=FALSE" (include categories in scale that are absent from data frame) is ignored

plotBase <- "p <- ggplot(data=dat, aes(x=1, y=readOverlapsPercent, fill=biotype)) +
geom_bar(stat='identity') + scale_fill_manual(values={params.BtPalette}, drop = FALSE) + ylab('% read overlaps') + xlab('') + guides(fill = guide_legend(title='Region/biotype')) +
scale_y_continuous(labels = scales::percent) + coord_cartesian(ylim=c(0,1)) +

{params.filterDat[hideXaxisLabels]}
{GGPLOT_PUB_QUALITY} +
theme(axis.ticks.x = element_blank(), axis.text.x = element_blank()) +
"


{params.filterDat[facetPlotSetup]}

save_plot('{output[0]}', legendOnly, base_width=wLegendOnly, base_height=hLegendOnly)
save_plot('{output[1]}', pXy, base_width=wXyPlot, base_height=hXyPlot)

save_plot('{output[2]}', pXyNoLegend, base_width=wXyNoLegendPlot, base_height=hXyNoLegendPlot)
save_plot('{output[3]}', pYx, base_width=wYxPlot, base_height=hYxPlot)

save_plot('{output[4]}', pYxNoLegend, base_width=wYxNoLegendPlot, base_height=hYxNoLegendPlot)
R_SCRIPT
        """
