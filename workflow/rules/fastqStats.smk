# samples given as BAM: extract reads (one record per read) for the read-level checks and stats
rule bamToFastq:
    input:
        lambda wildcards: sampleAnnotDict[wildcards.sample]["absolute_path"],
    output:
        temp("output/fastqs/fromBam/{sample}.fastq.gz"),
    conda:
        "../envs/xtools_env.yml"
    shell:
        r"""
uuid=$(uuidgen)
# sequences and qualities are required downstream (polyA tails, splice junction quality)
count=$(samtools view -F 256 -F 2048 {input} | awk -F"\t" '$10=="*" || $11=="*"' | wc -l)
if [ $count -gt 0 ]; then echoerr "ERROR: $count reads without sequence or base qualities in {input}"; exit 1; fi

samtools fastq -n -F 0x900 {input} | gzip > {TMPDIR}/$uuid
mv {TMPDIR}/$uuid {output}
        """


rule basicFASTQqc:
    input:
        getReadsFastq,
    output:
        "output/fastqs/" + "qc/{sample}.dupl.txt",
    shell:
        """
# check that read IDs don't contain spaces (frequent with ONT)
#zcat {input} | perl -lane 'if ($F[3]) {{die}}'

# check that there are no read ID duplicates
zcat {input} | fastq2tsv.pl | awk '{{print $1}}' | sort -T {TMPDIR} | uniq -dc > {output}
count=$(cat {output} | wc -l)
if [ $count -gt 0 ]; then echo "$count duplicate read IDs found"; mv {output} {output}.tmp; exit 1; fi
        """


rule fastqTimestamps:
    input:
        [sampleAnnotDict[s]["absolute_path"] for s in SAMPLES],
    output:
        "output/statsFiles/" + "all.fastq.timestamps.tsv",
    params:
        samples=SAMPLES,
    shell:
        r"""
uuid=$(uuidgen)
echo -e "sample_name\tFASTQ_modified" > {TMPDIR}/$uuid
paste <(printf '%s\n' {params.samples}) <(printf '%s\n' {input}) | while read sample file; do
echo -e "$sample\t$(stat -L --printf='%y' $file  | awk '{{print $1}}')"
done | sort >> {TMPDIR}/$uuid
mv {TMPDIR}/$uuid {output}
        """


# get read lengths for all FASTQ files:
rule getReadLengthSummary:
    input:
        getReadsFastq,
    output:
        reads="output/statsFiles/"
        + "tmp/{sample}.readlength.tsv.gz",
        summ="output/statsFiles/"
        + "tmp/{sample}.readlengthSummary.tsv",
    conda:
        "../envs/R_env.yml"
    shell:
        r"""
uuidTmpOut=$(uuidgen)
echo -e "sample_name\tlength" |gzip > {TMPDIR}/$uuidTmpOut.gz

zcat {input} | fastq2tsv.pl | perl -F"\t" -slane '$F[0]=~s/^(\S+).*/$1/; print join("\t", @F)' | awk -v s={wildcards.sample} '{{print s,length($2)}}' OFS="\t" | gzip >> {TMPDIR}/$uuidTmpOut.gz

cat << R_SCRIPT | R --slave
library(data.table)
library(tidyverse)
dat<-fread('{TMPDIR}/$uuidTmpOut.gz', header=T, sep='\t')
dat %>%
 group_by(sample_name) %>%
 summarise(n=n(), median=median(length), mean=mean(length), max=max(length)) -> datSumm

write_tsv(datSumm, '{TMPDIR}/$uuidTmpOut.1')
R_SCRIPT

mv {TMPDIR}/$uuidTmpOut.gz {output.reads}
mv {TMPDIR}/$uuidTmpOut.1 {output.summ}
       """


rule aggReadLengthSummary:
    input:
        lambda wildcards: expand(
            "output/statsFiles/"
            + "tmp/{sample}.readlengthSummary.tsv",
            sample=SAMPLES,
        ),
    output:
        summary="output/statsFiles/" + "all.readlength.summary.tsv",
    shell:
        """
uuid=$(uuidgen)
head -n1 {input[0]} > {TMPDIR}/$uuid
tail -q -n+2 {input} | sort >> {TMPDIR}/$uuid
mv {TMPDIR}/$uuid {output}
       """


# plot histograms with R:
rule plotReadLength:
    input:
        "output/statsFiles/"
        + "tmp/{sample}.readlength.tsv.gz",
    output:
        returnPlotFilenames(
            "output/plots/"
            + "readLength.stats/{sample}.readLength.stats"
        ),
    conda:
        "../envs/R_env.yml"
    params:
        filterDat=lambda wildcards: multi_figures(wildcards.sample),
    shell:
        r"""
cat << 'R_SCRIPT' | R --slave
library(ggplot2)
library(cowplot)
library(scales)
library(gridExtra)
library(grid)
library(ggplotify)
library(dplyr)
library(data.table)
dat<-fread('{input}', header=T, sep='\t')
{params.filterDat[technameFilterString]}
{params.filterDat[capDesignFilterString]}

{params.filterDat[sizeFracFilterString]}
{params.filterDat[sampleRepFilterString]}
{params.filterDat[substSeqTechString]}
{params.filterDat[substSampleRepString]}
{params.filterDat[graphDimensions]}

wXyPlot = wXyPlot * 1.2

dat %>%
group_by(sample_name) %>%
summarise(n=n(), med=median(length)) -> datSumm


summaryStats = transform(datSumm, LabelN = paste0('N= ', comma(n)), LabelM = paste0( 'Median= ', comma(med)))

plotBase <- "p <- ggplot(dat, aes(x=length)) +
geom_histogram(aes(y=..density..,fill=sample_name), binwidth=100) +
geom_vline(data = summaryStats, aes(xintercept=med), color='#ff0055', linetype='solid', size=lineSize) +
scale_fill_manual(values=c('#b3b3b3'), name=NULL, labels=NULL) +
geom_text(data = summaryStats, aes(label = LabelN, x = Inf, y = Inf), hjust=1, vjust=1,     size=geom_textSize, fontface = 'bold') +
geom_text(data = summaryStats, aes(label = LabelM, x = med, y = Inf), hjust=-0.1, vjust=2.5,  size=geom_textSize, fontface = 'bold', color='#ff0055') +
coord_cartesian(xlim=c(0, 3500)) +
scale_y_continuous(labels=scientific)+
scale_x_continuous(labels=comma, name='Read length (nts)')+
{GGPLOT_PUB_QUALITY} + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + "

{params.filterDat[facetPlotSetup]}

wYxPlot = wYxPlot * 1.2
wYxNoLegendPlot<- wYxPlot - wLegendOnly

save_plot('{output[0]}', legendOnly, base_width=wLegendOnly, base_height=hLegendOnly)
save_plot('{output[1]}', pXy, base_width=wXyPlot, base_height=hXyPlot)

save_plot('{output[2]}', pXyNoLegend, base_width=wXyNoLegendPlot, base_height=hXyNoLegendPlot)
save_plot('{output[3]}', pYx, base_width=wYxPlot, base_height=hYxPlot)

save_plot('{output[4]}', pYxNoLegend, base_width=wYxNoLegendPlot, base_height=hYxNoLegendPlot)
R_SCRIPT
    """
