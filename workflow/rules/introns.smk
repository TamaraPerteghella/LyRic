rule makeIntrons:
    input:
        "output/mappings/readBedToGff/{sample}.gff.gz",
    output:
        "output/mappings/makeIntrons/{sample}.introns.gff.gz",
    shell:
        """
uuidTmpOut=$(uuidgen)
zcat {input} | makeIntrons.pl - | sort -T {TMPDIR}  -k1,1 -k4,4n -k5,5n     |gzip> {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule getIntronMotif:
    input:
        introns="output/mappings/makeIntrons/{sample}.introns.gff.gz",
        genome=lambda wildcards: config["GENOMESDIR"]
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".sorted.fa",
    output:
        gff="output/mappings/getIntronMotif/{sample}.introns.gff.gz",
        tsv="output/mappings/getIntronMotif/{sample}.transcripts.tsv.gz",
    conda:
        "../envs/perl_env.yml"
    shell:
        """
uuid=$(uuidgen)
mkdir -p {TMPDIR}/$uuid

zcat {input.introns} | grep -vP "^ERCC"| extract_intron_strand_motif.pl - {input.genome} {TMPDIR}/$uuid/$(basename {output.gff} .introns.gff.gz)

gzip {TMPDIR}/$uuid/*
mv {TMPDIR}/$uuid/* $(dirname {output.gff})
        """


rule getGencodeSpliceJunctions:
    input:
        lambda wildcards: GENOMETOANNOTGTF[wildcards.genome],
    output:
        "output/annotations/spliceJunctions/{genome}.gencode.spliceJunctions.list",
    shell:
        """
uuidTmpOut=$(uuidgen)
cat {input} | awk '$3=="exon"' |sort -T {TMPDIR}  -k1,1 -k4,4n -k5,5n | makeIntrons.pl - | awk '{{print $1"_"$4"_"$5"_"$7}}' |sort -T {TMPDIR} |uniq > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule getClsSpliceJunctions:
    input:
        "output/mappings/mergedReads/{sample}.HiSS.tmerge.min{minReadSupport}reads.splicing_status-spliced.endSupport-all.gff.gz",
    output:
        "output/mappings/mergedReads/spliceJunctions/{sample}.tmerge.min{minReadSupport}reads.spliceJunctions.list",
    shell:
        """
uuidTmpOut=$(uuidgen)
zcat {input} | awk '$3=="exon"' |sort -T {TMPDIR}  -k1,1 -k4,4n -k5,5n | makeIntrons.pl - | awk '{{print $1"_"$4"_"$5"_"$7}}' |sort -T {TMPDIR} |uniq > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule getCompareClsGencodeSJsStats:
    input:
        gencodeSJs=lambda wildcards: "output/annotations/spliceJunctions/"
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".gencode.spliceJunctions.list",
        clsSJs="output/mappings/mergedReads/spliceJunctions/{sample}.tmerge.min{minReadSupport}reads.spliceJunctions.list",
    output:
        "output/statsFiles/"
        + "tmp/{sample}.tmerge.min{minReadSupport}reads.vs.Gencode.SJs.stats.tsv",
    shell:
        r"""
uuidTmpOut=$(uuidgen)
#annSJs=$(cat {input.gencodeSJs} | wc -l)
clsSJs=$(cat {input.clsSJs} | wc -l)
commonSJs=$(comm -1 -2 {input.gencodeSJs} {input.clsSJs} | wc -l)
novelSJs=$(comm -1 -3 {input.gencodeSJs} {input.clsSJs} | wc -l)
echo -e "{wildcards.sample}\t$clsSJs\t$commonSJs\t$novelSJs"  > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule aggCompareClsGencodeSJsStats:
    input:
        lambda wildcards: expand(
            "output/statsFiles/"
            + "tmp/{sample}.tmerge.min{minReadSupport}reads.vs.Gencode.SJs.stats.tsv",
            sample=SAMPLES,
            minReadSupport=wildcards.minReadSupport,
        ),
    output:
        "output/statsFiles/"
        + "all.tmerge.min{minReadSupport}reads.vs.Gencode.SJs.stats.tsv",
    shell:
        r"""
uuidTmpOut=$(uuidgen)
echo -e "sample_name\tcategory\tcount\tpercent" > {TMPDIR}/$uuidTmpOut
cat {input} | awk '{{ print $1"\tcommon\t"$3"\t"$3/$2"\n"$1"\tnovel\t"$4"\t"$4/$2}}' | sort -T {TMPDIR}    >> {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule plotCompareClsGencodeSJsStats:
    input:
        "output/statsFiles/"
        + "all.tmerge.min{minReadSupport}reads.vs.Gencode.SJs.stats.tsv",
    output:
        returnPlotFilenames(
            "output/plots/"
            + "tmerge.vs.Gencode.SJs.stats/{plotUnit}.tmerge.min{minReadSupport}reads.vs.Gencode.SJs.stats"
        ),
    conda:
        "../envs/R_env.yml"
    params:
        samples=lambda wildcards: plotUnitSamples(wildcards.plotUnit),
        singleSample=lambda wildcards: isSingleSamplePlot(wildcards.plotUnit),
    shell:
        r"""
Rscript {RSCRIPTS}/plotCompareClsGencodeSJsStats.R {input} {params.singleSample} {output} {params.samples}
        """
