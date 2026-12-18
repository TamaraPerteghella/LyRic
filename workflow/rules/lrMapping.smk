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
}}' {input.genome} {TMPDIR}/$uuid.header > {TMPDIR}/$uuid.sortedHeader

echoerr "Creating/sorting BAM"
# the reordered header and the alignments (as SAM text, so that they follow the new sequence order)
# are streamed into samtools sort: no intermediate SAM file is written.
# -m is per thread: share 75% of the job's memory between threads, the rest is for overhead
# keep primary alignments only: remove secondary, unmapped and supplementary alignments
{{ cat {TMPDIR}/$uuid.sortedHeader; samtools view -F 256 -F4 -F 2048 {input.bam}; }} \
| samtools sort -T {TMPDIR}  --threads {threads}  -m $(( {resources.mem_mb} * 3 / 4 / {threads} ))M - > {TMPDIR}/$uuidTmpOut
# secondary, then supplementary (non-secondary) alignments
{{ cat {TMPDIR}/$uuid.sortedHeader; samtools view -f 256 {input.bam}; samtools view -f 2048 -F 256 {input.bam}; }} \
| samtools sort -T {TMPDIR}  --threads {threads}  -m $(( {resources.mem_mb} * 3 / 4 / {threads} ))M - > {TMPDIR}/$uuidTmpOut.secondary
rm {TMPDIR}/$uuid.sortedHeader {TMPDIR}/$uuid.header
echoerr "Done creating/sorting BAM"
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
        samples=lambda wildcards: plotUnitSamples(wildcards.plotUnit),
        singleSample=lambda wildcards: isSingleSamplePlot(wildcards.plotUnit),
    shell:
        r"""
Rscript {RSCRIPTS}/plotBamqcStats.R {input} {params.singleSample} {output.allErrors} {output.deletionsOnly} {params.samples}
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
        samples=lambda wildcards: plotUnitSamples(wildcards.plotUnit),
        singleSample=lambda wildcards: isSingleSamplePlot(wildcards.plotUnit),
    conda:
        "../envs/R_env.yml"
    shell:
        r"""
Rscript {RSCRIPTS}/plotMappingStats.R {input} {params.singleSample} {output} {params.samples}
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
        samples=lambda wildcards: plotUnitSamples(wildcards.plotUnit),
        singleSample=lambda wildcards: isSingleSamplePlot(wildcards.plotUnit),
    conda:
        "../envs/R_env.yml"
    shell:
        r"""
Rscript {RSCRIPTS}/plotSpikeInsMappingStats.R {input} {params.singleSample} {output} {params.samples}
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
        samples=lambda wildcards: plotUnitSamples(wildcards.plotUnit),
        singleSample=lambda wildcards: isSingleSamplePlot(wildcards.plotUnit),
    shell:
        r"""
Rscript {RSCRIPTS}/plotReadToBiotypeBreakdownStats.R {input} {wildcards.spikeInCategories} {params.singleSample} {output} {params.samples}
        """
