rule extractPooledTmsFivepEnds:
    input:
        "output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-all.bed",
    output:
        "output/mappings/mergedReads/5pEnds/{sample}.tmerge.min{minReadSupport}reads.5pEnds.bed",
    shell:
        """
uuidTmpOut=$(uuidgen)
cat {input} |extractTranscriptEndsFromBed12.pl 5 |sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule cageSupportedfivepEnds:
    input:
        fivePends="output/mappings/mergedReads/5pEnds/{sample}.tmerge.min{minReadSupport}reads.5pEnds.bed",
        tms="output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-all.bed",
        cagePeaks=lambda wildcards: GENOMETOCAGEPEAKS[
            sampleAnnotDict[wildcards.sample]["genome"]
        ],
        genome=lambda wildcards: config["GENOMESDIR"]
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".sorted.genome",
    output:
        "output/mappings/mergedReads/cageSupported/{sample}.tmerge.min{minReadSupport}reads.cageSupported5pEnds.bed",
    conda:
        "../envs/xtools_env.yml"
    shell:
        """
uuidTmpOut=$(uuidgen)


cat {input.fivePends} | sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n  | bedtools slop -s -l 50 -r 50 -i stdin -g {input.genome} | bedtools intersect -u -s -a stdin -b {input.cagePeaks} | cut -f4 | filterById keep - '\\t' 4 {input.tms} > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule dhsSupportedfivepEnds:
    input:
        fivePends="output/mappings/mergedReads/5pEnds/{sample}.tmerge.min{minReadSupport}reads.5pEnds.bed",
        tms="output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-all.bed",
        dhsPeaks=lambda wildcards: GENOMETODHSPEAKS[
            sampleAnnotDict[wildcards.sample]["genome"]
        ],
    output:
        "output/mappings/mergedReads/dhsSupported/{sample}.tmerge.min{minReadSupport}reads.dhsSupported5pEnds.bed",
    conda:
        "../envs/xtools_env.yml"
    shell:
        """
uuidTmpOut=$(uuidgen)


cat {input.fivePends} | sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n  | bedtools intersect -u -a stdin -b {input.dhsPeaks} | cut -f4 | filterById keep - '\\t' 4 {input.tms} > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule plotDhsVsCage5primeComparisonStats:
    input:
        dhs="output/mappings/mergedReads/dhsSupported/{sample}.tmerge.min{minReadSupport}reads.dhsSupported5pEnds.bed",
        cage="output/mappings/mergedReads/cageSupported/{sample}.tmerge.min{minReadSupport}reads.cageSupported5pEnds.bed",
    output:
        "output/plots/"
        + "dhsVsCage5primeComparison.venn.stats/{sample}.tmerge.min{minReadSupport}reads.dhsVsCage5primeComparison.venn.stats.pdf",
    conda:
        "../envs/R_env.yml"
    shell:
        """
uuidTmpCage=$(uuidgen)
uuidTmpDhs=$(uuidgen)
cat {input.cage} | cut -f4 |sort|uniq > {TMPDIR}/$uuidTmpCage
cat {input.dhs} | cut -f4 |sort|uniq > {TMPDIR}/$uuidTmpDhs

area1=$(cat {TMPDIR}/$uuidTmpCage | wc -l)
area2=$(cat {TMPDIR}/$uuidTmpDhs | wc -l)
oneItwo=$(comm -1 -2 {TMPDIR}/$uuidTmpCage {TMPDIR}/$uuidTmpDhs |wc -l)

Rscript {RSCRIPTS}/plotDhsVsCage5primeComparisonStats.R {output} $area1 $area2 $oneItwo
        """


rule extractPooledTmsThreepEnds:
    input:
        "output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-all.bed",
    output:
        "output/mappings/mergedReads/3pEnds/{sample}.tmerge.min{minReadSupport}reads.3pEnds.bed",
    shell:
        """
uuidTmpOut=$(uuidgen)
cat {input} |extractTranscriptEndsFromBed12.pl 3 |sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule polyASupportedthreepEnds:
    input:
        threePends="output/mappings/mergedReads/3pEnds/{sample}.tmerge.min{minReadSupport}reads.3pEnds.bed",
        tms="output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-all.bed",
        polyAsites="output/mappings/removePolyAERCCs/{sample}.polyAsitesNoErcc.bed",
        genome=lambda wildcards: config["GENOMESDIR"]
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".sorted.genome",
    conda:
        "../envs/xtools_env.yml"
    output:
        "output/mappings/mergedReads/polyASupported/{sample}.tmerge.min{minReadSupport}reads.polyASupported3pEnds.bed",
    shell:
        """
uuid=$(uuidgen)
uuidTmpOut=$(uuidgen)
cat {input.polyAsites} |sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n  > {TMPDIR}/$uuid.polyAsites.bed


cat {input.threePends} | sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n    | bedtools slop -s -l 5 -r 5 -i stdin -g {input.genome} | bedtools intersect -u -s -a stdin -b {TMPDIR}/$uuid.polyAsites.bed | cut -f4 | filterById keep - '\\t' 4 {input.tms} > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule getCagePolyASupport:
    input:
        polyA="output/mappings/mergedReads/polyASupported/{sample}.tmerge.min{minReadSupport}reads.polyASupported3pEnds.bed",
        cage="output/mappings/mergedReads/cageSupported/{sample}.tmerge.min{minReadSupport}reads.cageSupported5pEnds.bed",
        tms="output/mappings/mergedReads/{sample}.HiSS.tmerge.min{minReadSupport}reads.splicing_status-{splicedStatus}.endSupport-all.gff.gz",
    output:
        stats="output/statsFiles/"
        + "tmp/{sample}.min{minReadSupport}reads.splicing_status-{splicedStatus}.cagePolyASupport.stats.tsv",
        FLbed="output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-{splicedStatus}.endSupport-cagePolyASupported.bed",
        cageOnlyBed="output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-{splicedStatus}.endSupport-cageOnlySupported.bed",
        polyAOnlyBed="output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-{splicedStatus}.endSupport-polyAOnlySupported.bed",
        noCageNoPolyABed="output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-{splicedStatus}.endSupport-noCageNoPolyASupported.bed",
        FLgff="output/mappings/mergedReads/{sample}.HiSS.tmerge.min{minReadSupport}reads.splicing_status-{splicedStatus}.endSupport-cagePolyASupported.gff.gz",
    shell:
        r"""
uuid=$(uuidgen)
uuidTmpOutS=$(uuidgen)
uuidTmpOutB=$(uuidgen)
uuidTmpOutG=$(uuidgen)
zcat {input.tms} > {TMPDIR}/$uuid.tms
cat {TMPDIR}/$uuid.tms |extractGffAttributeValue.pl transcript_id | sort -T {TMPDIR} |uniq > {TMPDIR}/$uuid.all.list

cat {input.polyA} | filterById keep {TMPDIR}/$uuid.all.list '\t' 4 | cut -f4 | sort -T {TMPDIR} |uniq > {TMPDIR}/$uuid.polyA.list
cat {input.cage} | filterById keep {TMPDIR}/$uuid.all.list '\t' 4 | cut -f4 | sort -T {TMPDIR} |uniq > {TMPDIR}/$uuid.cage.list
cat {TMPDIR}/$uuid.polyA.list {TMPDIR}/$uuid.cage.list |sort -T {TMPDIR} |uniq > {TMPDIR}/$uuid.cageOrPolyA.list
comm -1 -2 {TMPDIR}/$uuid.polyA.list {TMPDIR}/$uuid.cage.list |sort -T {TMPDIR} |uniq > {TMPDIR}/$uuid.cage+PolyA.list

comm -2 -3 {TMPDIR}/$uuid.all.list {TMPDIR}/$uuid.cageOrPolyA.list > {TMPDIR}/$uuid.noCageNoPolyA.list
noCageNoPolyA=$(cat {TMPDIR}/$uuid.noCageNoPolyA.list |wc -l)
filterById keep {TMPDIR}/$uuid.noCageNoPolyA.list '"' 4 {TMPDIR}/$uuid.tms | gff2bed_full.pl - | sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n     > {TMPDIR}/$uuid.noCageNoPolyA.bed
mv {TMPDIR}/$uuid.noCageNoPolyA.bed {output.noCageNoPolyABed}

comm -2 -3 {TMPDIR}/$uuid.cage.list {TMPDIR}/$uuid.polyA.list > {TMPDIR}/$uuid.cageOnly.list
cageOnly=$(cat {TMPDIR}/$uuid.cageOnly.list |wc -l)
filterById keep {TMPDIR}/$uuid.cageOnly.list '"' 4 {TMPDIR}/$uuid.tms | gff2bed_full.pl - | sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n  > {TMPDIR}/$uuid.cageOnly.bed
mv {TMPDIR}/$uuid.cageOnly.bed {output.cageOnlyBed}

comm -2 -3 {TMPDIR}/$uuid.polyA.list {TMPDIR}/$uuid.cage.list > {TMPDIR}/$uuid.polyAOnly.list
polyAOnly=$(cat {TMPDIR}/$uuid.polyAOnly.list |wc -l)
filterById keep {TMPDIR}/$uuid.polyAOnly.list '"' 4 {TMPDIR}/$uuid.tms | gff2bed_full.pl - | sort -T {TMPDIR}    -k1,1 -k2,2n -k3,3n  > {TMPDIR}/$uuid.polyAOnly.bed
mv {TMPDIR}/$uuid.polyAOnly.bed {output.polyAOnlyBed}

cageAndPolyA=$(cat {TMPDIR}/$uuid.cage+PolyA.list | wc -l)
let total=$noCageNoPolyA+$cageOnly+$polyAOnly+$cageAndPolyA
filterById keep {TMPDIR}/$uuid.cage+PolyA.list '"' 4 {TMPDIR}/$uuid.tms |sort -T {TMPDIR}  -k1,1 -k4,4n -k5,5n     > {TMPDIR}/$uuidTmpOutG
cat {TMPDIR}/$uuidTmpOutG | gzip > {output.FLgff}
cat {TMPDIR}/$uuidTmpOutG |gff2bed_full.pl - | sort -T {TMPDIR}     -k1,1 -k2,2n -k3,3n  > {TMPDIR}/$uuidTmpOutB
mv {TMPDIR}/$uuidTmpOutB {output.FLbed}
echo -e "{wildcards.sample}\t$total\t$cageOnly\t$cageAndPolyA\t$polyAOnly\t$noCageNoPolyA"  > {TMPDIR}/$uuidTmpOutS
mv {TMPDIR}/$uuidTmpOutS {output.stats}
        """


rule aggCagePolyAStats:
    input:
        lambda wildcards: expand(
            "output/statsFiles/"
            + "tmp/{sample}.min{minReadSupport}reads.splicing_status-{splicedStatus}.cagePolyASupport.stats.tsv",
            sample=SAMPLES,
            minReadSupport=wildcards.minReadSupport,
            splicedStatus=wildcards.splicedStatus,
        ),
    output:
        "output/statsFiles/"
        + "all.min{minReadSupport}reads.splicing_status-{splicedStatus}.cagePolyASupport.stats.tsv",
    shell:
        r"""
uuidTmpOut=$(uuidgen)
echo -e "sample_name\tcategory\tcount\tpercent" > {TMPDIR}/$uuidTmpOut

cat {input} | awk '{{print $1,"cageOnly",$3,$3/$2"\n"$1,"cageAndPolyA",$4,$4/$2"\n"$1,"polyAOnly",$5,$5/$2"\n"$1,"noCageNoPolyA",$6,$6/$2}}' OFS="\t" | sort -T {TMPDIR} >> {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule plotCagePolyAStats:
    input:
        "output/statsFiles/"
        + "all.min{minReadSupport}reads.splicing_status-{splicedStatus}.cagePolyASupport.stats.tsv",
    output:
        returnPlotFilenames(
            "output/plots/"
            + "cagePolyASupport.stats/{plotUnit}.min{minReadSupport}reads.splicing_status-{splicedStatus}.cagePolyASupport.stats"
        ),
    conda:
        "../envs/R_env.yml"
    params:
        samples=lambda wildcards: plotUnitSamples(wildcards.plotUnit),
        singleSample=lambda wildcards: isSingleSamplePlot(wildcards.plotUnit),
    shell:
        r"""
Rscript {RSCRIPTS}/plotCagePolyAStats.R {input} {params.singleSample} {output} {params.samples}
        """
