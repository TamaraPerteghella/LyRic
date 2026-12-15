rule make_hubtxt:
    output:
        "output/trackHub/" + "hub.txt",
    shell:
        """
uuidTmpOut=$(uuidgen)
echo "hub {config[PROJECT_NAME]}
shortLabel {config[PROJECT_LONG_NAME]}
longLabel {config[PROJECT_LONG_NAME]}
genomesFile genomes.txt
email {config[PROJECT_CONTACT_EMAIL]}
" > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule make_genomestxt:
    output:
        temp("output/trackHub/" + "tmp/{genome}.txt"),
    shell:
        """
uuidTmpOut=$(uuidgen)
echo "genome {wildcards.genome}
trackDb {wildcards.genome}/trackDb.txt
" > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule agg_genomestxt:
    input:
        expand("output/trackHub/" + "tmp/{genome}.txt", genome=GENOMES),
    output:
        "output/trackHub/" + "genomes.txt",
    shell:
        """
uuidTmpOut=$(uuidgen)
cat {input} > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


# One trackDb per genome. All tracks of a genome sit in one super-track
# ("lyric"); each sample gets its own tracks, nothing is pooled.
def genome_samples(genome):
    return [s for s in SAMPLES if sampleAnnotDict[s]["genome"] == genome]


def sorted_genome_file(wildcards):
    return (
        config["GENOMESDIR"]
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".sorted.genome"
    )


rule makeSupertrackHeader:
    output:
        temp("output/trackHub/" + "{genome}_SupertrackHeader.txt"),
    shell:
        """
uuidTmpOut=$(uuidgen)
echo "track lyric
superTrack on show
shortLabel {config[PROJECT_NAME]}
longLabel {config[PROJECT_LONG_NAME]}
visibility full
" > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule makeTrackDbTargetsHeader:
    output:
        temp("output/trackHub/" + "{genome}_trackDbTargetsHeader.txt"),
    shell:
        """
uuidTmpOut=$(uuidgen)
echo "track lyric_targets
compositeTrack on
type bigBed 12
shortLabel {config[PROJECT_NAME]} Targets
longLabel {config[PROJECT_NAME]} Targets (captured regions)
priority 9
parent lyric
visibility dense
color 110,30,0
" > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule makeTrackDbTargetsTracks:
    input:
        gff=lambda wildcards: sampleAnnotDict[wildcards.sample]["capture_targets"],
        genome=sorted_genome_file,
    output:
        bigBed="output/trackHub/" + "dataFiles/{sample}_capture_targets.bb",
        trackDb=temp("output/trackHub/" + "{sample}_capture_targets.trackDb.txt"),
    conda:
        "../envs/ucsc_env.yml"
    shell:
        """
uuid=$(uuidgen)
uuid2=$(uuidgen)
uuid3=$(uuidgen)
uuidTmpOutB=$(uuidgen)
uuidTmpOutT=$(uuidgen)
cat {input.genome} | cut -f1 | sort -T {TMPDIR}     |uniq > {TMPDIR}/$uuid2

cat {input.gff} | grep -P "^chr" | grep -v "chrIS" |gff2bed_full.pl -|sort -T {TMPDIR}    -k1,1 -k2,2n -k3,3n  > {TMPDIR}/$uuid3
join  -j1 {TMPDIR}/$uuid2 {TMPDIR}/$uuid3 |ssv2tsv > {TMPDIR}/$uuid
bedToBigBed -as={workflow.basedir}/misc/bed12.as -type=bed12 -extraIndex=name {TMPDIR}/$uuid {input.genome} {TMPDIR}/$uuidTmpOutB
mv {TMPDIR}/$uuidTmpOutB {output.bigBed}

cat << TRACK > {TMPDIR}/$uuidTmpOutT
\ttrack {wildcards.sample}_targets
\tbigDataUrl {TRACK_HUB_DATA_URL}$(basename {output.bigBed})
\tshortLabel {config[PROJECT_NAME]} {wildcards.sample} targets
\tlongLabel {config[PROJECT_NAME]} Targeted regions (sample: {wildcards.sample})
\ttype bigBed 12
\titemRgb on
\tsearchIndex name
\tparent lyric_targets
\tvisibility dense
TRACK

mv {TMPDIR}/$uuidTmpOutT {output.trackDb}
        """


rule makeTrackDbHiSeqOutputHeader:
    output:
        temp("output/trackHub/" + "{genome}_trackDbHiSeqOutputHeader.txt"),
    shell:
        """
uuidTmpOut=$(uuidgen)
echo "track lyric_hiSeq_output
compositeTrack on
type bam
shortLabel {config[PROJECT_NAME]} Illumina HiSeq sequencing output
longLabel {config[PROJECT_NAME]} Illumina HiSeq sequencing output
priority 9
parent lyric
visibility hide
" > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule makeHiSeqBamOutputTracks:
    input:
        "output/mappings/shortReadMappings/hiSeq_{sample}.bam",
    output:
        bam="output/trackHub/" + "dataFiles/hiSeq_{sample}.bam",
        bai="output/trackHub/" + "dataFiles/hiSeq_{sample}.bam.bai",
    conda:
        "../envs/xtools_env.yml"
    shell:
        r"""
uuidTmpOut=$(uuidgen)
uuid=$(uuidgen)
samtools view -H {input} > {TMPDIR}/$uuid
samtools view {input} | grep -P "\tchr" | grep -v "chrIS" >> {TMPDIR}/$uuid
samtools view -b {TMPDIR}/$uuid > {TMPDIR}/$uuidTmpOut
sleep 200s
samtools index {TMPDIR}/$uuidTmpOut

mv {TMPDIR}/$uuidTmpOut {output.bam}
mv {TMPDIR}/$uuidTmpOut.bai  {output.bai}
        """


rule makeHiSeqBamOutputTrackDb:
    input:
        "output/trackHub/" + "dataFiles/hiSeq_{sample}.bam",
    output:
        trackDb=temp("output/trackHub/" + "hiSeq_{sample}_BamOutput.trackDb.txt"),
    params:
        shortLabel=config["PROJECT_NAME"] + " Illumina HiSeq ({sample}) BAMs",
    shell:
        """
uuidTmpOut=$(uuidgen)

cat << TRACK > {TMPDIR}/$uuidTmpOut
\ttrack hiSeq_{wildcards.sample}_BAM
\tbigDataUrl {TRACK_HUB_DATA_URL}$(basename {input})
\tshortLabel {params.shortLabel}
\tlongLabel {params.shortLabel}
\ttype bam
\tbamColorMode gray
\tbamGrayMode aliQual
\tdoWiggle on
\tindelPolyA on
\talwaysZero on
\tmaxHeightPixels 100:35:11
\tparent lyric_hiSeq_output
TRACK

mv {TMPDIR}/$uuidTmpOut {output.trackDb}
        """


rule makeTrackDbOutputHeader:
    params:
        samples=lambda wildcards: " ".join(
            s + "=" + s for s in genome_samples(wildcards.genome)
        ),
        minReadSupports=" ".join(
            str(m) + "=" + str(m) for m in sorted(MINIMUM_TMERGE_READ_SUPPORT)
        ),
        viewsString="allTMs=All_TMs flTMs=Full-length_TMs BAMs=BAMs",
    output:
        temp("output/trackHub/" + "{genome}_trackDbOutputHeader.txt"),
    shell:
        """
uuidTmpOut=$(uuidgen)
echo "track lyric_output
compositeTrack on
type bigBed 12
shortLabel {config[PROJECT_NAME]} sequencing output
longLabel {config[PROJECT_NAME]} long-read sequencing output
itemRgb on
priority 10
parent lyric
subGroup1 sample Sample {params.samples}
subGroup2 minReadSupport Min_read_support_per_TM {params.minReadSupports}
subGroup3 filter Filter {params.viewsString}
dimensions dimX=sample dimY=filter dimA=minReadSupport
filterComposite dimA
visibility squish
" > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule makeBamOutputTracks:
    input:
        "output/mappings/longReadMapping/{sample}.bam",
    output:
        bam="output/trackHub/" + "dataFiles/{sample}.bam",
        bai="output/trackHub/" + "dataFiles/{sample}.bam.bai",
    conda:
        "../envs/xtools_env.yml"
    shell:
        r"""
uuidTmpOut=$(uuidgen)
uuid=$(uuidgen)
samtools view -H {input} > {TMPDIR}/$uuid
samtools view {input} | grep -P "\tchr" | grep -v "chrIS" >> {TMPDIR}/$uuid
samtools view -b {TMPDIR}/$uuid > {TMPDIR}/$uuidTmpOut
sleep 200s
samtools index {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output.bam}
mv {TMPDIR}/$uuidTmpOut.bai {output.bai}
        """


rule makeBamOutputTrackDb:
    input:
        "output/trackHub/" + "dataFiles/{sample}.bam",
    output:
        trackDb=temp("output/trackHub/" + "{sample}_BamOutput.trackDb.txt"),
    shell:
        """
uuidTmpOut=$(uuidgen)

cat << TRACK > {TMPDIR}/$uuidTmpOut
\ttrack {wildcards.sample}_BAM
\tbigDataUrl {TRACK_HUB_DATA_URL}$(basename {input})
\tshortLabel {config[PROJECT_NAME]} {wildcards.sample} BAMs
\tlongLabel {config[PROJECT_NAME]} BAM (read alignments) (sample: {wildcards.sample})
\ttype bam
\tbamColorMode gray
\tbamGrayMode aliQual
\tdoWiggle on
\tindelPolyA on
\talwaysZero on
\tmaxHeightPixels 100:35:11
\tparent lyric_output
\tsubGroups filter=BAMs sample={wildcards.sample}
TRACK

mv {TMPDIR}/$uuidTmpOut {output.trackDb}
        """


# set tmerge BED file
if config.get("genomeToAnnotGtf"):
    tmerge_bed = "output/mappings/mergedReads/colored/{sample}.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-all.bed"
else:
    tmerge_bed = "output/mappings/mergedReads/{sample}.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-all.bed"


rule makeTmergeOutputTracks:
    input:
        bed=tmerge_bed,
        gff="output/mappings/mergedReads/{sample}.HiSS.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-all.gff.gz",
        genome=sorted_genome_file,
    output:
        bigBed="output/trackHub/"
        + "dataFiles/{sample}.tmerge.min{minReadSupport}reads.bb",
        gff="output/trackHub/"
        + "dataFiles/{sample}.tmerge.min{minReadSupport}reads.gff.gz",
        trackDb=temp(
            "output/trackHub/"
            + "{sample}_TmergeOutput.min{minReadSupport}reads.trackDb.txt"
        ),
    conda:
        "../envs/ucsc_env.yml"
    shell:
        """
uuid=$(uuidgen)
uuidTmpOutB=$(uuidgen)
uuidTmpOutT=$(uuidgen)

cat {input.bed} | grep -P "^chr" | grep -v "chrIS"  > {TMPDIR}/$uuid
bedToBigBed -as={workflow.basedir}/misc/bed12.as -type=bed12 -extraIndex=name {TMPDIR}/$uuid {input.genome} {TMPDIR}/$uuidTmpOutB
mv {TMPDIR}/$uuidTmpOutB {output.bigBed}
cp -f {input.gff} {output.gff}

cat << TRACK > {TMPDIR}/$uuidTmpOutT
\ttrack {wildcards.sample}_{wildcards.minReadSupport}_TMs
\tbigDataUrl {TRACK_HUB_DATA_URL}$(basename {output.bigBed})
\tshortLabel {config[PROJECT_NAME]} {wildcards.sample} min{wildcards.minReadSupport}reads TMs
\tlongLabel {config[PROJECT_NAME]} Transcript models (sample: {wildcards.sample}, min. read support per TM: {wildcards.minReadSupport})
\ttype bigBed 12
\titemRgb on
\tsearchIndex name
\tparent lyric_output
\tsubGroups filter=allTMs sample={wildcards.sample} minReadSupport={wildcards.minReadSupport}
TRACK

mv {TMPDIR}/$uuidTmpOutT {output.trackDb}
        """


rule makeFLTmergeOutputTracks:
    input:
        bed="output/mappings/mergedReads/colored/{sample}.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-cagePolyASupported.bed",
        gff="output/mappings/mergedReads/{sample}.HiSS.tmerge.min{minReadSupport}reads.splicing_status-all.endSupport-cagePolyASupported.gff.gz",
        genome=sorted_genome_file,
    output:
        bigBed="output/trackHub/"
        + "dataFiles/{sample}_FL.tmerge.min{minReadSupport}reads.bb",
        gff="output/trackHub/"
        + "dataFiles/{sample}_FL.tmerge.min{minReadSupport}reads.gff.gz",
        trackDb=temp(
            "output/trackHub/"
            + "{sample}_FLTmergeOutput.min{minReadSupport}reads.trackDb.txt"
        ),
    conda:
        "../envs/ucsc_env.yml"
    shell:
        """
uuid=$(uuidgen)
uuidTmpOutB=$(uuidgen)
uuidTmpOutT=$(uuidgen)

cat {input.bed} | grep -P "^chr" | grep -v "chrIS"  > {TMPDIR}/$uuid
bedToBigBed -as={workflow.basedir}/misc/bed12.as -type=bed12 -extraIndex=name {TMPDIR}/$uuid {input.genome} {TMPDIR}/$uuidTmpOutB
mv {TMPDIR}/$uuidTmpOutB {output.bigBed}
cp -f {input.gff} {output.gff}

cat << TRACK > {TMPDIR}/$uuidTmpOutT
\ttrack {wildcards.sample}_{wildcards.minReadSupport}_FL_TMs
\tbigDataUrl {TRACK_HUB_DATA_URL}$(basename {output.bigBed})
\tshortLabel {config[PROJECT_NAME]} {wildcards.sample} min{wildcards.minReadSupport}reads FL TMs
\tlongLabel {config[PROJECT_NAME]} Full-length transcript models (sample: {wildcards.sample}, min. read support per TM: {wildcards.minReadSupport})
\ttype bigBed 12
\titemRgb on
\tsearchIndex name
\tparent lyric_output
\tsubGroups filter=flTMs sample={wildcards.sample} minReadSupport={wildcards.minReadSupport}
TRACK

mv {TMPDIR}/$uuidTmpOutT {output.trackDb}
        """


def track_db_parts(wildcards):
    th = "output/trackHub/"
    g = wildcards.genome
    samples = genome_samples(g)
    hiseq_samples = [s for s in samples if sampleAnnotDict[s]["use_matched_HiSeq"]]
    parts = [th + g + "_SupertrackHeader.txt"]
    if config["CAPTURE"]:
        parts.append(th + g + "_trackDbTargetsHeader.txt")
        parts += expand(th + "{sample}_capture_targets.trackDb.txt", sample=samples)
    parts.append(th + g + "_trackDbOutputHeader.txt")
    parts += expand(
        th + "{sample}_TmergeOutput.min{minReadSupport}reads.trackDb.txt",
        sample=samples,
        minReadSupport=MINIMUM_TMERGE_READ_SUPPORT,
    )
    parts += expand(th + "{sample}_BamOutput.trackDb.txt", sample=samples)
    if config.get("genomeToCAGEpeaks"):
        parts += expand(
            th + "{sample}_FLTmergeOutput.min{minReadSupport}reads.trackDb.txt",
            sample=samples,
            minReadSupport=MINIMUM_TMERGE_READ_SUPPORT,
        )
    if hiseq_samples:
        parts.append(th + g + "_trackDbHiSeqOutputHeader.txt")
        parts += expand(th + "hiSeq_{sample}_BamOutput.trackDb.txt", sample=hiseq_samples)
    return parts


rule catTrackDb:
    input:
        track_db_parts,
    output:
        "output/trackHub/" + "{genome}/trackDb.txt",
    shell:
        """
uuidTmpOut=$(uuidgen)
cat {input} > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """
