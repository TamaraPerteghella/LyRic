
rule bamToSam:
    input:
        "output/mappings/longReadMapping/{sample}.bam",
    output:
        temp(
            "output/mappings/longReadMapping/{sample}.sam"
        ),
    conda:
        "../envs/xtools_env.yml"
    shell:
        """
uuid=$(uuidgen)

samtools view {input} > {TMPDIR}/$uuid.sam
mv {TMPDIR}/$uuid.sam {output}
        """


rule polyAmapping:
    input:
        reads="output/mappings/longReadMapping/{sample}.sam",
        genome=lambda wildcards: config["GENOMESDIR"]
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".sorted.fa",
    params:
        minAcontent=0.8,
    output:
        "output/mappings/polyAmapping/{sample}.polyAsites.bed.gz",
    conda:
        "../envs/perl_env.yml"
    shell:
        """
uuidTmpOut=$(uuidgen)

cat {input.reads} | samToPolyA.pl --minClipped=10 --minAcontent={params.minAcontent}  --discardInternallyPrimed --minUpMisPrimeAlength=10 --genomeFasta={input.genome} - |sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n     |gzip > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule removePolyAERCCs:
    input:
        "output/mappings/polyAmapping/{sample}.polyAsites.bed.gz",
    output:
        temp(
            "output/mappings/removePolyAERCCs/{sample}.polyAsitesNoErcc.tmp.bed"
        ),
    shell:
        """
uuidTmpOut=$(uuidgen)
zcat {input} | fgrep -v ERCC > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule getPolyAreadsList:
    input:
        "output/mappings/removePolyAERCCs/{sample}.polyAsitesNoErcc.bed",
    output:
        "output/mappings/getPolyAreadsList/{sample}.polyAreads.list",
    shell:
        """
uuidTmpOut=$(uuidgen)
cat {input} | cut -f4 | sort -T {TMPDIR} |uniq > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule getPolyAreadsStats:
    input:
        mappedReads="output/mappings/longReadMapping/{sample}.bam",
        polyAreads="output/mappings/getPolyAreadsList/{sample}.polyAreads.list",
    conda:
        "../envs/xtools_env.yml"
    output:
        "output/statsFiles/"
        + "tmp/{sample}.polyAreads.stats.tsv",
    shell:
        """
uuidTmpOut=$(uuidgen)
mapped=$(samtools view -F4 {input.mappedReads} |cut -f1|sort -T {TMPDIR} |uniq|wc -l)
polyA=$(cat {input.polyAreads} | wc -l)
echo -e "{wildcards.sample}\t$mapped\t$polyA" | awk '{{print $0"\t"$3/$2}}' > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}

        """


rule aggPolyAreadsStats:
    input:
        expand(
            "output/statsFiles/"
            + "tmp/{sample}.polyAreads.stats.tsv",
            sample=SAMPLES,
        ),
    output:
        "output/statsFiles/" + "all.polyAreads.stats.tsv",
    shell:
        r"""
uuidTmpOut=$(uuidgen)
echo -e "sample_name\tcategory\tcount\tpercent" > {TMPDIR}/$uuidTmpOut
cat {input} | awk '{{print $1"\tnonPolyA\t"$2-$3"\t"($2-$3)/$2"\n"$1"\tpolyA\t"$3"\t"$3/$2}}' | sort -T {TMPDIR}  >> {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule plotAllPolyAreadsStats:
    input:
        "output/statsFiles/" + "all.polyAreads.stats.tsv",
    output:
        returnPlotFilenames(
            "output/plots/"
            + "polyAreads.stats/{plotUnit}.polyAreads.stats"
        ),
    params:
        samples=lambda wildcards: plotUnitSamples(wildcards.plotUnit),
        singleSample=lambda wildcards: isSingleSamplePlot(wildcards.plotUnit),
    conda:
        "../envs/R_env.yml"
    shell:
        r"""
Rscript {RSCRIPTS}/plotAllPolyAreadsStats.R {input} {params.singleSample} {output} {params.samples}
        """


rule clusterPolyAsites:
    input:
        "output/mappings/removePolyAERCCs/{sample}.polyAsitesNoErcc.bed",
    output:
        "output/mappings/clusterPolyAsites/{sample}.polyAsites.clusters.bed",
    conda:
        "../envs/xtools_env.yml"
    shell:
        r"""
uuidTmpOut=$(uuidgen)
cat {input} | bedtools merge -s -d 5 -c 4,6 -o distinct -i stdin | awk '{{print $1"\t"$2"\t"$3"\t"$4"\t0\t"$5}}'| perl -F"\t" -lane 'if($F[5] eq "+"){{$F[1]=$F[2]-1}}elsif($F[5] eq "-"){{$F[2]=$F[1]+1}}else{{die}} print join("\t",@F);'|sort -T {TMPDIR}  -k1,1 -k2,2n -k3,3n  > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule makePolyABigWigs:
    input:
        sites="output/mappings/removePolyAERCCs/{sample}.polyAsitesNoErcc.bed",
        genome=lambda wildcards: config["GENOMESDIR"]
        + sampleAnnotDict[wildcards.sample]["genome"]
        + ".sorted.genome",
    output:
        "output/mappings/makePolyABigWigs/{sample}.polyAsitesNoErcc.{strand}.bw",
    conda:
        "../envs/xtools_env.yml"
    shell:
        """
tmpIn=$(uuidgen)
uuidTmpOut=$(uuidgen)
cat {input.sites} | grep -P "^chr" | grep -v "chrIS" > {TMPDIR}/$tmpIn


bedtools genomecov -strand {wildcards.strand} -split -bg -i {TMPDIR}/$tmpIn -g {input.genome} > {TMPDIR}/$uuidTmpOut.bedgraph
bedGraphToBigWig {TMPDIR}/$uuidTmpOut.bedgraph {input.genome} {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}

        """
