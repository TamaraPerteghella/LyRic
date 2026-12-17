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

Rscript {RSCRIPTS}/getReadLengthSummary.R {TMPDIR}/$uuidTmpOut.gz {TMPDIR}/$uuidTmpOut.1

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
        samples=lambda wildcards: plotUnitSamples(wildcards.sample),
        singleSample=lambda wildcards: isSingleSamplePlot(wildcards.sample),
    shell:
        r"""
Rscript {RSCRIPTS}/plotReadLength.R {input} {params.singleSample} {output} {params.samples}
    """
