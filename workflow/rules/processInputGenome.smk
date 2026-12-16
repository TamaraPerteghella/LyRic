


rule sortIndexGenome:
    input:
        config["GENOMESDIR"] + "{genome}.fa",
    output:
        sorted=config["GENOMESDIR"] + "{genome}.sorted.fa",
        bioperlindex=config["GENOMESDIR"] + "{genome}.sorted.fa.index",
    conda:
        "../envs/perl_env.yml"
    shell:
        r"""
uuid=$(uuidgen)
#check for duplicate sequences:
count=$(cat {input} | fgrep ">" | sort|uniq -d | wc -l)
if [ $count -gt 0 ]; then echo "$count duplicate sequence IDs found"; exit 1; fi

# one line per sequence (60-nt chunks separated by tabs) to sort by name, then back to FASTA, without loading sequences into awk:
LC_ALL=C awk 'function endRecord(){{if(rest!="") printf "\t%s", rest; printf "\n"; rest=""}} /^>/{{if(NR>1) endRecord(); printf "%s", $1; next}} {{rest=rest $0; n=length(rest); for(i=1; i+59<=n; i+=60) printf "\t%s", substr(rest,i,60); rest=substr(rest,i)}} END{{endRecord()}}' {input} | sort -T {TMPDIR} -k1,1 | tr '\t' '\n' > {TMPDIR}/$uuid
mv {TMPDIR}/$uuid {output.sorted}
perl -e 'use Bio::DB::Fasta; my $chrdb = Bio::DB::Fasta->new("{output.sorted}");'
        """


rule sortIndexGenomeCompressed:
    input:
        config["GENOMESDIR"] + "{genome}.fa.gz",
    output:
        sorted=config["GENOMESDIR"] + "{genome}.sorted.fa",
        bioperlindex=config["GENOMESDIR"] + "{genome}.sorted.fa.index",
    conda:
        "../envs/perl_env.yml"
    shell:
        r"""
uuid=$(uuidgen)
#check for duplicate sequences:
count=$(zcat {input} | fgrep ">" | sort|uniq -d | wc -l)
if [ $count -gt 0 ]; then echo "$count duplicate sequence IDs found"; exit 1; fi

# one line per sequence (60-nt chunks separated by tabs) to sort by name, then back to FASTA, without loading sequences into awk:
zcat {input} | LC_ALL=C awk 'function endRecord(){{if(rest!="") printf "\t%s", rest; printf "\n"; rest=""}} /^>/{{if(NR>1) endRecord(); printf "%s", $1; next}} {{rest=rest $0; n=length(rest); for(i=1; i+59<=n; i+=60) printf "\t%s", substr(rest,i,60); rest=substr(rest,i)}} END{{endRecord()}}' | sort -T {TMPDIR} -k1,1 | tr '\t' '\n' > {TMPDIR}/$uuid
mv {TMPDIR}/$uuid {output.sorted}
perl -e 'use Bio::DB::Fasta; my $chrdb = Bio::DB::Fasta->new("{output.sorted}");'
        """


rule makeGenomeFile:
    input:
        config["GENOMESDIR"] + "{genome}.sorted.fa",
    output:
        config["GENOMESDIR"] + "{genome}.sorted.genome",
    shell:
        r"""
 uuid=$(uuidgen)
awk '/^>/{{if(NR>1) print name"\t"len; name=substr($1,2); len=0; next}} {{len+=length($0)}} END{{print name"\t"len}}' {input} | sort -k1,1 > {TMPDIR}/$uuid
mv {TMPDIR}/$uuid {output}
        """


rule makeGencodePartition:
    input:
        gtf=lambda wildcards: GENOMETOANNOTGTF[wildcards.genome],
        genome=lambda wildcards: config["GENOMESDIR"]
        + wildcards.genome
        + ".sorted.genome",
    conda:
        "../envs/xtools_env.yml"
    output:
        "output/annotations/{genome}.partition.gff",
    shell:
        """

partitionAnnotation.sh {input.gtf} {input.genome} | sortgff > {output}

# QC:
genomeSize=$(cat {input.genome} | cut -f2|sum.sh)
testSize=$(cat {output} | awk '{{print ($5-$4)+1}}' | sum.sh)
if [ $testSize -ne $genomeSize ]; then
echoerr "ERROR: sum of feature sizes in output gff is not equal to genome size. The output is probably bogus."
exit 1
fi
        """


rule makeSirvGff:
    input:
        lambda wildcards: GENOMETOANNOTGTF[wildcards.genome],
    output:
        "output/annotations/{genome}.SIRVs.gff",
    shell:
        """
cat {input} | awk '$1 ~ /SIRV/' | sortgff > {output}

        """


rule makeGencodeBed:
    input:
        lambda wildcards: GENOMETOANNOTGTF[wildcards.genome],
    output:
        "output/annotations/{genome}.bed",
    shell:
        """
cat {input} | gff2bed_full.pl - |sortbed > {output}
        """


rule simplifyGencode:
    input:
        lambda wildcards: GENOMETOANNOTGTF[wildcards.genome],
    output:
        "output/annotations/simplified/{genome}.gencode.simplified_biotypes.gtf",
    shell:
        """
uuidTmpOut=$(uuidgen)
cat {input}  | simplifyGencodeGeneTypes.pl - | sort -T {TMPDIR}     -k1,1 -k4,4n -k5,5n  > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}
        """


rule collapseGencode:
    input:
        "output/annotations/simplified/{genome}.gencode.simplified_biotypes.gtf",
    output:
        "output/annotations/simplified/{genome}.gencode.collapsed.simplified_biotypes.gtf",
    threads: 1
    conda:
        "../envs/xtools_env.yml"
    shell:
        """
uuid=$(uuidgen)
uuidTmpOut=$(uuidgen)
cat {input} | skipcomments | sort -T {TMPDIR}  -k1,1 -k4,4n -k5,5n  | tmerge --exonOverhangTolerance {ExonOverhangTolerance} - |sort -T {TMPDIR}  -k1,1 -k4,4n -k5,5n  > {TMPDIR}/$uuid
uuidL=$(uuidgen)

bedtools intersect -s -wao -a {TMPDIR}/$uuid -b {TMPDIR}/$uuid | buildLoci.pl - |sort -T {TMPDIR}  -k1,1 -k4,4n -k5,5n    > {TMPDIR}/$uuidL
mergeToRef.pl {input} {TMPDIR}/$uuidL | sort -T {TMPDIR}  -k1,1 -k4,4n -k5,5n  > {TMPDIR}/$uuidTmpOut
mv {TMPDIR}/$uuidTmpOut {output}

        """
