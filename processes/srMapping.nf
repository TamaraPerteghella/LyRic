process makeStarIndex{
    tag "Build Genome index"

    input:
    tuple val(file_name), val(genome)

    output:
    path "SA/"
    
    script:
    """
    STAR --runMode genomeGenerate --runThreadN ${params.threads} --genomeDir "SA/" --genomeFastaFiles "${params.genomes_folder}/${params.genome}.fa.gz"
    """
}

process hiSeqReadMapping{
    tag { file_name }

    input:
    tuple val(file_name), val(genome)

    output:
    tuple val(file_name), path("hiSeq_${file_name}.bam"), path("hiSeq_${file_name}.bam.bai")
    
    script:
    """
    echoerr "Mapping"

    STAR --runThreadN ${task.cpus} --readFilesIn ${params.shortreadsdir}/${file_name}_1.fastq.gz ${params.shortreadsdir}/${file_name}_2.fastq.gz \
        --genomeDir "${params.genomes_folder}/STARshort_indices/${params.genome}/SA/" \
        --readFilesCommand zcat --sjdbOverhang 124 \
        --outFileNamePrefix "output/mappings/STAR/`basename {output}`/" \
        --outStd SAM --genomeLoad NoSharedMemory \
        --outSAMunmapped Within --outFilterType BySJout \
        --outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 \
        --outFilterMismatchNmax 999 --outFilterMismatchNoverLmax 0.04 \
        --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000 \
        --outFilterIntronMotifs RemoveNoncanonical --outSAMstrandField intronMotif --outSAMattributes NH HI NM MD AS nM XS \
    | samtools view -b -u -S - | samtools sort -T ${params.TMPDIR} -@ ${task.cpus} -m ${task.memory} - > hiSeq_${file_name}.bam

    sleep 200s
    samtools index hiSeq_${file_name}.bam
    echoerr "Mapping done"
   """
}

process getHiSeqMappingStats{
    tag { file_name }

    input:
    tuple val(file_name), path(bam_file), path(bai_file)

    output:
    path "tmp.hiSeq.mapping.stats.tsv"

    script:
    """
    totalReads=\$(zcat ${params.shortreadsdir}/${file_name}_1.fastq.gz ${params.shortreadsdir}/${file_name}_2.fastq.gz | fastq2tsv.pl | wc -l)
    mappedReads=\$(samtools view  -F 4 ${bam_file} | cut -f1 | sort -T ${params.TMPDIR} --parallel=${params.threads} | uniq |wc -l )
    
    echo -e ${file_name}"\\t\$totalReads\\t\$mappedReads" | awk '{ print \$0"\\t"\$3/\$2 }' > ${file_name}.hiSeq.mapping.stats.tsv
    """
}

process aggHiSeqMappingStats{
    tag "Aggregate HiSeq Mapping Stats"

    input:
    path mapping_stats

    output:
    path "all.hiSeq.mapping.stats.tsv"

    script:
    """
    echo -e "sample_name\\ttotalReads\\tmappedReads\\tpercentMappedReads" > all.hiSeq.mapping.stats.tsv
    cat ${mapping_stats} | sort -T ${params.TMPDIR} --parallel=${params.threads} >> all.hiSeq.mapping.stats.tsv
    """
}

process plotHiSeqMappingStats{
    tag "Plot HiSeq Mapping Stats"
    label 'rplots'    

    input:
    path mapping_stats

    output:
    path "all.hiSeq.mapping.stats.pdf"

    script:
    """
    plotHiSeqMappingStats.R ${mapping_stats} all.hiSeq.mapping.stats.pdf
    """
}

process getHiSeqCanonicalIntronsList{
    tag { file_name }

    input:
    tuple val(file_name), path(bam_file), path(bai_file)
    
    output:
    tuple val(file_name), path("${file_name}.canonicalIntrons.bed")

    script:
    """
    samtools view -b -F 256 -F4 -F 2048 ${bam_file} | bedtools bamtobed -i stdin -bed12 | fgrep -v ERCC > ${file_name}.canonicalIntrons.bed
    """
}

process getHiSeqCanonicalIntronsGenome{
    tag { file_name }

    input:
    tuple val(file_name), val(genome), path(bed_file)

    output:
    path("${file_name}.canonicalIntrons.list")
    path("${file_name}.canonicalIntrons.stats.tsv")

    script:
    """
    split -a 3 -d -e -n l/24 ${bed_file} ${file_name}.bed.split
    bed12togff ${file_name}.bed.split | sort -T ${params.TMPDIR} --parallel=${params.threads} -k1,1 -k4,4n -k5,5n > ${file_name}.gff 
    makeIntrons.pl ${file_name}.gff | extract_intron_strand_motif.pl - ${params.genomes_folder}/${genome}.fa.gz ${params.TMPDIR}/${file_name}
    rm ${file_name}.gff

    cat ${params.TMPDIR}/${file_name}*.introns.gff | perl -lane '\$start=\$F[3]-1; \$end=\$F[4]+1; print \$F[0]."_".\$start."_".\$end."_".\$F[6]' \
        | sort -T ${params.TMPDIR} --parallel=${params.threads} | uniq > ${file_name}.canonicalIntrons.list
    
    echo -e "${file_name}\\t\$(wc -l ${file_name}.canonicalIntrons.list)" > ${file_name}.canonicalIntrons.stats.tsv
    """
}

process aggHiSeqSjStats{
    tag "Aggregate HiSeq SJ Stats"

    input:
    path sj_stats

    output:
    path "all.hiSeq.SJs.stats.tsv"

    script:
    """
    echo -e "sample_name\\ttotalSJs" > all.hiSeq.SJs.stats.tsv
    cat ${sj_stats} | sort -T ${params.TMPDIR} --parallel=${params.threads} >> all.hiSeq.SJs.stats.tsv
    """
}

process plotHiSeqSjStats{
    tag "Plot HiSeq SJ Stats"
    label 'rplots'

    input:
    path sj_stats

    output:
    path "all.hiSeq.SJs.stats.pdf"

    script:
    """
    plotHiSeqSjStats.R ${sj_stats} all.hiSeq.SJs.stats.pdf
    """
}

workflow srMapping {
    take:
    input_samples

    main:
    if ( "${params.short_read}".toBoolean() ) {
        println("Proceeding with short'read mapping with STAR")

        index = makeStarIndex( input_samples.map{ _file_name, genome -> genome }.distinct() )
        hiSeqMapping = hiSeqReadMapping( input_samples )

        input_samples_ch = input_samples.map { file_name, _genome -> file_name }.join(hiSeqMapping)
        hiSeqMapping_stats = getHiSeqMappingStats(input_samples_ch)

        hiSeqMapping_stats_agg = aggHiSeqMappingStats( hiSeqMapping_stats.collect() )
        hiSeqMapping_stats_plt = plotHiSeqMappingStats(hiSeqMapping_stats_agg)

        canonical_introns = getHiSeqCanonicalIntronsList(input_samples_ch)
        canonical_introns_ch = input_samples.join(canonical_introns)
        (canonical_introns_list, canonical_introns_stats) = getHiSeqCanonicalIntronsGenome(canonical_introns_ch)
        canonical_agg = aggHiSeqSjStats( canonical_introns_stats.collect() )
        canonical_plot = plotHiSeqSjStats(canonical_agg)

    } else {
        println("Short read mapping - SKIPPED")
        index = ""
        hiSeqMapping = ""
        hiSeqMapping_stats = ""
        hiSeqMapping_stats_agg = ""
        hiSeqMapping_stats_plt = ""
        canonical_introns = ""
        canonical_introns_list = ""
        canonical_introns_stats = ""
        canonical_agg = ""
        canonical_plot = ""
    }

    emit:
    index
    hiSeqMapping
    hiSeqMapping_stats
    hiSeqMapping_stats_agg
    hiSeqMapping_stats_plt
    canonical_introns
    canonical_introns_list
    canonical_introns_stats
    canonical_agg
    canonical_plot
}