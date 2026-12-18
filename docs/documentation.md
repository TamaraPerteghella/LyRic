[LyRic](https://github.com/julienlag/LyRic/) is a versatile automated transcriptome annotation and analysis workflow written in the [Snakemake](https://snakemake.readthedocs.io/en/stable/) language. Its core functionality is the production of:

1. a set of high-quality RNA **Transcript Models (TMs)** mapped onto a genome sequence, based on Long-Read (LR) RNA sequencing data.
2. various **summary statistics plots** and analysis results that describe the input and output data in details
3. an **interactive HTML table** reporting statistics for each input sample, enabling easy and intuitive sample-to-sample comparison
4. a **[UCSC Track Hub](http://genome.cse.ucsc.edu/goldenPath/help/hgTrackHubHelp.html)** to display output TMs, as well as various other tracks produced by LyRic.

(Note that features 2, 3 and 4 can be easily switched on and off).

LyRic is platform-agnostic, _i.e._ it can deal with FASTQ data coming from both the ONT and PacBio platforms, or with reads already mapped (BAM).

# Table of Contents

* TOC
{:toc}

# Installation & Dependencies

LyRic depends on the following software:

- **Conda**: Official installation instructions [here](https://docs.anaconda.com/anaconda/install/linux/)
- **Snakemake 8+**: Official installation instructions [here](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html).
**WARNING: Snakemake version < 8 will not work.**

Please install those as a prerequisite. Once this is completed:

1. `cd` to the directory where you intend to run the LyRic workflow (referred to as the **working directory** below).

2. Clone LyRic Snakefiles:

   `git clone https://github.com/julienlag/LyRic.git ./LyRic`

3. Customize the [configuration variables](#workflow-configuration-variables) and [`cluster_config.json`](cluster_config.json) according to your needs.

All paths mentioned below are relative to the working directory.

# Execution

Note that running LyRic under a Snakemake-compatible HPC environment such as SGE/UGE is highly recommended.

An example bash script launching LyRic in [cluster/DRMAA mode](https://snakemake.readthedocs.io/en/stable/tutorial/additional_features.html?highlight=drmaa#cluster-execution) is provided ([`run_snakemake_EXAMPLE.sh`](run_snakemake_EXAMPLE.sh)), together with its accompanying workflow configuration ([`config_EXAMPLE.json`](config_EXAMPLE.json)) and cluster configuration ([`cluster_config.json`](cluster_config.json)) files. Note that you will need to customize these config files manually before your first LyRic run. Once this is done, make sure you're in your working directory and issue the following command to run LyRic:

`./LyRic/run_snakemake_EXAMPLE.sh`

Please refer to Snakemake's [documentation](https://snakemake.readthedocs.io/en/stable/executing/cli.html) for more advanced usage.

# Input

The sample annotation file (config variable `SAMPLE_ANNOT`) is the only list of samples LyRic uses. Input file names are never parsed, except for the `.bam` extension (see [below](#lr-bam-files)): every sample-specific property (FASTQ/BAM path, genome, sequencing technology, ...) is read from that file.

## Mandatory input

### Sample annotation file

**_NOTE_**: **Never, [EVER](https://www.nature.com/articles/d41586-021-02211-4) use Excel /LibreOffice or the like to edit this file!!!** Here's a [good TSV editor](https://edit-csv.net/), also available as a [VSCode](https://code.visualstudio.com/) [extension](https://github.com/janisdd/vscode-edit-csv).

Tab-separated file with a header line and one row per sample (_i.e._ per LR FASTQ or BAM file). Its path is controlled by config variable `SAMPLE_ANNOT`. The file used for the test data, [`resources/test-data/sample_annotations.tsv`](../resources/test-data/sample_annotations.tsv), is a working example.

Mandatory columns:

- **`absolute_path`** (string):

  path to the LR FASTQ file (gzipped) of the sample (absolute, or relative to the directory Snakemake is run from), or to its BAM file if the reads are already mapped. A file name ending in `.bam` is read as BAM, anything else as FASTQ; the file name itself is otherwise free. FASTQ and BAM samples can be mixed.

- **`sample_name`** (string):

  the sample identifier. Must be unique, and must not contain '`.`', '`/`' or whitespace. It is used as the basename of all sample-specific output files (_e.g._ `output/mappings/mergedReads/<sample_name>.HiSS.tmerge...gff.gz`) and as the sample label in statistics tables and plots.

- **`genome`** (string):

  genome assembly identifier to map the sample against (_e.g._ `hg38`). Must match a genome FASTA file in `GENOMESDIR` (see [below](#genome-sequences)) and, when used, a key of config variables `genomeToAnnotGtf`, `genomeToCAGEpeaks` and `genomeToDHSpeaks`.

- **`tech`** (string):

  sequencing technology, one of `ONT`, `pacBioSI`, `pacBioSII` (case-insensitive). Sets the minimap2 preset (`splice` for ONT, `splice:hq` for PacBio); mandatory but not used for mapping if the sample is given as BAM.

- **`filter_SJ_Qscore`** (integer):

  minimum average Phred sequencing quality of read sequences +/- 3 nts around all their splice junctions for a spliced read to be considered high-confidence (see [glossary entry](#hcgm) below). Example values: `10` for ONT, `30` for PacBio HiFi reads.

Optional columns:

- **`use_matched_HiSeq`** (boolean, default `FALSE`):

  if `TRUE`, the sample's splice junctions are confirmed with matched Illumina short reads, which produces HiSS files for it (see [glossary entry](#hiss) below). Requires columns `hiseq_r1` and `hiseq_r2`.

- **`hiseq_r1`**, **`hiseq_r2`** (string):

  absolute paths to the pair of Illumina FASTQ files matched to the sample. Must be filled for samples with `use_matched_HiSeq` set to `TRUE`; may be left empty otherwise.

- **`capture_targets`** (string):

  path to the capture-targeted regions of the sample (see [below](#capture-targeted-regions)). Mandatory column when config variable `CAPTURE` is `True`.

- **`project`** (string):

  the (sub-)project the sample belongs to. One interactive HTML summary stats table is produced per distinct value (see [below](#interactive-html-summary-stats-table)). Can be any string except '`ALL`'.

- any other column (_e.g._ `cellLine`, `libraryPrep`): free sample metadata. These columns can be used to group samples (config variables `sampleRepGroupBy`, see [below](#tms-merged-across-replicates), and `plotGroupBy`, see [below](#summary-statistics-plots)) and are shown in the HTML summary stats table.

LyRic stops with an explicit error if a mandatory column is missing, a `sample_name` is duplicated or invalid, a FASTQ/BAM file does not exist, or a `tech` value is unknown.

### LR FASTQ files

One gzipped FASTQ file per sample, at the path given in column `absolute_path` of the sample annotation file. Not needed for samples given as BAM.

Note that **poly(A) tails should not have been trimmed from the input reads**, contrary to _e.g._ [PacBio's "mainstream" recommendation](https://github.com/PacificBiosciences/IsoSeq_SA3nUP/wiki/Tutorial:-Installing-and-Running-Iso-Seq-3-using-Conda). Check out the **[pb_gen workflow](https://github.com/julienlag/pb_gen)** if you need to generate LyRic-compatible PacBio Sequel FASTQs from PacBio subread BAMs.

If input reads are not polyadenylated, results will be biased in the following way:

1.  Mono-exonic transcripts will be heavily under-represented. That's because almost no mono-exonic read will make it into the HCGM set (see [glossary entry](#hcgm)).
2.  Transcript 3' end completeness statistics will be substantially under-estimated.

### LR BAM files

Samples whose `absolute_path` ends in `.bam` skip the minimap2 step (rule `longReadMapping`) and enter the workflow at rule `filterBam`, which filters, sorts and indexes the alignments (see [Secondary and supplementary alignments](#secondary-and-supplementary-alignments)). The input BAM is never modified, and needs neither sorting nor indexing.

Requirements:

- reads must be mapped with a **splice-aware** aligner to the sequences of the sample's `genome`. LyRic stops with an error if a sequence of the BAM header is absent from the genome FASTA file or has a different length. The order of the sequences is free.
- read sequences and base qualities must be present (LyRic stops with an error otherwise), and the poly(A) tails must be kept as soft-clipped sequence: they are used to detect polyadenylated reads (see [above](#lr-fastq-files)).
- each read ID must have only one primary (or unmapped) record.

To reproduce LyRic's own mapping: `minimap2 --MD -x <splice|splice:hq> -L -a <genome> <reads>`.

Read-level statistics (number of reads, read lengths, % mapped reads) are computed on the reads present in the BAM. If unmapped reads were removed from it, **% mapped reads is 100%** and these statistics only describe mapped reads.

### Genome sequences

To map RNA sequencing reads against. One genome assembly per file, in (multi-)FASTA format (_i.e._ all chromosomes in separated records of a single FASTA file). Each FASTA file should be named '`<genome_id>.fa`' (or '`<genome_id>.fa.gz`'), where `<genome_id>` is the genome assembly identifier used in column `genome` of the sample annotation file (e.g. '`hg38`' or '`mm10`').

The path to the directory containing genome sequences is controlled by config variable `GENOMESDIR` (see [below](#mandatory-config-variables)).

## Optional input

### Short-read Illumina FASTQ files

If present, pair-ended short reads contained in these files will be used to confirm splice junctions present in the LR FASTQ files. One pair of Illumina FASTQ files per sample, given in columns `hiseq_r1` and `hiseq_r2` of the sample annotation file, and used only for samples with `use_matched_HiSeq` set to `TRUE`.

### Reference annotation GTF

Reference gene annotation file to compare LyRic's output annotation against. Controlled by config variable `genomeToAnnotGtf` (see [below](#optional-config-variables)). This file should also contain spike-in gene annotations (_e.g._ SIRV/ERCC) if your samples include those.

Only needed if any of config variables `produceStatPlots`, `produceTrackHub` and `produceHtmlStatsTable` are `True`.

### SIRV information file

TSV file containing SIRV information. Format should be:

    <transcript_id>\t<length>\t<concentration>

Controlled by config variable `SIRVinfo` (see [below](#optional-config-variables)). Only needed if any of config variables `produceStatPlots` and `produceHtmlStatsTable` are `True`.

### Repeat annotation file

RepeatMasker BED file, containing the coordinates of repeat regions to compare TMs against. Can be easily downloaded from the UCSC Table Browser.
BED files should be named '`<genome_id>.repeatMasker.bed`', where `<genome_id>` is the genome assembly identifier used in column `genome` of the sample annotation file (e.g. '`hg38`' or '`mm10`'). The path to the directory containing repeat files is controlled by config variable `REPEATMASKER_DIR` (see [below](#optional-config-variables)).

Only used by the interactive HTML summary stats table (novel loci QC columns). Without it, those columns are left out of the table.

### Capture-targeted regions

GTF file of non-overlapping capture-targeted regions. Only for RNA capture samples. Each region should be identified by its `transcript_id` and labelled using the `gene_type` GFF attribute to group features into target types (_e.g._ by gene biotype).

Filepath is given per sample in column `capture_targets` of the sample annotation file.

Only needed if config variable `CAPTURE` is `True`.

# Workflow configuration variables

The following config variables are user-customizable. These can be set either via a config file (Snakemake's `--configfile FILE` option) or directly via command line options (`--config [KEY=VALUE [KEY=VALUE ...]]]`). See [Snakemake's CLI's documentation](https://snakemake.readthedocs.io/en/stable/executing/cli.html) for more details. [`config/default.yaml`](../config/default.yaml) is the configuration used for the test data.

## Mandatory config variables

- **`exonOverhangTolerance`** (integer):

  exon overhang tolerance used by tmerge when merging reads into TMs, per sample and across grouped samples (see [below](#tms-merged-across-replicates)).

- **`GENOMESDIR`** (string):

  the path to the directory containing the genome multifastas to map the sequencing reads against (see [corresponding section above](#genome-sequences) for format requirements). Note that you should have write permissions inside this directory, to allow LyRic to build various genome indices in it.

- **`minimumTmergeReadSupport`** (list/JSON array):

  minimum number(s) of reads supporting a TM. Output files are produced for each value (`min<N>reads` in file names).

- **`PROJECT_NAME`** (string):

  a short identifier to name your UCSC track hub and suffix your cluster job names with.

- **`SAMPLE_ANNOT`** (string):

  Path to the sample annotation file (see [corresponding section above](#sample-annotation-file) for format requirements)

## Optional config variables

- **`CAPTURE`** (boolean, default `False`):

  set to '`True`' if some of your data underwent RNA capture and you want to obtain related target coverage statistics etc. Requires column `capture_targets` in the sample annotation file.

- **`genomeToAnnotGtf`** (dictionary/JSON object):

  **_key_**: genome assembly identifier (_e.g._ `hg38`, `mm10`)

  **_value_**: corresponding gene annotation file, in GTF format (_e.g._ gencode v24 GTF).

  Only needed if any of config variables `produceStatPlots`, `produceTrackHub` and `produceHtmlStatsTable` are `True`.

- **`genomeToCAGEpeaks`** (dictionary/JSON object):

  **_key_**: genome assembly identifier (_e.g._ `hg38`, `mm10`)

  **_value_**: corresponding CAGE cluster coordinates to compare TM's 5' ends against, in BED format.

  Only needed if any of config variables `produceStatPlots`, `produceTrackHub` and `produceHtmlStatsTable` are `True`.

- **`genomeToDHSpeaks`** (dictionary/JSON object):

  **_key_**: genome assembly identifier (_e.g._ `hg38`, `mm10`)

  **_value_**: corresponding DHS cluster coordinates to compare TM's 5' ends against, in BED format.

  Only needed if any of config variables `produceStatPlots` and `produceHtmlStatsTable` are `True`.

- **`GROUP_PLOTS`** (boolean, default `False`):

  set to '`True`' to also plot groups of samples together, as defined by config variable `plotGroupBy` (see [below](#summary-statistics-plots)). Only with `produceStatPlots`.

- **`plotGroupBy`** (list/JSON array):

  sample annotation columns defining the plot groups when `GROUP_PLOTS` is `True`: samples with identical values in all these columns are plotted together. The columns must be added to the sample annotation file beforehand; absent columns are ignored (with a warning), and if none is present no grouped plots are made.

- **`produceHtmlStatsTable`** (boolean, default `False`):

  set to '`True`' if you want LyRic to produce interactive HTML summary tables containing various sample-specific statistics (see [below](#interactive-html-summary-stats-table)).

- **`produceStatPlots`** (boolean, default `False`):

  set to '`True`' if you want LyRic to produce summary statistics plots (see [below](#summary-statistics-plots)).

- **`produceTrackHub`** (boolean, default `False`):

  set to '`True`' if you want LyRic to produce a UCSC Track Hub based on your data (see [below](#ucsc-track-hub)).

- **`PROJECT_CONTACT_EMAIL`** (string):

  your contact email (to include in UCSC Track Hub Data). Only needed if config variable `produceTrackHub` is `True`.

- **`PROJECT_LONG_NAME`** (string):

  a long name for your UCSC Track hub. Only needed if config variable `produceTrackHub` is `True`.

- **`REPEATMASKER_DIR`** (string):

  The path to the directory where repeatMasker BED files are located (see relevant section [above](#repeat-annotation-file)).

  Only used if config variable `produceHtmlStatsTable` is `True`.

- **`sampleRepGroupBy`** (list/JSON array):

  list of columns of the sample annotation file used to group samples, _e.g._ replicates of the same experiment. TMs are merged within each group (see [below](#tms-merged-across-replicates)). Columns absent from the sample annotation file are ignored (with a warning); if the variable is not set, or is an empty list, or lists only absent columns, no grouping is done.

- **`SIRVinfo`** (string):

  path to TSV file containing SIRV information (see corresponding section [above](#sirv-information-file) for format requirements).

  If present (and if any of config variables `produceStatPlots` and `produceHtmlStatsTable` are `True`), comparisons between LyRic's transcriptome and SIRV annotations will be performed.

- **`tmergeEndFuzz`** (integer, default: value of `exonOverhangTolerance`):

  tolerated difference (in nt) between the 5' and 3' ends of two reads for them to be counted as the same read when tmerge computes read support (`minReadSupport`) and full-length supporters (`longest_FL_supporters` GFF attribute). Used for the per-sample and grouped-sample merges.

- **`TRACK_HUB_BASE_URL`** (string):

  the base URL of the UCSC Track Hub. It should point to `./output/trackHub/` on your web server.

  Only needed if config variable `produceTrackHub` is `True`.

- **`USE_MATCHED_ILLUMINA`** (boolean, default `False`):

  set to '`True`' to produce the Illumina short-read mapping and splice junction statistics plots (only with `produceStatPlots`). Which samples use matched Illumina reads is set per sample by column `use_matched_HiSeq` of the sample annotation file.

# Output

All files output by LyRic are written under '`./output/`' in the working directory. LyRic will generate various types of output files, listed below.

The production of each output type can be turned on and off using config variables, namely '`produceStatPlots`', `produceHtmlStatsTable`' and `produceTrackHub`'. If all these are set to `False`, the workflow will only produce transcriptome GTF files (which cannot be switched off).

## Secondary and supplementary alignments

(Output directory: `output/mappings/longReadMapping/secondary/`)

Only primary alignments are used by LyRic: secondary, unmapped and supplementary alignments (SAM flags 256, 4 and 2048) are always removed after mapping (rule `filterBam`), for samples given as FASTQ or BAM. Read IDs are used as transcript IDs downstream, so several alignments of a read would be joined into one chimeric transcript.

The secondary and supplementary alignments are stored in `<sample_name>.bam` (sorted and indexed), for reference only: no other step reads this file. The primary alignment of the same reads is kept in the main BAM, `output/mappings/longReadMapping/<sample_name>.bam`. Unmapped reads are discarded.

## Transcriptome GTF files

All reads and transcripts are collapsed/merged using [tmerge](https://github.com/julienlag/tmerge).

### Sample-specific TMs

(Output directory: `output/mappings/mergedReads/`)

One set of GTF files per sample, named after its `sample_name`:

`<sample_name>.HiSS.tmerge.min<N>reads.splicing_status-<all|spliced|unspliced>.endSupport-<all|cagePolyASupported>.gff.gz`

`endSupport-cagePolyASupported` files are only produced if config variable `genomeToCAGEpeaks` is set.

### TMs merged across replicates

(Output directory: `output/mappings/mergedReads/groupedSampleReps/`)

Samples-specific TMs can be further merged across samples according to config variable `sampleRepGroupBy`. Samples with identical values in all `sampleRepGroupBy` columns form one group; the group's files are named after those values joined by '`_`'. For example, with `sampleRepGroupBy: [tech, cellLine]` and the test sample annotation file ([`resources/test-data/sample_annotations.tsv`](../resources/test-data/sample_annotations.tsv)):

- sample `ont_HpreCap_0+_30PE2HG01928Q701Rep1` (`tech` = `ONT`, `cellLine` = `PE2HG01928`) produces group `ONT_PE2HG01928`, _e.g._ `ONT_PE2HG01928.min2reads.splicing_status-all.endSupport-all.gff.gz`.

- samples sharing the same `tech` and `cellLine` would be merged into the same group file.

TMs are merged with tmerge using config variables `exonOverhangTolerance` and `tmergeEndFuzz`; the minimum read support is 1 for groups of one sample and 2 for larger groups (`minimumTmergeReadSupport` is already applied per sample). Groups with a single sample are produced too. If none of the `sampleRepGroupBy` columns is present in the sample annotation file, no grouped files are produced.

## Summary statistics plots

(Output directory: `./output/plots/`)

Controlled by config variable '`produceStatPlots`': boolean. If `True`, multiple statistics plots (PNG, PDF and SVG) will be output inside the output directory, one set per sample: `./output/plots/<statistic>/<sample_name>.<...>`. The underlying per-sample tables are in `./output/statsFiles/tmp/`, and tables aggregating all samples (first column `sample_name`) in `./output/statsFiles/all.*`.

If config variable `GROUP_PLOTS` is `True`, the plots based on the aggregated tables (all except read length and the DHS/CAGE Venn diagrams) are also made per group of samples, with one facet per sample: `./output/plots/<statistic>/grouped/<group>.<...>`. Groups are formed by the sample annotation columns listed in config variable `plotGroupBy`, and named after their values joined by '`_`' ('`.`', '`/`' and spaces replaced by '`-`'); samples with an empty value in one of these columns are left out of grouped plots. For example, with `plotGroupBy: [tech]` and the test sample annotation file, both test samples are plotted together in `./output/plots/<statistic>/grouped/ONT.<...>`.

**_(incomplete section)_**

## Interactive HTML summary stats table

(Output directory: `./output/html/`)

Production of the interactive HTML summary table is controlled by config variable '`produceHtmlStatsTable`' variable. If set to `True`, detailed reports containing various per-sample statistics will be produced in the output directory.

LyRic will produce one table per distinct value of the optional `project` column of the sample annotation file (`./output/html/summary_table_min<N>reads_<project>.html`), plus a global one containing info for all samples (`./output/html/summary_table_min<N>reads_ALL.html`). `./output/html/index.html` links to all of them. Each row is a sample; the sample annotation columns (except file paths) are shown next to the statistics.

For each interactive HTML summary stats table, an accompanying TSV file with the same basename and the `.tsv` extension will also be produced. It contains the same data as the HTML table, in an easily parsable tab-separated format.

**_(incomplete section)_**

## UCSC Track Hub

(Output directory: `./output/trackHub/`)

Controlled by config variable '`produceTrackHub`' (boolean). If true, LyRic will generate a UCSC Track Hub structure in the corresponding output directory. The URL of the resulting Track Hub directory (i.e. where the Genome Browser should fetch the `hub.txt` file) is controlled by config variable `TRACK_HUB_BASE_URL`.

Structure:

- `hub.txt`, `genomes.txt`, and one `<genome>/trackDb.txt` per genome of the sample annotation file.
- `dataFiles/`: the files the tracks point to (BAM + index, bigBed and GFF of TMs, per sample).

In each `trackDb.txt`, all tracks are under one super-track (`lyric`), containing:

- composite track `lyric_output`: per sample, the read alignments (BAM), the TMs and, if `genomeToCAGEpeaks` is set, the full-length (CAGE + polyA-supported) TMs, for each value of `minimumTmergeReadSupport`. Tracks can be filtered by sample, type and minimum read support.
- composite track `lyric_targets` (only if `CAPTURE` is `True`): capture-targeted regions, per sample.
- composite track `lyric_hiSeq_output` (only if a sample has `use_matched_HiSeq` set to `TRUE`): Illumina read alignments, per sample.

# Glossary / Abbreviations

## HCGM

**H**igh-**C**onfidence **G**enome **M**appings.

Filtered read-to-genome mappings characterized by:

- only canonical introns (\*if read is **spliced\***)
- no suspicious introns possibly arising from RT template switching ("_RT-facts_") (\*if read is **spliced\***)
- minimum average sequencing quality of `filter_SJ_Qscore` on the read sequence +/- 3 nts around all their splice junctions. `filter_SJ_Qscore` is set on a per-sample basis in the corresponding column of the sample annotation file (\*if read is **spliced\***)
- a detectable, clipped polyA tail on the read (\*if read is **unspliced\***)

Produced by snakemake rule `highConfidenceReads`.

## HiSS

**Hi**-**S**eq-**S**upported read mappings.

Those correspond to [HCGMs](##hcgm) that have all their splice junctions supported by at least one split read in the Illumina reads matched to the sample (columns `hiseq_r1`/`hiseq_r2`), **if `use_matched_HiSeq` is set to `true`** for the corresponding sample in the sample annotation file (`config[SAMPLE_ANNOT]`). If `use_matched_HiSeq` is `false`, HiSS reads are exactly equivalent to HCGMs.

Produced by Snakemake rule `getHiSeqSupportedHCGMs`.

## LR

**L**ong sequencing **R**ead (typically produced by the PacBio and ONT platforms).

## TM

**T**ranscript **M**odel.

The evidence-based model of an RNA transcript represented as the genomic coordinates of its intron-exon structure. A gene _model_ contains a set of exon-overlapping TMs.
