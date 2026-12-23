# nf-core/pathogenepidemiology: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

<!-- TODO nf-core: Write this documentation describing your workflow's output -->

In the GATK subworkflow, chromosome VCFs larger than 8000 bytes pass through VQSR.
VCFs of 8000 bytes or smaller bypass VQSR and contribute **unrecalibrated calls**
to their platform and library strategy cohort alongside completed VQSR outputs; small chromosomes are not dropped.
VCFs remain paired with their indexes. Each contig has one calling BED and one
VCF per cohort: `<platform>_<strategy>__chr1.vcf.gz` (or `<platform>_<strategy>__chr1.snp.recal.vcf.gz` after VQSR).
Per-sample GVCFs are named `sample.chr1.g.vcf.gz`.
Duplicate contigs across interval files cause a workflow error before conversion.
`GATK_MOI` collects indexed VQSR and bypass outputs separately for each platform and library strategy cohort.
The nf-core `BCFTOOLS_CONCAT` wrapper sorts input VCF filenames lexicographically
(`chr1`, `chr10`, `chr2`) before invoking `bcftools concat`; the executable does
not perform this sorting. The pipeline assumes this filename order is the intended
concatenation order, not reference-index or natural chromosome order. Original VCF
and index filenames are retained without numbered staging aliases.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [FastQC](#fastqc) - Raw and filtered read QC for non-ONT samples
- [NanoPlot and Filtlong](#nanoplot-and-filtlong) - ONT read QC and length filtering
- [BBDuk](#bbduk) - Non-ONT adapter trimming and contaminant filtering
- [ONT alignment](#ont-alignment) - Competitive mapping and selection of primary parasite alignments
- [ONT variant calling](#ont-variant-calling) - Per-sample DeepVariant calls for ONT WGS
- [Cohort variant normalization](#cohort-variant-normalization) - Reference normalization of concatenated cohort VCFs
- [Variant annotation](#variant-annotation) - bcftools csq or fastVEP consequence annotation of the cohort BCF
- [Phylogeny](#phylogeny) - IQ-TREE phylogenetic inference per cohort
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

FastQC runs on raw reads and on reads after BBDuk filtering. Report filenames
use `<sample_id>_raw` and `<sample_id>_filtered` prefixes, with mate numbers
appended for paired-end reads. MultiQC includes both stages.

### BBDuk

For non-ONT samples, the local `bbduk_custom` module runs as two distinct tasks,
`BBDUK_TRIM` followed by `BBDUK_FILTER`.

- `trimmed/`: adapter-trimmed `*_trimmed.fastq.gz`, `*.trimmed.bbduk.log`,
  `*.trimmed.stats.txt` and `*.trimmed.discarded.fastq.gz`. These rejects failed
  trimming/length checks; they are **not** contaminant matches.
- `filtered/`: final `*_filtered.fastq.gz`, `*.filtered.bbduk.log`,
  `*.filtered.stats.txt` and `*.filtered.discarded.fastq.gz`. Filtering removes whole
  reads matching PhiX or the supplied host/contaminant reference, rather than
  trimming them. For paired-end data the default BBDuk pair-removal policy is
  retained: a matching mate rejects the pair, so a rejected mate need not itself match.

The preprocessing `bbduk_stats` and `bbduk_logs` channels contain reports from
all BBDuk stages with distinct filenames. `bbduk_dropped` contains contaminant
filtering rejects only. Trimming rejects are still published separately in `trimmed/`.

### NanoPlot and Filtlong

- `nanoplot/<sample_id>/raw/`: NanoPlot reports, plots and `*NanoStats.txt`
  from raw ONT reads, prefixed with `<sample_id>_raw_`.
- `nanoplot/<sample_id>/filtered/`: NanoPlot outputs from Filtlong-filtered
  reads, prefixed with `<sample_id>_filtered_`.
  MultiQC includes statistics for both stages. Sample names are subject to
  MultiQC's filename cleaning and any custom renaming settings.
- `filtlong/`: `<sample_id>.filtlong.fastq.gz` and
  `<sample_id>.filtlong.log`. The length-filtered FASTQ is the input to
  competitive alignment and has not been filtered against a host reference.
  MultiQC does not summarise the default length-only Filtlong run: its parser
  requires a target base count in the log. The log remains available in `filtlong/`.

### ONT alignment

- `aligned_l/<sample_id>.bam` and `.bam.bai`: coordinate-sorted, indexed BAM
  of mapped primary parasite alignments overlapping the core BED. Overlapping
  alignments are retained untrimmed; off-core alignments are excluded. The
  BAM header uses the parasite reference when no host is supplied. With a host,
  it retains original contig IDs from the combined reference, including
  host IDs, but no alignments to host contigs are retained. An empty result
  still has a BAM and index.

MultiQC's ONT SAMtools alignment statistics are computed from the retained BAM,
not the combined alignment or the raw FASTQ. A selected alignment does not rule
out host sequence in the read. No host-depleted FASTQ is produced. The competitive
BAM is retained in the task work directory and is not published. The combined
reference and minimap2 index are generated in task work directories and may also
be published by process configuration.
`FIND_CONCATENATE` orders the original
parasite and host FASTAs by staged basename, so the combined reference may place
host records before parasite records.

### ONT variant calling

- `deepvariant/<sample_id>.vcf.gz`: DeepVariant calls from the prepared calling intervals. The pipeline gathers sharded calls using the filename ordering applied by the bcftools concat wrapper. This order may differ from the contig order in the query reference index.
- `deepvariant/<sample_id>.vcf.gz.csi`: Index for the sample VCF.
- `varcalls/cohort.wgs.ont.deepvariant.bcf.gz`: merged ONT cohort calls with AC, AN and AF tags.
- `varcalls/cohort.wgs.ont.deepvariant.bcf.gz.csi`: Index for the ONT cohort BCF.
- `varcalls/cohort.amplicon.ont.deepvariant.bcf.gz`: merged ONT amplicon cohort calls with AC, AN and AF tags.
- `varcalls/cohort.amplicon.ont.deepvariant.bcf.gz.csi`: Index for the ONT amplicon cohort BCF.

Cohort outputs use lowercase `cohort.<library_strategy>.<platform>.<caller>`
prefixes. For example, the Illumina WGS HaplotypeCaller cohort is
`cohort.wgs.illumina.haplotypecaller`.

### Cohort variant normalization

- `varcalls/<cohort_id>_norm.vcf.gz`: Reference-normalized cohort VCF produced by `GATK_MOI` after cohort concatenation. Variants are left-aligned and checked against the query reference.
- `varcalls/<cohort_id>_norm.vcf.gz.csi`: CSI index for the normalized cohort VCF.

### Variant annotation

<details markdown="1">
<summary>Output files</summary>

- `annotation/`
  - `cohort.<library_strategy>.<platform>.<caller>.annotated.bcf.gz`: cohort BCF annotated with `bcftools csq` (default) or fastVEP.
  - `cohort.<library_strategy>.<platform>.<caller>.annotated.bcf.gz.csi`: index for the annotated BCF.

</details>

Annotation runs after variant calling and uses the GFF supplied with `--gff`, or
the bundled P. falciparum GFF when omitted. The GFF must include every contig
in the query FASTA index.
Set `--annotator fastvep` to use fastVEP with `--everything`; otherwise
`bcftools csq` annotates each BCF record independently and writes the `BCSQ`
field.

### Phylogeny

- `split/<cohort_id>/contigs/<cohort_id>.contig_<number>.fa`: per-contig consensus sequences.
- `mafft/<cohort_id>/<cohort_id>.contig_<number>.fas`: per-contig alignments.
- `iqtree/<cohort_id>/`: IQ-TREE outputs for each cohort, including the tree,
  report and log. The directory also contains `<cohort_id>.GTRPMIX.nex` when generated.
  For example, ONT WGS outputs are in `iqtree/cohort.wgs.ont.deepvariant/`.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
