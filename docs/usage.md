# nf-core/pathogenepidemiology: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/pathogenepidemiology/usage](https://nf-co.re/pathogenepidemiology/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

<!-- TODO nf-core: Add documentation about anything specific to running your pipeline. For general topics, please point to (and add to) the main nf-core website. -->

### Read preprocessing

Samples with `instrument_platform` set to `OXFORD_NANOPORE` use the long-read
branch of `PREPROCESS_READS`. Provide one gzipped FASTQ in `fastq_1` and leave
`fastq_2` empty. Filtlong removes reads shorter than 100 bases (`--min_length 100`).
NanoPlot summarises reads before and after filtering. Filtlong applies no
quality threshold, target base count or retention percentage by default. Filtlong does not trim adapters;
use adapter-trimmed input if needed. BBDuk does not run on the ONT branch.
With `--host_fasta` or `--hosturl`, `PREPARE_REFERENCES` concatenates the original parasite and host FASTAs
without rewriting contig IDs, descriptions or sequences, and validates the
combined FASTA with FALINT. `FIND_CONCATENATE` stages the originals into
`to_concatenate/` and orders them by staged basename, so parasite-first order is
not guaranteed. Per-file emptiness, trailing-newline and parasite-FAI
consistency are not checked before concatenation; supply valid reference FASTAs
and a `.fai` that matches the parasite FASTA (or omit the `.fai` so one is
built). FALINT rejects empty records and duplicate contig IDs (the first token
of each header), including collisions between parasite and host records.
`PREPARE_REFERENCES` builds one shared minimap2 index when FALINT emits a
success log; an error log fails the workflow. Log contents are not used to
validate success. The upstream wrapper can suppress `fa-lint`'s exit status and
discard stderr (for example, a diagnostic without a trailing newline). If the
wrapper emits a success log and no error log, the workflow cannot recover that
status or diagnostic.
The main workflow aligns Filtlong reads against it with the `map-ont` preset. If IDs
collide, use references with disjoint IDs before running the pipeline.
A separate nf-core SAMtools View step retains only mapped primary alignments
overlapping the selected core BED, which must contain only parasite intervals
and is passed unchanged to SAMtools. An overlapping
alignment is retained untrimmed; off-core and host alignments are excluded.
There is no MAPQ cutoff.
This is an alignment-based selection, not a guarantee that retained reads
contain no host sequence. The pipeline does not produce host-depleted FASTQ.

### ONT variant calling

DeepVariant runs automatically on `OXFORD_NANOPORE` samples with `library_strategy` set to `WGS`. It uses the diploid `ONT_R104` model for R10.4 reads and requires a container profile with the DeepVariant image. Conda does not support this module. Variant calling is not supported for `AMPLICON` samples, which stop after alignment and QC.

For phylogeny, the pipeline uses the indexed BCF for each sample's platform and library strategy cohort. `bcftools consensus --sample` selects each sample's genotypes without depth or interval masking. Positions without a called variant retain the reference sequence.

For `ILLUMINA` and `DNBSEQ`, the pipeline runs FastQC on raw and filtered reads and invokes the local
`bbduk_custom` module twice under
distinct aliases, creating two BBDuk tasks per sample: `BBDUK_TRIM` trims against
`assets/adapters.fa` only (`ktrim=r`), then `BBDUK_FILTER` filters against
the built-in PhiX reference plus the supplied host reference (`ktrim=f`).
Adapter-only options (`mink`, `tpe`, `tbo`) and the trimming minimum length
remain in the first task. Trimming retains its existing arguments. Filtering
uses `ktrim=f k=31 hdist=0 qhdist=0 speed=0`; compared with the earlier
two-stage filtering command (`ktrim=f k=23 prealloc=t qhdist=1 speed=2 -da`),
this changes k-mer length and matching/search settings and removes `prealloc=t`
and `-da`. The stage split and these filtering parameter changes are distinct
changes; read retention alone does not establish filtering specificity.

FastQC and NanoPlot distinguish raw and filtered reports with the prefixes
`<sample_id>_raw` and `<sample_id>_filtered`. MultiQC includes both stages. NanoPlot publishes
reports under `nanoplot/<sample_id>/raw/` and `nanoplot/<sample_id>/filtered/`.
MultiQC filename cleaning and custom renaming settings can affect displayed labels.

The `PREPROCESS_READS` subworkflow branches by instrument platform and emits
separate filtered FASTQ streams for ONT and non-ONT samples. The main
workflow handles competitive alignment and BAM postprocessing after ONT read
preprocessing, alongside the separate short-read alignment track. When neither
host option is set, short reads still undergo PhiX filtering and ONT reads align
to the parasite genome alone. The same core BED filter and BAM indexing apply.

### Reference FASTA inputs

Use `--query_fasta /path/reference.fa` and/or `--host_fasta /path/host.fa.gz`
to supply local references. Each supplied file independently skips its
corresponding `queryurl` or `hosturl` download; omitting either file retains
that URL's configured default. Make sure the configured host is correct
for your samples.

`--fasta` and the FASTA selected by `--genome` do not select the query reference.
Use `--query_fasta` or `--queryurl` instead.

Each parameter accepts one existing file with extension `.fa`, `.fasta` or
`.fna`, optionally compressed with gzip (`.gz`). Local file basenames must start
with a letter, digit or underscore and contain only ASCII letters, digits, dots,
underscores and hyphens (no spaces or shell metacharacters). This restriction
applies to the basename, not its parent directories.
For both local and downloaded
references, gzipped files are decompressed and plain FASTAs pass through
directly. For an explicitly supplied `/refs/query.fa` (or `/refs/query.fa.gz`),
the pipeline automatically selects these optional auxiliary files in `/refs`:

| Index class         | Exact auxiliary filenames                                                               |
| ------------------- | --------------------------------------------------------------------------------------- |
| FASTA index         | `query.fa.fai`                                                                          |
| Sequence dictionary | `query.dict`                                                                            |
| BWA-MEM3            | `query.fa.0123`, `query.fa.amb`, `query.fa.ann`, `query.fa.bwt.2bit.64`, `query.fa.pac` |

For `.fasta` or `.fna`, retain that extension in FASTA/BWA sidecars and remove
it for `.dict`. Only exact regular readable auxiliary files are accepted;
invalid existing auxiliary file paths fail validation. Missing index classes are built.
An incomplete BWA-MEM3 set is rebuilt in full, never mixed with supplied sidecars.
Gzip inputs use auxiliary files named for the **uncompressed** FASTA; `.gz.fai` and
`.gzi` are not reused. Index/reference identity and binary compatibility are the
user's responsibility. For ONT alignment, pass a pre-built index via `--minimap2_index /path/to/index.mmi` to skip `FIND_CONCATENATE`, `FALINT` and `MINIMAP2_INDEX`; index/reference identity and `map-ont` binary compatibility are likewise the user's responsibility. Standalone host indexes are not used.

Downloaded references use the pinned nf-core WGET module; gzip decompression
uses nf-core GUNZIP and indexing uses SAMTOOLS_FAIDX.
Downloaded references, decompressed files and generated query FASTA indexes are
published under `results/download` (or `<outdir>/download`). Generated
dictionaries publish under `<outdir>/gatk4`, and the five generated BWA-MEM3
sidecars under `<outdir>/bw3i/bwamem3`.
Reused auxiliary files retain their original paths and are passed directly downstream,
not copied into helper tasks or republished. Only the five exact BWA-MEM3 auxiliary files
are passed, not their parent directory. Normal Nextflow task caching and `-resume`
apply to generated indexes and downstream tasks without reference `storeDir`
caching. Tasks consume reference channels, not the published copies.
Reference outputs remain reusable value channels shared by all samples and intervals;
when neither a local host file nor a host URL is supplied, an empty path value
skips the host download. Use distinct parasite and host reference basenames
after decompression to avoid staging and publication collisions.

### Variant annotation

When annotation is enabled, the pipeline annotates the final cohort BCF with
`bcftools csq` by default (`--annotator bcftools`). Use `--annotator fastvep` to run fastVEP with
`--everything` instead; only one annotator runs in each execution. Use
`--gff /path/annotation.gff3` to supply a local GFF/GFF3 resource. When omitted,
the pipeline uses the bundled P. falciparum GFF, `assets/PlasmoDB-71_Pfalciparum3D7.gff`.
Use a GFF for the same assembly as the query reference. When annotation is enabled,
every query FASTA index contig name must appear exactly as a sequence ID in a
feature or `##sequence-region` declaration in the selected GFF. The GFF
can contain extra contigs. If any query contigs are missing, supply a GFF that
matches the query reference with `--gff` or disable annotation and this check
with `--skip_annotation`.

The contig check only verifies sequence IDs. A `##sequence-region` declaration
can pass without any feature records, and missing features cannot receive
feature-based consequences. The annotators also have GFF parser and feature
type limitations, so a matching contig does not guarantee that all features
are recognised or annotated. Check the GFF and annotator output for the features
needed for your analysis.

The bundled filename identifies PlasmoDB release 71 for P. falciparum 3D7.
The candidate release source is
`https://plasmodb.org/common/downloads/release-71/Pfalciparum3D7/gff/data/PlasmoDB-71_Pfalciparum3D7.gff`.

`bcftools csq` reads the BCF directly and predicts
consequences per record (`--local-csq`), so unphased calls do not require
inferred haplotypes. It does not predict the combined effect of multiple
records on a haplotype. The default `bcftools csq` translation uses the standard
genetic code (table 1), whereas P. falciparum mitochondrial genes use table 4.
Mitochondrial coding consequences can therefore be incorrect; assess them
separately with a method that uses the appropriate genetic code. fastVEP
requires an amd64 (x86-64) runtime with the provided environments. It annotates an uncompressed VCF before conversion
back to BCF.
The pipeline keeps platform and library strategy cohorts separate for annotation and phylogeny. bcftools merges ONT sample VCFs within the ONT cohort. The merge does not jointly genotype the samples or infer reference genotypes at sites absent from an input. Short-read cohort BCFs pass through unchanged.

Annotation runs after variant calling and writes
`<outdir>/annotation/<platform>_<strategy>.annotated.bcf.gz` with its `.csi` index for each cohort.

### Intervals

Use the optional `--intervals` parameter to select a BED for ONT and short-read
core filtering, short-read coverage and variant calling. If neither the
command line nor the active configuration sets `intervals`, the pipeline uses
`assets/Pf3D7_core.bed`, not the whole reference. For a different query
reference, provide a matching BED. GATK splits the BED by contig for both WGS calling tracks.

```bash
nextflow run main.nf --intervals /path/selected.bed
```

Provide one local, uncompressed `.bed` file whose contigs and coordinates match
the query reference and contain only parasite intervals; the pipeline does not
filter out host intervals. Its basename must start with a letter, digit or underscore
and contain only letters, digits, dots, underscores and hyphens.

## Samplesheet input

Use `--input` to provide a comma-separated samplesheet with a header row.

```bash
--input '[path to samplesheet file]'
```

| Column                | Description                                                                                                    |
| --------------------- | -------------------------------------------------------------------------------------------------------------- |
| `sample`              | Custom sample name.                                                                                            |
| `sample_accession`    | Sample accession, such as `SAMEA123456`.                                                                       |
| `run_accession`       | Run accession, such as `ERR123456`.                                                                            |
| `fastq_1`             | Required path or URL for the first read file. Use a gzipped FASTQ ending in `.fastq.gz` or `.fq.gz`.           |
| `fastq_2`             | Path or URL for the second read file, with the same extensions as `fastq_1`. Leave blank for single-end reads. |
| `instrument_platform` | Required. Use `ILLUMINA`, `DNBSEQ` or `OXFORD_NANOPORE`.                                                       |
| `library_strategy`    | Required. Use `WGS` or `AMPLICON`.                                                                             |

### Supported library strategies

- `WGS`: runs preprocessing, alignment, QC, variant calling (GATK for `ILLUMINA` and `DNBSEQ`, DeepVariant for `OXFORD_NANOPORE`), annotation and phylogeny.
- `AMPLICON`: runs preprocessing, alignment and QC on `ILLUMINA`, `DNBSEQ` and `OXFORD_NANOPORE`; variant calling is not supported for `AMPLICON` samples on any platform, so they stop after alignment and QC.
- `library_strategy` is case-sensitive (`WGS` or `AMPLICON`); missing or unsupported values fail during samplesheet validation before analysis routing.

Include at least one of the `sample`, `sample_accession` and `run_accession` columns. Each row must provide at least one of these identifiers. The first non-empty value in that order sets the sample ID. The CSV parser trims surrounding whitespace and treats blank fields as missing.

Every supplied identifier, even one that does not set the sample ID, must start with an ASCII letter or digit. The remaining characters can be ASCII letters, digits, dots, underscores or hyphens. For example, `A` and `7-sample_01.v2` are valid. Rename identifiers such as `_sample`, `.sample` and `sample/1` before running the pipeline. Use a letter prefix for values the CSV parser reads as numbers or booleans, such as `123` and `true`.

Resolved sample IDs are case-sensitive and must be unique across all rows, even when they come from different columns. Lower-priority values may repeat if they do not produce duplicate sample IDs. The pipeline rejects duplicate rows rather than grouping or merging their FASTQs. Duplicate diagnostics number data entries from 1 in samplesheet order, excluding the header. To process separate runs as separate entries, give them distinct `sample` values.

Use the exact case shown for platform and library strategy. Samplesheet validation accepts either library strategy for any listed platform. Acceptance does not imply that every combination has a downstream analysis.
The pipeline ignores additional columns, such as ENA metadata from `nf-core/fetchngs`.

Oxford Nanopore samples use single-end reads. Leave `fastq_2` empty for these entries.
See the [example samplesheet](../assets/samplesheet.csv) for paired-end and single-end entries.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/pathogenepidemiology --input ./samplesheet.csv --outdir ./results --genome GRCh37 -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/pathogenepidemiology -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/pathogenepidemiology
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/pathogenepidemiology releases page](https://github.com/nf-core/pathogenepidemiology/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
