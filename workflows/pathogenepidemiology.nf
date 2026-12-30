/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

include { PREPARE_REFERENCES } from '../subworkflows/local/prepare_references'
include { PREPARE_INTERVALS } from '../subworkflows/local/prepare_intervals/main'
include { PREPROCESS_READS } from '../subworkflows/local/preprocess_reads'
include { MINIMAP2_ALIGN } from '../modules/nf-core/minimap2/align/main'
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_ONT } from '../modules/nf-core/samtools/view/main'
include { CALL_VARIANTS_ONT } from '../subworkflows/local/call_variants_ont/main'
include { PREPARE_COHORT } from '../subworkflows/local/prepare_cohort/main'
include { BWAMEM3_MEM } from '../modules/nf-core/bwamem3/mem/main'
include { SAMTOOLS_STATS as SAMTOOLS_STATS_MM2 } from '../modules/nf-core/samtools/stats/main'
include { SAMTOOLS_STATS as SAMTOOLS_STATS_BM3 } from '../modules/nf-core/samtools/stats/main'
include { GATK_MOI } from '../subworkflows/local/gatk_MOI'
include { PHYLOGENY } from '../subworkflows/local/phylogeny'
include { ANNOTATION } from '../subworkflows/local/annotation'
include { BCFTOOLS_STATS } from '../modules/nf-core/bcftools/stats/main'
//include { HMMIBDRS                             } from '../modules/local/hmmibdrs/main'
include { MULTIQC } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap } from 'plugin/nf-schema'
include { paramsSummaryMultiqc } from '../subworkflows/nf-core/utils_nfcore_pipeline/main'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline/main'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_pathogenepidemiology_pipeline/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

def validateLibraryStrategy(meta) {
    def supported = ['WGS', 'AMPLICON']
    def strategy = meta?.library_strategy
    if (strategy instanceof CharSequence) {
        strategy = strategy.toString()
    }
    if (!(strategy in supported)) {
        def sample_id = meta?.id ?: '<unknown>'
        def supplied = (strategy == null || strategy == [] || strategy.toString().trim().isEmpty())
            ? '<missing>'
            : "'${strategy}'"
        error("Unsupported library_strategy ${supplied} for sample '${sample_id}'. Supported values: ${supported.join(', ')}.")
    }
    return meta
}

def isWgsSample(meta) {
    return meta?.library_strategy == 'WGS'
}

def isAmpliconSample(meta) {
    return meta?.library_strategy == 'AMPLICON'
}

workflow PATHOGENEPIDEMIOLOGY {
    take:
    ch_samplesheet // channel: samplesheet read in from --input
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    def ch_validated_samplesheet = ch_samplesheet.map { meta, reads ->
        tuple(validateLibraryStrategy(meta), reads)
    }

    def ch_ont_present = ch_validated_samplesheet
        .filter { meta, _reads -> meta.instrument_platform == 'OXFORD_NANOPORE' }
        .first()
        .map { _meta, _reads -> true }

    //
    // SUBWORKFLOW: Download and index reference fasta files
    //
    PREPARE_REFERENCES(
        params.queryurl,
        params.hosturl,
        params.query_fasta,
        params.host_fasta,
        params.minimap2_index,
        params.gff,
        params.skip_annotation,
        ch_ont_present,
    )
    PREPARE_INTERVALS(
        params.intervals,
        PREPARE_REFERENCES.out.queryfasta,
        PREPARE_REFERENCES.out.queryfai,
        PREPARE_REFERENCES.out.querydict,
    )
    def ch_queryfasta = PREPARE_REFERENCES.out.queryfasta
    def ch_hostfasta = PREPARE_REFERENCES.out.hostfasta
    def ch_queryfai = PREPARE_REFERENCES.out.queryfai

    //
    // SUBWORKFLOW: Platform-specific read QC and filtering
    //
    PREPROCESS_READS(
        ch_validated_samplesheet,
        ch_hostfasta,
    )

    ch_multiqc_files = ch_multiqc_files.mix(
        PREPROCESS_READS.out.fastqc_raw.map { _meta, files -> files },
        PREPROCESS_READS.out.fastqc_filtered.map { _meta, files -> files },
        PREPROCESS_READS.out.nanoplot_raw.map { _meta, files -> files },
        PREPROCESS_READS.out.nanoplot_filtered.map { _meta, files -> files },
        PREPROCESS_READS.out.filtlong_log.map { _meta, files -> files },
        PREPROCESS_READS.out.bbduk_stats.map { _meta, files -> files },
        PREPROCESS_READS.out.bbduk_logs.map { _meta, files -> files },
        PREPROCESS_READS.out.bbduk_dropped.map { _meta, files -> files },
    )

    //
    // LONG READ TRACK - COMPETITIVE ALIGNMENT + PARASITE BAM
    //

    // bam_format=true; do not index or publish the competitive BAM.
    MINIMAP2_ALIGN(
        PREPROCESS_READS.out.ont_reads,
        PREPARE_REFERENCES.out.ont_index,
        true,
        '',
        false,
        false,
    )

    // The BED is passed unchanged and must contain only parasite intervals.
    SAMTOOLS_VIEW_ONT(
        MINIMAP2_ALIGN.out.bam.map { meta, bam -> [meta, bam, []] },
        [[:], [], []],
        [[:], []],
        PREPARE_INTERVALS.out.core_bed.map { bed -> [[id: 'parasite_core'], bed] }, //.first() removed since this was a val
        'bai',
    )

    // Minimap2 stats input
    def ch_ont_bam_bai = SAMTOOLS_VIEW_ONT.out.bam
        .join(SAMTOOLS_VIEW_ONT.out.bai, by: 0)
        .map { meta, bam, bai -> [meta, bam, bai] }

    def ch_ont_variants = CALL_VARIANTS_ONT(
        ch_ont_bam_bai,
        ch_queryfasta,
        ch_queryfai,
        PREPARE_INTERVALS.out.intervals,
    ).variants

    //
    // SHORT READ TRACK - ALIGNMENT + VAR CALLING
    //

    // Alignment of short reads
    def aligned_s = BWAMEM3_MEM(
        PREPROCESS_READS.out.reads_clean,
        PREPARE_REFERENCES.out.querybwamem3,
        ch_queryfasta,
        true, // sort the bam for gatk
        "bai",
    )

    // BWA-MEM3 stats input
    def ch_bm3stats_input = aligned_s.aligned
        .join(aligned_s.index, by: 0)
        .map { meta, bam, bai -> [meta, bam, bai] }

    def ch_wgs_bam_s = aligned_s.aligned.filter { meta, _bam -> isWgsSample(meta) }
    // Amplicon BAMs are reserved for a future amplicon caller (not yet wired).
    def _ch_amplicon_bam_s = aligned_s.aligned.filter { meta, _bam -> isAmpliconSample(meta) }

    def gatk_out = GATK_MOI(
        ch_wgs_bam_s,
        ch_queryfasta,
        ch_queryfai,
        PREPARE_REFERENCES.out.querydict,
        channel.value(file("${projectDir}/assets/Strains.2kb.vcf.gz", checkIfExists: true)),
        channel.value(file("${projectDir}/assets/Strains.2kb.vcf.gz.tbi", checkIfExists: true)),
        PREPARE_INTERVALS.out.core_bed,
        PREPARE_INTERVALS.out.intervals,
    )
    def varcalls_s = gatk_out.varcalls_s
    def ch_cohort_variants = PREPARE_COHORT(varcalls_s, ch_ont_variants).variants

    //
    // SUBWORKFLOW: Annotate the cohort variants
    //
    if (!params.skip_annotation) {
        ANNOTATION(
            ch_cohort_variants,
            PREPARE_REFERENCES.out.gff,
            ch_queryfasta,
            ch_queryfai,
            params.annotator,
        )
    }

    if (!params.skip_phylogeny) {
        def ch_sample_meta = ch_wgs_bam_s
            .map { meta, _bam -> meta }
            .mix(ch_ont_variants.map { meta, _vcf, _index -> meta })
            .map { meta -> tuple([meta.instrument_platform, meta.library_strategy], meta) }
        def ch_consensus_input = ch_cohort_variants
            .map { meta, bcf, csi -> tuple([meta.instrument_platform, meta.library_strategy], meta.id, bcf, csi) }
            .combine(ch_sample_meta, by: 0)
            .map { _key, cohort_id, bcf, csi, sample_meta ->
                tuple(cohort_id, tuple(sample_meta + [cohort_id: cohort_id], bcf, csi))
            }
            .groupTuple()
            .flatMap { _cohort_id, samples ->
                samples.collect { sample_meta, bcf, csi -> tuple(sample_meta + [cohort_size: samples.size()], bcf, csi) }
            }
            .combine(ch_queryfasta.map { _meta, fasta -> fasta })
            .map { sample_meta, bcf, csi, fasta ->
                tuple(sample_meta, bcf, csi, fasta, [])
            }
        PHYLOGENY(ch_consensus_input, ch_queryfai)
    }

    def ch_bcftools_stats = BCFTOOLS_STATS(
        ch_cohort_variants, // [meta, bcf, csi]
        [[:], []], // regions
        [[:], []], // targets
        [[:], []], // samples
        [[:], []], // exons
        [[:], []], // fasta
    )


/*
    varcalls = varcalls_s

    // Filter to sites where every sample has a populated AD.
    // GATK emits "." at low-coverage or filtered positions, which hmmibd-rs
    // rejects at parse time with NumericaValueEmptyInt.
    ch_hmmibd_input = BCFTOOLS_VIEW(
        varcalls,
        [],
        [],
        []
    )
    ch_versions = ch_versions.mix(BCFTOOLS_VIEW.out.versions)

    hmmibd_out = HMMIBDRS(
        ch_hmmibd_input.vcf.join(ch_hmmibd_input.index, by: 0)
    )
*/

    //
    // POST PROCESSING
    //

    // samtools stats reference: tuple val(meta2), path(fasta), path(fai)
    def statsrefs = ch_queryfasta.map { meta, fasta -> tuple(meta, fasta, ch_queryfai.val[1]) }

    def ch_mm2stats = SAMTOOLS_STATS_MM2(ch_ont_bam_bai, statsrefs)
    def ch_bm3stats = SAMTOOLS_STATS_BM3(ch_bm3stats_input, statsrefs)

    ch_multiqc_files = ch_multiqc_files.mix(
        ch_mm2stats.stats.map { _meta, files -> files },
        ch_bm3stats.stats.map { _meta, files -> files },
        ch_bcftools_stats.stats.map { _meta, files -> files },
        gatk_out.mosdepth_summary.map { _meta, files -> files },
        gatk_out.mosdepth_global.map { _meta, files -> files },
        gatk_out.insert_size_metrics.map { _meta, files -> files },
    )

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [process[process.lastIndexOf(':') + 1..-1], "  ${tool}: ${version}"]
        }
        .groupTuple(by: 0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_' + 'pathogenepidemiology_software_' + 'mqc_' + 'versions.yml',
            sort: true,
            newLine: true,
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'pathogenepidemiology'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions = ch_versions // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */
