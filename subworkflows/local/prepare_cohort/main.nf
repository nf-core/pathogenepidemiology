include { BCFTOOLS_MERGE } from '../../../modules/nf-core/bcftools/merge/main'
include { BCFTOOLS_PLUGINFILLTAGS } from '../../../modules/nf-core/bcftools/pluginfilltags/main'

workflow PREPARE_COHORT {
    take:
    ch_short_variants
    ch_ont_variants

    main:
    def ch_merge_input = ch_ont_variants
        .map { meta, variants, index ->
            def cohort_id = "cohort.${meta.library_strategy.toLowerCase()}.ont.deepvariant".toString()
            tuple([id: cohort_id, instrument_platform: meta.instrument_platform, library_strategy: meta.library_strategy], variants, index)
        }
        .groupTuple()
        .map { meta, variants, indexes -> tuple(meta, variants, indexes, []) }

    BCFTOOLS_MERGE(
        ch_merge_input,
        [[:], [], []],
    )

    BCFTOOLS_PLUGINFILLTAGS(
        BCFTOOLS_MERGE.out.vcf.join(BCFTOOLS_MERGE.out.index, failOnDuplicate: true, failOnMismatch: true),
        [],
        [],
        [],
    )

    def ch_variants = ch_short_variants.mix(BCFTOOLS_PLUGINFILLTAGS.out.vcf.join(BCFTOOLS_PLUGINFILLTAGS.out.index, failOnDuplicate: true, failOnMismatch: true))

    emit:
    variants = ch_variants
}
