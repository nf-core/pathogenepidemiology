include { BCFTOOLS_MERGE } from '../../../modules/nf-core/bcftools/merge/main'
include { BCFTOOLS_PLUGINFILLTAGS } from '../../../modules/nf-core/bcftools/pluginfilltags/main'

workflow PREPARE_COHORT {
    take:
    ch_short_variants
    ch_ont_variants

    main:
    def ch_merge_input = ch_ont_variants
        .map { meta, variants, index ->
            tuple([id: "${meta.instrument_platform}_${meta.library_strategy}", instrument_platform: meta.instrument_platform, library_strategy: meta.library_strategy], variants, index)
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
