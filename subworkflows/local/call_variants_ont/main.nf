include { DEEPVARIANT_RUNDEEPVARIANT } from '../../../modules/nf-core/deepvariant/rundeepvariant/main'
include { BCFTOOLS_CONCAT as BCFTOOLS_CONCAT_ONT } from '../../../modules/nf-core/bcftools/concat/main'

workflow CALL_VARIANTS_ONT {
    take:
    ch_bam_bai
    ch_queryfasta
    ch_queryfai
    ch_intervals

    main:
    def ch_samples_wgs = ch_bam_bai.filter { meta, _bam, _bai ->
        meta.library_strategy == 'WGS'
    }
    def ch_interval_count = ch_intervals.count()
    def ch_input = ch_samples_wgs
        .combine(ch_intervals)
        .map { meta, bam, bai, interval_meta, bed ->
            tuple(meta + [chr: interval_meta.id], bam, bai, bed)
        }

    DEEPVARIANT_RUNDEEPVARIANT(ch_input, ch_queryfasta, ch_queryfai, [[:], []], [[:], []])
    def ch_calls = DEEPVARIANT_RUNDEEPVARIANT.out.vcf.join(
        DEEPVARIANT_RUNDEEPVARIANT.out.vcf_index,
        failOnDuplicate: true,
        failOnMismatch: true,
    )
    def ch_gather = ch_calls
        .combine(ch_interval_count)
        .map { meta, vcf, index, count ->
            tuple(groupKey(meta - [chr: meta.chr], count), vcf, index)
        }
        .groupTuple()
        .map { key, vcfs, indexes -> tuple(key.getGroupTarget(), vcfs, indexes) }
    BCFTOOLS_CONCAT_ONT(ch_gather)
    def ch_variants = BCFTOOLS_CONCAT_ONT.out.vcf.join(
        BCFTOOLS_CONCAT_ONT.out.index,
        failOnDuplicate: true,
        failOnMismatch: true,
    )

    emit:
    variants = ch_variants
}
