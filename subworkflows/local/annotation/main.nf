include { BCFTOOLS_CSQ } from '../../../modules/nf-core/bcftools/csq/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_VCF } from '../../../modules/nf-core/bcftools/view/main'
include { FASTVEP_ANNOTATE } from '../../../modules/nf-core/fastvep/annotate/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_BCF } from '../../../modules/nf-core/bcftools/view/main'

workflow ANNOTATION {
    take:
    ch_variants
    ch_gff
    ch_fasta
    ch_fai
    annotator

    main:
    def gff = ch_gff.first()
    def fasta = ch_fasta.first()
    def fai = ch_fai.first()
    def ch_bcf
    def ch_index

    if (annotator == 'fastvep') {
        BCFTOOLS_VIEW_VCF(ch_variants, [], [], [])
        def ch_vcf = BCFTOOLS_VIEW_VCF.out.vcf.map { meta, vcf -> tuple(meta, vcf, []) }
        def fasta_fai = fasta.combine(fai).first().map { meta, fasta_path, _fai_meta, fai_path -> tuple(meta, fasta_path, fai_path) }

        FASTVEP_ANNOTATE(
            ch_vcf,
            gff,
            fasta_fai,
            [],
            [[:], []],
            'vcf',
        )

        BCFTOOLS_VIEW_BCF(FASTVEP_ANNOTATE.out.vcf.map { meta, vcf -> tuple(meta, vcf, []) }, [], [], [])
        ch_bcf = BCFTOOLS_VIEW_BCF.out.vcf
        ch_index = BCFTOOLS_VIEW_BCF.out.index
    }
    else {
        BCFTOOLS_CSQ(ch_variants.map { meta, bcf, _csi -> tuple(meta, bcf) }, fasta, fai, gff)
        ch_bcf = BCFTOOLS_CSQ.out.vcf
        ch_index = BCFTOOLS_CSQ.out.index
    }
    ch_annotated = ch_bcf.join(ch_index, failOnMismatch: true, failOnDuplicate: true)

    emit:
    annotated_bcf = ch_annotated
}
