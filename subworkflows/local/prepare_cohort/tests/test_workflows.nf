include { PREPARE_COHORT } from '../main'

// Test-only helper: compress, convert and index the VCF records written by the
// nf-test test blocks. Kept in the test tree so no binary fixtures are stored
// in the repository.
process GENERATE_ONT_FIXTURES {
    tag 'fixtures'
    label 'process_low'

    conda "${projectDir}/modules/nf-core/bcftools/view/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/91/914b9b38bbfa22c458ceee6c578fd3d70ee1bffc33d3a064b0663ed4944e7872/data'
        : 'community.wave.seqera.io/library/bcftools_htslib:1.25--130aa7603bf3bf5c'}"

    input:
    path short_vcf
    path ont_a_vcf
    path ont_b_vcf

    output:
    tuple path('short.bcf'), path('short.bcf.csi'), emit: short
    tuple path('ont-a.vcf.gz'), path('ont-a.vcf.gz.tbi'), emit: ont_a
    tuple path('ont-b.vcf.gz'), path('ont-b.vcf.gz.tbi'), emit: ont_b

    script:
    """
    bcftools view --no-version -Ob -W -o short.bcf ${short_vcf}
    bcftools view --no-version -Oz -W=tbi -o ont-a.vcf.gz ${ont_a_vcf}
    bcftools view --no-version -Oz -W=tbi -o ont-b.vcf.gz ${ont_b_vcf}
    """
}

workflow PREPARE_COHORT_MIXED {
    take:
    short_vcf
    ont_a_vcf
    ont_b_vcf

    main:
    GENERATE_ONT_FIXTURES(short_vcf, ont_a_vcf, ont_b_vcf)

    def ch_short = channel.of(
            [id: 'ILLUMINA_WGS', instrument_platform: 'ILLUMINA', library_strategy: 'WGS'],
            [id: 'DNBSEQ_WGS', instrument_platform: 'DNBSEQ', library_strategy: 'WGS'],
        )
        .combine(GENERATE_ONT_FIXTURES.out.short)
        .map { meta, bcf, csi -> tuple(meta, bcf, csi) }

    def ch_ont = GENERATE_ONT_FIXTURES.out.ont_a
        .map { vcf, tbi ->
            tuple([id: 'ont-A', instrument_platform: 'OXFORD_NANOPORE', library_strategy: 'WGS'], vcf, tbi)
        }
        .mix(
            GENERATE_ONT_FIXTURES.out.ont_b.map { vcf, tbi ->
                tuple([id: 'ont.B', instrument_platform: 'OXFORD_NANOPORE', library_strategy: 'WGS'], vcf, tbi)
            }
        )

    PREPARE_COHORT(ch_short, ch_ont)

    emit:
    variants = PREPARE_COHORT.out.variants
}

workflow PREPARE_COHORT_SHORT_ONLY {
    take:
    short_vcf
    ont_a_vcf
    ont_b_vcf

    main:
    GENERATE_ONT_FIXTURES(short_vcf, ont_a_vcf, ont_b_vcf)

    def ch_short = GENERATE_ONT_FIXTURES.out.short.map { row -> tuple([id: 'cohort'], row[0], row[1]) }
    PREPARE_COHORT(ch_short, channel.empty())

    emit:
    variants = PREPARE_COHORT.out.variants
}
