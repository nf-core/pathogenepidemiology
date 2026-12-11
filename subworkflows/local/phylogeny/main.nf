nextflow.enable.dsl = 2

include { BCFTOOLS_CONSENSUS } from '../../../modules/nf-core/bcftools/consensus/main'
include { MAFFT_ALIGN } from '../../../modules/nf-core/mafft/align/main'
include { IQTREE } from '../../../modules/nf-core/iqtree/main'
include { SPLIT_CONSENSUS_CONTIGS } from '../../../modules/local/split_consensus_contigs/main'
include { CONCATENATE_ALIGNED_CONTIGS } from '../../../modules/local/concatenate_aligned_contigs/main'

workflow PHYLOGENY {
    take:
    ch_consensus_input
    ch_reference_fai

    main:

    consensus_s = BCFTOOLS_CONSENSUS(ch_consensus_input).fasta

    ch_consensus_cohort = consensus_s
        .map { meta, fasta -> tuple(groupKey(meta.cohort_id, meta.cohort_size), meta.id, fasta) }
        .groupTuple()
        .map { cohort_key, ids, fastas ->
            def sorted_samples = [ids, fastas].transpose().sort { a, b -> a[0] <=> b[0] }
            tuple(
                [id: cohort_key.getGroupTarget()],
                sorted_samples.collect { sample -> sample[0] },
                sorted_samples.collect { sample -> sample[1] },
            )
        }

    ch_reference_fai_path = ch_reference_fai
        .map { _meta, fai -> fai }
        .first()

    split_s = SPLIT_CONSENSUS_CONTIGS(
        ch_consensus_cohort.combine(ch_reference_fai_path)
    )

    ch_contig_alignments = split_s.contigs.flatMap { cohort_meta, files ->
        files
            .sort { a, b -> a.name <=> b.name }
            .collect { fasta ->
                tuple([id: fasta.baseName, cohort_id: cohort_meta.id, cohort_key: groupKey(cohort_meta.id, files.size())], fasta)
            }
    }

    mafft_s = MAFFT_ALIGN(
        ch_contig_alignments,
        [[:], []],
        [[:], []],
        [[:], []],
        [[:], []],
        [[:], []],
        false,
    ).fas

    ch_sample_ids = ch_consensus_cohort.map { meta, sample_ids, _fastas -> tuple(meta.id, meta, sample_ids) }

    ch_aligned_contigs = mafft_s
        .map { meta, alignment -> tuple(meta.cohort_key, alignment) }
        .groupTuple()
        .map { cohort_key, alignments -> tuple(cohort_key.getGroupTarget(), alignments) }

    concatenate_input = ch_sample_ids
        .join(ch_aligned_contigs)
        .combine(ch_reference_fai_path)
        .map { _cohort_id, meta, sample_ids, alignments, reference_fai ->
            tuple(meta, sample_ids, alignments, reference_fai)
        }

    concatenate_s = CONCATENATE_ALIGNED_CONTIGS(concatenate_input)

    ch_iqtree_input = ch_sample_ids
        .join(concatenate_s.alignment.map { meta, alignment -> tuple(meta.id, alignment) })
        .filter { cohort_id, _meta, sample_ids, _alignment ->
            if (sample_ids.size() < 3) {
                log.info("Skipping IQ-TREE for ${cohort_id}: phylogenetic inference requires at least 3 samples; found ${sample_ids.size()}.")
                return false
            }
            true
        }
        .map { _cohort_id, meta, _sample_ids, alignment ->
            tuple(meta, alignment, [])
        }

    iqtree_s = IQTREE(
        ch_iqtree_input,
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
    ).phylogeny

    emit:
    phylogeny = iqtree_s
}
