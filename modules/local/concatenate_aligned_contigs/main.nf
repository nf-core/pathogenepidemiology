process CONCATENATE_ALIGNED_CONTIGS {

    tag "${meta.id}"
    label 'process_single'

    container 'docker.io/library/python:3.12-bookworm'

    input:
    tuple val(meta), val(sample_ids), path(alignments), path(reference_fai)

    output:
    tuple val(meta), path("${meta.id}.concatenated.fas"), emit: alignment

    script:
    def sample_ids_json = groovy.json.JsonOutput.toJson(sample_ids)
    def sample_ids_b64 = sample_ids_json.bytes.encodeBase64().toString()
    def rename = meta.id != 'cohort' ? "mv cohort.concatenated.fas '${meta.id}.concatenated.fas'" : ''

    """
    concatenate_aligned_contigs.py \\
        --sample-ids-base64 '${sample_ids_b64}' \\
        --reference-fai '${reference_fai}'
    ${rename}
    """

    stub:
    """
    touch '${meta.id}.concatenated.fas'
    """
}
