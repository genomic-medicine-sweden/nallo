process ANNOTATE_METHYLATION_REGIONS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/99/99ae4e6605f4b9f9d3197dcc856f867fbbd1e6a334dee63957e56f908ed4599d/data'
        : 'community.wave.seqera.io/library/htslib_python:ef76279c6a229e2e'}"

    input:
    tuple val(meta), val(samples), path(values, arity: '1..*', stageAs: 'values*/*')
    tuple val(meta2), path(regions)
    tuple val(meta3), path(map)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val("${task.process}"), val('annotate_methylation_regions'), eval("annotate_methylation_regions.py --version"), emit: versions_annotate_methylation_regions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def values_args = [samples, values].transpose().collect { sample, file -> "--values ${sample}=${file}" }.join(' ')
    """
    annotate_methylation_regions.py \\
        --regions ${regions} \\
        --map ${map} \\
        ${values_args} \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.tsv
    """
}
