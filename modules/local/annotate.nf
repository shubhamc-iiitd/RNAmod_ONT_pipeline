process ANNOTATE {
    tag "$sample"
    label 'process_low'
    publishDir "${params.outdir}/annotation", mode: 'copy'

    input:
    tuple val(sample), path(bed)
    path gtf

    output:
    tuple val(sample), path("${sample}.sites.tsv"), emit: sites
    tuple val(sample), path("${sample}.genes.tsv"), emit: genes

    script:
    """
    annotate_mods.py \\
        --bedmethyl ${bed} \\
        --gtf ${gtf} \\
        --sites-out ${sample}.sites.tsv \\
        --genes-out ${sample}.genes.tsv \\
        --min-coverage ${params.min_coverage}
    """

    stub:
    """
    touch ${sample}.sites.tsv ${sample}.genes.tsv
    """
}
