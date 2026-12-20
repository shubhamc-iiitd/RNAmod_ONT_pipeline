process BAM_STATS {
    tag "$sample"
    label 'process_low'
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path("${sample}.flagstat"), emit: flagstat
    tuple val(sample), path("${sample}.stats"), emit: stats

    script:
    """
    samtools flagstat ${bam} > ${sample}.flagstat
    samtools stats ${bam} > ${sample}.stats
    """

    stub:
    """
    touch ${sample}.flagstat ${sample}.stats
    """
}
