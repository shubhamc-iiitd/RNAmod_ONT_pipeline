process MODKIT_PILEUP {
    tag "$sample"
    label 'process_medium'
    publishDir "${params.outdir}/modkit", mode: 'copy'

    input:
    tuple val(sample), path(bam)
    path fasta

    output:
    tuple val(sample), path("${sample}.bedmethyl")

    script:
    """
    samtools faidx ${fasta}
    samtools index ${bam}
    modkit pileup ${bam} ${sample}.bedmethyl \\
        --ref ${fasta} \\
        --threads ${task.cpus} \\
        ${params.modkit_opts}
    """

    stub:
    """
    touch ${sample}.bedmethyl
    """
}
