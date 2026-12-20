process ALIGN {
    tag "$sample"
    label 'process_medium'
    publishDir "${params.outdir}/aligned", mode: 'copy'

    input:
    tuple val(sample), path(bam), val(already_aligned)
    path fasta

    output:
    tuple val(sample), path("${sample}.sorted.bam")

    script:
    def align = already_aligned
        ? "samtools sort -@ ${task.cpus} -o ${sample}.sorted.bam ${bam}"
        : "dorado aligner ${fasta} ${bam} ${params.align_extra} " +
          "| samtools sort -@ ${task.cpus} -o ${sample}.sorted.bam -"
    """
    ${align}
    samtools index ${sample}.sorted.bam
    """

    stub:
    """
    touch ${sample}.sorted.bam
    """
}
