process BASECALL {
    tag "$sample"
    label 'process_high'
    publishDir "${params.outdir}/basecall", mode: 'copy'

    input:
    tuple val(sample), path(pod5)

    output:
    tuple val(sample), path("${sample}.bam")

    script:
    def opts = []
    if (params.modified_bases) opts << "--modified-bases ${params.modified_bases}"
    if (params.basecall_extra) opts << params.basecall_extra
    """
    dorado basecaller ${params.dorado_model} ${pod5} ${opts.join(' ')} > ${sample}.bam
    """

    stub:
    """
    touch ${sample}.bam
    """
}
