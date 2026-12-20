process DIFF_MODS {
    tag "$name"
    label 'process_low'
    publishDir "${params.outdir}/differential", mode: 'copy'

    input:
    tuple val(name), val(case_sample), val(control_sample), path(case_bed), path(control_bed)

    output:
    tuple val(name), path("${name}.tsv"), emit: tsv

    script:
    """
    diff_mods.py \\
        --case-bed ${case_bed} \\
        --control-bed ${control_bed} \\
        --case-label ${case_sample} \\
        --control-label ${control_sample} \\
        --min-coverage ${params.diff_min_coverage} \\
        --min-mod-count ${params.diff_min_mod} \\
        --min-delta ${params.diff_min_delta} \\
        --fdr ${params.fdr} \\
        --out ${name}.tsv
    """

    stub:
    """
    touch ${name}.tsv
    """
}
