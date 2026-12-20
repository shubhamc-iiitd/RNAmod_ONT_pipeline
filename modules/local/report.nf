process REPORT {
    tag "summary"
    label 'process_low'
    publishDir "${params.outdir}/report", mode: 'copy'

    input:
    path beds, stageAs: 'beds/*'
    path genes, stageAs: 'genes/*'
    path diffs, stageAs: 'diffs/*'

    output:
    path "summary_report.md"
    path "figures"

    script:
    """
    make_report.py \\
        --bed-dir beds \\
        --gene-dir genes \\
        --diff-dir diffs \\
        --fig-dir figures \\
        --out-md summary_report.md \\
        --top-n ${params.top_n}
    """

    stub:
    """
    mkdir -p figures
    echo "# stub report" > summary_report.md
    """
}
