#!/usr/bin/env nextflow

/*
 * RNAmod-ONT
 * Modification calling for Oxford Nanopore direct-RNA sequencing.
 *
 *   POD5 (optional) -> Dorado basecall -> Dorado align -> modkit pileup
 *   -> GTF annotation -> differential modification -> Markdown report
 *
 * Run from the repository root:
 *   nextflow run main.nf -profile conda
 *   nextflow run main.nf -profile test,conda -stub-run   # wiring smoke test
 */

include { BASECALL }     from './modules/local/basecall.nf'
include { ALIGN }        from './modules/local/align.nf'
include { MODKIT_PILEUP } from './modules/local/modkit_pileup.nf'
include { ANNOTATE }     from './modules/local/annotate.nf'
include { DIFF_MODS }    from './modules/local/diff_mods.nf'
include { BAM_STATS }    from './modules/local/bam_stats.nf'
include { REPORT }       from './modules/local/report.nf'

workflow {

    if (!file(params.samplesheet).exists()) {
        error "Samplesheet not found: ${params.samplesheet}"
    }
    if (!file(params.fasta).exists()) {
        error "Reference FASTA not found: ${params.fasta}"
    }
    if (!file(params.gtf).exists()) {
        error "Reference GTF not found: ${params.gtf}"
    }

    // ------------------------------------------------------------------
    // One tuple per sample: (sample, bam, pod5, already_aligned)
    // Empty strings mean "not provided".
    // ------------------------------------------------------------------
    reads = Channel.fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def aligned = (row.aligned ?: 'false')
                .toString()
                .toLowerCase() in ['true', '1', 'yes']
            tuple(
                row.sample,
                row.bam ? file(row.bam) : '',
                row.pod5 ? file(row.pod5) : '',
                aligned
            )
        }

    // Samples with POD5 files are basecalled first.
    to_basecall = reads
        .filter { sample, bam, pod5, aligned -> pod5 }
        .map { sample, bam, pod5, aligned -> tuple(sample, pod5) }

    // Samples that already have a BAM skip basecalling.
    existing_bams = reads
        .filter { sample, bam, pod5, aligned -> bam }
        .map { sample, bam, pod5, aligned -> tuple(sample, bam, aligned) }

    basecalled = BASECALL(to_basecall)

    // Merge both routes back into one channel of BAMs.
    all_bams = existing_bams.mix(
        basecalled.map { sample, bam -> tuple(sample, bam, false) }
    )

    aligned = ALIGN(all_bams, file(params.fasta))

    mods = MODKIT_PILEUP(aligned, file(params.fasta))

    annotated = ANNOTATE(mods, file(params.gtf))

    // QC runs as a side branch; its outputs are published, not consumed.
    BAM_STATS(aligned)

    // ------------------------------------------------------------------
    // Differential modification, one job per row of comparisons.csv.
    // The two joins attach the case and control bedMethyl file to each row.
    // ------------------------------------------------------------------
    if (params.comparisons && file(params.comparisons).exists()) {
        comparisons = Channel.fromPath(params.comparisons)
            .splitCsv(header: true)
            .map { row -> tuple(row.case, row.control, row.name) }

        diff_input = comparisons
            .join(mods.map { sample, bed -> tuple(sample, bed) })
            .map { caseSample, controlSample, name, caseBed ->
                tuple(controlSample, caseSample, name, caseBed)
            }
            .join(mods.map { sample, bed -> tuple(sample, bed) })
            .map { controlSample, caseSample, name, caseBed, controlBed ->
                tuple(name, caseSample, controlSample, caseBed, controlBed)
            }

        diff_tsvs = DIFF_MODS(diff_input).tsv
            .map { name, tsv -> tsv }
            .collect()
    } else {
        log.warn 'No comparisons file found - skipping differential modification'
        diff_tsvs = Channel.of(file("${projectDir}/assets/empty.tsv"))
    }

    // ------------------------------------------------------------------
    // Aggregate everything into one report.
    // ------------------------------------------------------------------
    REPORT(
        mods.map { sample, bed -> bed }.collect(),
        annotated.genes.map { sample, genes -> genes }.collect(),
        diff_tsvs
    )
}
