#!/usr/bin/env nextflow
/*
 * crispr-sieve — WGS CRISPR indel classifier
 * Nextflow DSL2 entry point
 *
 * Usage:
 *   nextflow run workflow/main.nf \
 *     --edited_bam sample.bam \
 *     --control_bam control.bam \
 *     --target_vcf targets.vcf \
 *     --reference_fasta hg38.fa \
 *     --indel_tsv find_edited_reads_output.tsv
 *
 * Dry-run (no tools executed):
 *   nextflow run workflow/main.nf -stub
 */

nextflow.enable.dsl = 2

include { CRISPR_SIEVE } from './modules/sieve/main.nf'

// ── Parameter validation ──────────────────────────────────────────────────────

def check_required(param, name) {
    if (!param) {
        log.error "Required parameter --${name} not provided"
        System.exit(1)
    }
}

// ── Workflow ──────────────────────────────────────────────────────────────────

workflow {

    // Validate required inputs (skipped in stub mode)
    if (!workflow.stubRun) {
        check_required(params.edited_bam,      "edited_bam")
        check_required(params.control_bam,     "control_bam")
        check_required(params.target_vcf,      "target_vcf")
        check_required(params.reference_fasta, "reference_fasta")
        check_required(params.indel_tsv,       "indel_tsv")
    }

    // Build input channels
    def meta = [id: "sample"]

    ch_indel_tsv = Channel.of(
        params.indel_tsv
            ? [meta, file(params.indel_tsv)]
            : [meta, file("stub_indel.tsv")]
    )

    ch_edited_bam = Channel.of(
        params.edited_bam
            ? [meta, file(params.edited_bam), file("${params.edited_bam}.bai")]
            : [meta, file("stub_edited.bam"), file("stub_edited.bam.bai")]
    )

    ch_control_bam = Channel.of(
        params.control_bam
            ? [meta, file(params.control_bam), file("${params.control_bam}.bai")]
            : [meta, file("stub_control.bam"), file("stub_control.bam.bai")]
    )

    ch_reference = params.reference_fasta
        ? file(params.reference_fasta)
        : file("stub_ref.fa")

    ch_reference_fai = params.reference_fasta
        ? file("${params.reference_fasta}.fai")
        : file("stub_ref.fa.fai")

    ch_target_vcf = params.target_vcf
        ? file(params.target_vcf)
        : file("stub_targets.vcf")

    ch_model = file(params.sieve_model ?: "models/sieve.pkl")

    // Run sieve scoring
    CRISPR_SIEVE(
        ch_indel_tsv,
        ch_edited_bam,
        ch_control_bam,
        ch_reference,
        ch_reference_fai,
        ch_target_vcf,
        ch_model,
    )

    // Publish results
    def outdir = params.outdir ?: "results"
    CRISPR_SIEVE.out.scored_tsv
        .map { _meta, tsv -> tsv }
        .collectFile(storeDir: outdir)
}

// ── Workflow summary ──────────────────────────────────────────────────────────

workflow.onComplete {
    log.info """
    crispr-sieve pipeline complete
    ─────────────────────────────────
    Status     : ${workflow.success ? 'OK' : 'FAILED'}
    Duration   : ${workflow.duration}
    Results    : ${params.outdir}
    """.stripIndent()
}
