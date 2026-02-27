/*
 * nf-core-compatible process: CRISPR_SIEVE
 *
 * Enriches find_edited_reads.py indel TSV with XGBoost sieve scores.
 *
 * Inputs:
 *   meta         - sample metadata map (id, etc.)
 *   indel_tsv    - TSV from find_edited_reads.py
 *   edited_bam   - edited BAM/CRAM + index
 *   control_bam  - control BAM/CRAM + index
 *   reference    - reference FASTA + index
 *   target_vcf   - target sites VCF
 *   model        - trained .pkl model file
 *
 * Outputs:
 *   scored_tsv   - enriched TSV (all original cols + sieve_score + sieve_label)
 *   shap_report  - per-site SHAP values (optional)
 */

process CRISPR_SIEVE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(indel_tsv)
    tuple val(meta2), path(edited_bam), path(edited_bai)
    tuple val(meta3), path(control_bam), path(control_bai)
    path reference_fasta
    path reference_fai
    path target_vcf
    path model

    output:
    tuple val(meta), path("*.sieve.tsv"),  emit: scored_tsv
    tuple val(meta), path("*.shap.tsv"),   emit: shap_report,  optional: true
    path "versions.yml",                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def shap_flag = params.publish_shap ? "--shap ${prefix}.shap.tsv" : ""
    """
    python -m sieve score \\
        --input         ${indel_tsv} \\
        --edited-bam    ${edited_bam} \\
        --control-bam   ${control_bam} \\
        --reference     ${reference_fasta} \\
        --target-vcf    ${target_vcf} \\
        --model         ${model} \\
        --output        ${prefix}.sieve.tsv \\
        ${shap_flag}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        crispr-sieve: \$(python -c "import sieve; print(sieve.__version__)")
        xgboost: \$(python -c "import xgboost; print(xgboost.__version__)")
        pysam: \$(python -c "import pysam; print(pysam.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.sieve.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        crispr-sieve: 0.1.0
        xgboost: 2.0.0
        pysam: 0.22.0
    END_VERSIONS
    """
}
