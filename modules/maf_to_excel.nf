// Same container and script as dermatlas_somatic_qc_nf's MAF_TO_EXCEL, so the
// finalised MAF's spreadsheet matches the somatic_qc one column for column.
process MAF_TO_EXCEL {
    label 'process_tiny'
    container "gitlab-registry.internal.sanger.ac.uk/dermatlas/analysis-methods/maf:0.6.1"
    publishDir "${params.outdir}/${meta.cohort_id}", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(maf)

    output:
    tuple val(meta), path("*.xlsx"), emit: xlsx

    script:
    """
    Rscript /opt/repo/maf2xlsx.R ${maf}
    """

    stub:
    """
    touch ${maf.baseName}.xlsx
    """
}
