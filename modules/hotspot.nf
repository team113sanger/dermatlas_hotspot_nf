// Wrappers around the fur_hotspot_mutations CLI
// (https://github.com/team113sanger/project_fur_felis_catus_hotspot_analysis).
// One task per subcohort; meta carries cohort_id and study_id.

process MAKE_TN_PAIRS {
    // dermanager pair lists are headerless tumour<TAB>normal; the tool requires a
    // TUMOUR<TAB>NORMAL header.
    label 'process_tiny'
    container params.hotspot_container

    input:
    tuple val(meta), path(sample_list)

    output:
    tuple val(meta), path("${meta.study_id}_${meta.cohort_id}.tn_pairs.tsv"), emit: tn_pairs

    script:
    def out = "${meta.study_id}_${meta.cohort_id}.tn_pairs.tsv"
    """
    printf 'TUMOUR\\tNORMAL\\n' > ${out}
    awk -F '\\t' 'NF >= 2 && \$1 != "" && \$2 != "" { print \$1 "\\t" \$2 }' ${sample_list} >> ${out}
    """

    stub:
    """
    printf 'TUMOUR\\tNORMAL\\n' > ${meta.study_id}_${meta.cohort_id}.tn_pairs.tsv
    """
}

process EXTRACT_HOTSPOTS {
    label 'process_tiny'
    container params.hotspot_container
    publishDir "${params.outdir}/${meta.cohort_id}", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(maf)
    // Known-hotspot list, or [] to use the recurrence filter.
    path(hotspots_file)

    output:
    tuple val(meta), path("${meta.study_id}_${meta.cohort_id}.hotspots.maf"), emit: hotspot_maf

    script:
    def selection = hotspots_file ? "--hotspots ${hotspots_file}" : "-m ${params.min_hotspot_samples}"
    """
    fur_hotspot_mutations extract_hotspot_mutations \\
        -i ${maf} \\
        ${selection} \\
        -o ${meta.study_id}_${meta.cohort_id}.hotspots.maf
    """

    stub:
    def selection = hotspots_file ? "--hotspots ${hotspots_file}" : "-m ${params.min_hotspot_samples}"
    """
    # extract_hotspot_mutations ${selection}
    head -n 1 ${maf} > ${meta.study_id}_${meta.cohort_id}.hotspots.maf
    tail -n +2 ${maf} | head -n 1 >> ${meta.study_id}_${meta.cohort_id}.hotspots.maf
    """
}

process MPILEUP_HOTSPOTS {
    // Pileup of every hotspot locus in every tumour and normal BAM of the subcohort.
    // The tool writes its table to stdout and its log to stderr.
    label 'process_low'
    container params.hotspot_container
    publishDir "${params.outdir}/${meta.cohort_id}", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(hotspot_maf), path(bams), path(bais)
    path(reference_fasta)
    path(reference_fai)

    output:
    tuple val(meta), path("${meta.study_id}_${meta.cohort_id}.mpileup.tsv"), emit: mpileup

    script:
    """
    # The tool calls samtools via subprocess and reports a missing binary only as a
    # python traceback; say plainly which container lacks it.
    if ! command -v samtools >/dev/null 2>&1; then
        echo "ERROR: samtools not on PATH in container ${task.container}; set params.hotspot_container to an image that has it." >&2
        exit 127
    fi

    ls -1 *.bam > bam_list.txt
    echo "${hotspot_maf}" > maf_list.txt

    fur_hotspot_mutations check_mpileup_samples_from_maf \\
        bam_list.txt \\
        maf_list.txt \\
        ${reference_fasta} \\
        ${params.map_quality} \\
        ${params.base_quality} \\
        > ${meta.study_id}_${meta.cohort_id}.mpileup.tsv
    """

    stub:
    """
    touch ${meta.study_id}_${meta.cohort_id}.mpileup.tsv
    """
}

process MPILEUP_VARIANT_FILTER {
    // Decides, per hotspot and pair, which calls to add (false negatives), remove
    // (false positives) or reclassify as germline.
    label 'process_tiny'
    container params.hotspot_container
    publishDir "${params.outdir}/${meta.cohort_id}", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(mpileup), path(tn_pairs)

    output:
    tuple val(meta), path("${meta.study_id}_${meta.cohort_id}.variants_to_update.tsv"), emit: variant_file

    script:
    """
    fur_hotspot_mutations mpileup_variant_filter \\
        --mpileup_file ${mpileup} \\
        --tn_pairs_file ${tn_pairs} \\
        --variant_file ${meta.study_id}_${meta.cohort_id}.variants_to_update.tsv \\
        --vaf ${params.vaf} \\
        --alt_tumour_reads ${params.alt_tumour_reads} \\
        --alt_normal_reads ${params.alt_normal_reads} \\
        --germline_tn_pairs ${params.germline_tn_pairs}
    """

    stub:
    """
    touch ${meta.study_id}_${meta.cohort_id}.variants_to_update.tsv
    """
}

process NO_HOTSPOTS_MAF {
    // A subcohort with no recurrent locus has nothing to rescue or remove: its
    // finalised MAF is the input MAF, published under the same name so downstream
    // consumers need no special case.
    label 'process_tiny'
    container params.hotspot_container
    publishDir "${params.outdir}/${meta.cohort_id}", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(maf)

    output:
    tuple val(meta), path("${meta.study_id}_${meta.cohort_id}.finalised.maf"), emit: finalised_maf

    script:
    """
    cp ${maf} ${meta.study_id}_${meta.cohort_id}.finalised.maf
    """
}

process UPDATE_MAF {
    label 'process_tiny'
    container params.hotspot_container
    publishDir "${params.outdir}/${meta.cohort_id}", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(maf), path(variant_file), path(mpileup)

    output:
    tuple val(meta), path("${meta.study_id}_${meta.cohort_id}.finalised.maf"), emit: finalised_maf

    script:
    """
    fur_hotspot_mutations update_maf_variants \\
        --input_maf ${maf} \\
        --variant_file ${variant_file} \\
        --mpileup_file ${mpileup} \\
        --output_maf ${meta.study_id}_${meta.cohort_id}.finalised.maf
    """

    stub:
    """
    cp ${maf} ${meta.study_id}_${meta.cohort_id}.finalised.maf
    """
}
