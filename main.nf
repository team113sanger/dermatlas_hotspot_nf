#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { MAKE_TN_PAIRS; EXTRACT_HOTSPOTS; MPILEUP_HOTSPOTS; MPILEUP_VARIANT_FILTER;
          NO_HOTSPOTS_MAF; UPDATE_MAF } from "./modules/hotspot.nf"
include { MAF_TO_EXCEL } from "./modules/maf_to_excel.nf"

// Data rows of a MAF: everything but '#' comments, blank lines and the header.
def mafDataRowCount(maf) {
    def rows = maf.readLines().findAll { line -> line.trim() && !line.startsWith('#') }
    return Math.max(rows.size() - 1, 0)
}

workflow HOTSPOT_RESCUE {

    // ---- Parameter validation ------------------------------------------------------
    if (!params.subcohorts || params.subcohorts.isEmpty()) {
        error "ERROR: params.subcohorts must be defined with at least one subcohort. " +
              "Example: subcohorts = ['all': [sample_list: '/path/pairs.tsv', maf: '/path/cohort.maf']]"
    }
    // study_id prefixes every output filename; unset would silently produce "null_*".
    if (!params.study_id) {
        error "ERROR: params.study_id must be set. It is used as a prefix for all output filenames."
    }
    if (!params.bam_path) {
        error "ERROR: params.bam_path must be set to a glob matching indexed BAMs and their .bai, e.g. '/path/**bam{,.bai}'."
    }
    if (!params.reference_fasta) {
        error "ERROR: params.reference_fasta must be set (the farm22 profile sets the Dermatlas GRCh38 default)."
    }

    reference_fasta = file(params.reference_fasta, checkIfExists: true)
    reference_fai   = file("${params.reference_fasta}.fai", checkIfExists: true)
    // Optional known-hotspot list; [] tells EXTRACT_HOTSPOTS to use the recurrence filter.
    hotspots_file   = params.hotspots_file ? file(params.hotspots_file, checkIfExists: true) : []
    def hotspot_rule = params.hotspots_file ?
        "matching ${params.hotspots_file}" :
        ">= ${params.min_hotspot_samples} samples"
    log.info("Hotspots: MAF variants ${hotspot_rule}")

    // ---- Subcohorts ----------------------------------------------------------------
    // Resolved eagerly so a bad path fails before any task is submitted. An empty
    // pair list is legitimate (e.g. "related" in most cohorts) and is skipped.
    def subcohort_rows = []
    params.subcohorts.each { cohort_id, cfg ->
        if (!cfg.sample_list || !cfg.maf) {
            error "ERROR: subcohort '${cohort_id}' needs both sample_list and maf."
        }
        def pair_file = file(cfg.sample_list, checkIfExists: true)
        def pairs = pair_file.readLines()
            .collect { it.trim().split('\t') }
            .findAll { it.size() >= 2 && it[0] && it[1] }
        if (!pairs) {
            log.warn("Subcohort '${cohort_id}': no tumour-normal pairs in ${cfg.sample_list}; skipped.")
            return
        }
        def mafs = file(cfg.maf)
        mafs = (mafs instanceof List) ? mafs : (mafs.exists() ? [mafs] : [])
        if (mafs.size() != 1) {
            error "ERROR: subcohort '${cohort_id}': maf '${cfg.maf}' matched ${mafs.size()} files; exactly one is required."
        }
        def sample_ids = (pairs.collect { it[0] } + pairs.collect { it[1] }) as Set
        subcohort_rows << [
            ["cohort_id": cohort_id, "study_id": params.study_id],
            mafs[0],
            pair_file,
            sample_ids
        ]
    }
    if (!subcohort_rows) {
        error "ERROR: every subcohort was skipped - no tumour-normal pairs to process."
    }
    log.info("Processing subcohorts: ${subcohort_rows.collect { it[0].cohort_id }.join(', ')}")

    subcohorts_ch = Channel.fromList(subcohort_rows)

    // ---- BAMs ----------------------------------------------------------------------
    // sample id = filename prefix before the first dot (PD1001a.sample.dupmarked.bam ->
    // PD1001a). size: 2 drops any key that does not match exactly a BAM and its index.
    all_bams_ch = Channel.fromFilePairs(params.bam_path, size: 2, flat: true) { f -> f.name.tokenize('.').first() }
        .map { sample_id, f1, f2 ->
            def bam = [f1, f2].find { it.name.endsWith('.bam') }
            def bai = [f1, f2].find { it.name.endsWith('.bai') }
            tuple(sample_id, bam, bai)
        }
        .toList()

    // Each subcohort gets exactly the BAMs of its tumours and normals. A sample with no
    // BAM is fatal: the pileup would silently miss it and a false negative would stay
    // unrescued (or a germline call would go unflagged).
    subcohort_bams_ch = subcohorts_ch
        .combine(all_bams_ch.map { bam_list -> [bam_list] })
        .map { meta, maf, pair_file, sample_ids, bam_list ->
            def selected = bam_list.findAll { sample_ids.contains(it[0]) }
            def missing  = sample_ids - (selected.collect { it[0] } as Set)
            if (missing) {
                error "ERROR: subcohort '${meta.cohort_id}': no BAM found under ${params.bam_path} for: ${missing.sort().join(', ')}"
            }
            tuple(meta, selected.collect { it[1] }, selected.collect { it[2] })
        }

    // ---- Hotspot rescue ------------------------------------------------------------
    maf_ch = subcohorts_ch.map { meta, maf, pair_file, sample_ids -> tuple(meta, maf) }

    MAKE_TN_PAIRS(subcohorts_ch.map { meta, maf, pair_file, sample_ids -> tuple(meta, pair_file) })
    EXTRACT_HOTSPOTS(maf_ch, hotspots_file)

    hotspots = EXTRACT_HOTSPOTS.out.hotspot_maf
        .branch { meta, hotspot_maf ->
            found: mafDataRowCount(hotspot_maf) > 0
            none:  true
        }
    hotspots.none.subscribe { meta, hotspot_maf ->
        log.info("Subcohort '${meta.cohort_id}': no hotspot (${hotspot_rule}); MAF passed through unchanged.")
    }

    MPILEUP_HOTSPOTS(
        hotspots.found
            .join(subcohort_bams_ch)
            .map { meta, hotspot_maf, bams, bais -> tuple(meta, hotspot_maf, bams, bais) },
        reference_fasta,
        reference_fai
    )

    MPILEUP_VARIANT_FILTER(MPILEUP_HOTSPOTS.out.mpileup.join(MAKE_TN_PAIRS.out.tn_pairs))

    UPDATE_MAF(
        maf_ch
            .join(MPILEUP_VARIANT_FILTER.out.variant_file)
            .join(MPILEUP_HOTSPOTS.out.mpileup)
    )

    NO_HOTSPOTS_MAF(maf_ch.join(hotspots.none).map { meta, maf, hotspot_maf -> tuple(meta, maf) })

    finalised_ch = UPDATE_MAF.out.finalised_maf.mix(NO_HOTSPOTS_MAF.out.finalised_maf)

    MAF_TO_EXCEL(finalised_ch)

    emit:
    finalised_maf = finalised_ch
}

workflow {
    HOTSPOT_RESCUE()
}

workflow.onComplete {
    // Runs on both success and failure, after all processes have finished.
    // All reporting (Slack + analysis-log) is handled in one reusable call.
    Utils.reportRun(workflow, params)
}
