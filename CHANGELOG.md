# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Keywords

As of version 0.1.0 the following *keywords* are used at the start of each
changelog entry to indicate the impact of the change:

- **REPRODUCIBILITY** - a change to the pipeline's scientific processing that
  may cause the same input data to produce different scientific outputs or
  results, including changes to algorithms, tolerances, randomisation,
  scientific functionality, or output formats.
- **ROBUSTNESS** - a fix or improvement to the pipeline's scientific
  functionality that improves correctness, reliability, or the range of inputs
  that can be processed, without intentionally changing the scientific results
  of an equivalent successful analysis.
- **INTEGRATION** - a change to how the pipeline integrates with other systems
  or infrastructure, without changing its scientific processing or results.

## [0.3.0] - 2026-12-09
### Changed
- **REPRODUCIBILITY** - stricter germline filtering in `mpileup_variant_filter`:
  `alt_normal_reads` default raised from 3 to 8 (`--alt_normal_reads`) and
  `germline_tn_pairs` default raised from 8 to 20 (`--germline_tn_pairs`).

## [0.2.0] - 2026-12-09
### Added
- **REPRODUCIBILITY** - `hotspots_file` param: a TSV of known hotspot variants passed to
  `extract_hotspot_mutations --hotspots`, replacing the recurrence (`min_hotspot_samples`)
  filter. The `farm22` profile defaults it to the Dermatlas+ cancer hotspots list
  (`cancerhotspots_metadata.GRCh38.v2.megaderm_recurrent.tsv`); outside farm22 it defaults to
  `null`. Set `hotspots_file = null` for the old behaviour.

### Changed
- **REPRODUCIBILITY** - `germline_tn_pairs` default raised from 3 to 8
  (`mpileup_variant_filter --germline_tn_pairs`).
- **REPRODUCIBILITY** - `hotspot_container` bumped from `fur_hotspot_mutations:1.0.3` to `1.1.0`.

## [0.1.1] - 2026-12-03
### Changed
- **INTEGRATION** - website logging now on by default (`_DEFAULT_WEBSITE_LOGGING="true"`
  in `assets/run_hotspot.sh`): `hotspot_pipe` runs are recorded in the Dermatlas
  analysis log, with work-directory usage. Opt out per run with
  `export DERMATLAS_WEBSITE_LOGGING=false`. Launcher `REVISION` set to `0.1.1`.

## [0.1.0] - 2026-12-03
### Added
- **REPRODUCIBILITY** - initial pipeline: per-subcohort hotspot extraction, mpileup,
  variant filtering and MAF update with `fur_hotspot_mutations` 1.0.3, using the tool's
  default thresholds; finalised MAFs converted to Excel with the somatic_qc `maf:0.6.1`
  container. `fur_hotspot_mutations` runs from the internal GitLab-registry image, which
  carries samtools 1.14 (the quay.io image lacks it); `MPILEUP_HOTSPOTS` fails early with a
  clear error if samtools is missing.
- **INTEGRATION** - per-process LSF resource requests in the `farm22` profile;
  `MPILEUP_HOTSPOTS` retries on the `long` queue after a run-limit kill, other steps scale
  memory and time with `task.attempt`. Launcher submits under the `team113` group.
- **INTEGRATION** - `assets/run_hotspot.sh` launcher and `assets/hotspot.config`, built
  from `dermatlas_rnafusions_nf` 0.4.15's launcher; `lib/Utils.groovy` and
  `.github/workflows/publish-assets.yml` copied from it unchanged. Slug `hotspot_pipe`.
  Website logging defaults to `false` until the analysis-log service has a slot for
  `hotspot_pipe`.
