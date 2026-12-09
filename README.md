# dermatlas_hotspot_nf

## Introduction

Nextflow wrapper around [`fur_hotspot_mutations`](https://github.com/team113sanger/project_fur_felis_catus_hotspot_analysis)
for Dermatlas cohorts. It re-checks recurrent ("hotspot") somatic mutations in every tumour-normal pair of a
subcohort against the BAMs, then:

- **rescues false negatives** - adds a hotspot call to a tumour where the pileup supports it (VAF > 1%,
  more than 5 ALT reads in the tumour, fewer than 3 in the normal) but CaVEMan/Pindel missed it;
- **removes false positives** - drops a called hotspot whose pileup fails those criteria;
- **reclassifies germline** - removes a variant flagged as a false negative in more than 3 pairs.

It runs after [`dermatlas_somatic_qc_nf`](https://github.com/team113sanger/dermatlas_somatic_qc_nf) and
reads that pipeline's matched-pair MAFs.

## Pipeline summary

Per subcohort:

1. `MAKE_TN_PAIRS` - adds the `TUMOUR`/`NORMAL` header the tool expects to the dermanager pair list.
2. `EXTRACT_HOTSPOTS` - MAF variants matching the known-hotspot list `hotspots_file` (farm22 default:
   the Dermatlas cancer hotspots list); with `hotspots_file = null`, loci mutated in at least
   `min_hotspot_samples` (default 2) tumours.
3. `MPILEUP_HOTSPOTS` - `samtools mpileup` of each hotspot locus in every tumour and normal BAM.
4. `MPILEUP_VARIANT_FILTER` - decides which calls to add, remove or reclassify.
5. `UPDATE_MAF` - applies those decisions to the somatic_qc MAF -> `<study>_<subcohort>.finalised.maf`.
6. `MAF_TO_EXCEL` - the same spreadsheet somatic_qc produces, for the finalised MAF.

A subcohort with no hotspot has its MAF passed through unchanged (`NO_HOTSPOTS_MAF`), so every subcohort
always has a `finalised.maf`. A subcohort with an empty pair list (often `related`) is skipped with a warning.

## Inputs

### Cohort-dependent variables

Set in [`assets/hotspot.config`](assets/hotspot.config) from the project `source_me.sh`:

| Param | Source | Meaning |
| --- | --- | --- |
| `study_id` | `STUDY` | prefix of every output filename |
| `bam_path` | `BAMS_DIR` | `${BAMS_DIR}/**bam{,.bai}`; sample id = filename prefix before the first dot |
| `outdir` | `ANALYSIS_DIR` | `${ANALYSIS_DIR}/hotspot_rescue/<subcohort>/` |
| `somatic_release_version` | - | the somatic_qc `release_version` to read (default `version1`) |
| `subcohorts` | `DNA_PAIR_LIST_*_MATCHED`, `ANALYSIS_DIR` | per subcohort: the matched pair list and the somatic_qc MAF glob (`keep_vaf_size_filt_matched_caveman_pindel_*.maf`, must match exactly one file) |

Only matched pairs are used: the method needs the normal. Every sample in a pair list must have a BAM; a
missing one fails the run before any task is submitted.

### Cohort-independent variables

Set in [`nextflow.config`](nextflow.config). Changing any threshold is a **REPRODUCIBILITY** change.

| Param | Default | Tool option |
| --- | --- | --- |
| `reference_fasta` | Dermatlas GRCh38 (farm22 profile); needs a `.fai` beside it | `check_mpileup_samples_from_maf` |
| `hotspots_file` | Dermatlas+ `cancerhotspots_metadata.GRCh38.v2.megaderm_recurrent.tsv` (farm22 profile); `null` otherwise | `extract_hotspot_mutations --hotspots`; columns `Chromosome`, `Start_Position`, `Reference_Allele`, `Tumor_Seq_Allele2` (optional `End_Position`). Replaces the `-m` filter |
| `min_hotspot_samples` | 2 | `extract_hotspot_mutations -m`; only used when `hotspots_file` is `null` |
| `map_quality` / `base_quality` | 20 / 20 | `check_mpileup_samples_from_maf` |
| `vaf` | 1 (%) | `mpileup_variant_filter --vaf` |
| `alt_tumour_reads` | 5 | `mpileup_variant_filter --alt_tumour_reads` |
| `alt_normal_reads` | 8 | `mpileup_variant_filter --alt_normal_reads` |
| `germline_tn_pairs` | 20 | `mpileup_variant_filter --germline_tn_pairs` |
| `hotspot_container` | `gitlab-registry.internal.sanger.ac.uk/dermatlas/fur/fur_hotspot_mutations:1.1.0` (needs samtools; the quay.io image lacks it) | - |

For a non-human cohort (e.g. FUR, *Felis catus*), override `reference_fasta` in the cohort's
`hotspot.config`, and set `hotspots_file = null` (the default list is human GRCh38).

## Usage

Whether launched via the integrated website or manually, the pipeline is submitted the same way:
`run_hotspot.sh` is piped into `bsub` as the job script.

```bash
bsub -o "<stdout_log>" -e "<stderr_log>" \
     -g "<lsf_job_group>" -J "<job_name>" \
     < <dir>/run_hotspot.sh
```

Queue, resource group and memory come from the `#BSUB` directives inside the wrapper. It sources
`./source_me.sh` relative to the directory it was started from.

### Without the website

Clone the repo and supply what the website otherwise provisions. With reporting opted out, these ten exports
are the whole contract - either in your own `source_me.sh` (point `SOURCE_ME` at it) or uncommented in the
wrapper's **MANUAL ENVIRONMENT OVERRIDES** block with `SOURCE_ME="none"`:

```bash
export PROJECT_DIR="/lustre/.../6740_3016_MY_COHORT_WES"
export COMMANDS_DIR="${PROJECT_DIR}/commands"
export ANALYSIS_DIR="${PROJECT_DIR}/analysis"   # somatic_qc MAFs are read from here
export BAMS_DIR="${PROJECT_DIR}/bams"
export STUDY="6740"     # prefixes output filenames, and the run id
export PROJECT="3016"   # part of the run id
export DNA_PAIR_LIST_ANALYSED_MATCHED="${PROJECT_DIR}/metadata/analysed_matched_pairs.tsv"
export DNA_PAIR_LIST_ONE_TUMOUR_PER_PATIENT_MATCHED="${PROJECT_DIR}/metadata/one_tumour_per_patient_matched_pairs.tsv"
export DNA_PAIR_LIST_INDEPENDENT_TUMOURS_MATCHED="${PROJECT_DIR}/metadata/independent_tumours_matched_pairs.tsv"
export DNA_PAIR_LIST_RELATED_TUMOURS_MATCHED="${PROJECT_DIR}/metadata/related_tumours_matched_pairs.tsv"
```

Then, in the wrapper, set `DERMATLAS_WEBSITE_LOGGING` and `DERMATLAS_SLACK_NOTIFICATIONS` to `"false"` under
**OPT-IN REPORTING**, and point `CONFIG` at your `hotspot.config` and `REVISION` at a release tag under
**RUN CONFIGURATION**. `REVISION` is fetched from GitHub, so your clone supplies the wrapper and config, not
the pipeline code.

### Toggles

| Variable | Default | Effect when `false` |
| --- | --- | --- |
| `DERMATLAS_WEBSITE_LOGGING` | `true` | no analysis-log record is written to the Dermatlas website |
| `DERMATLAS_SLACK_NOTIFICATIONS` | `true` | no Slack message on completion or failed launch |
| `DERMATLAS_CLEANUP_WORK_DIR` | `true` | this run's work directory is kept instead of deleted |

Work-directory cleanup only ever happens after a **successful** run; a failed one always keeps its work
directory, and so does one stopped by `bkill` or an LSF limit - `DERMATLAS_CLEANUP_WORK_DIR` is not consulted
unless the run succeeded. Cleanup relies on `params.publish_dir_mode = 'copy'`, and only ever removes the `work/` directory
the wrapper itself created.

None are required. Each is resolved from the environment, most specific first - a shell export beats
`source_me.sh`, which beats the default under **OPT-IN REPORTING** - so a single run can opt out without
editing anything:

```bash
export DERMATLAS_CLEANUP_WORK_DIR=false
bsub -o run.out -e run.err -J "hotspot-<cohort>" < run_hotspot.sh
```

`true/false`, `yes/no`, `on/off` and `1/0` are all accepted in any case; anything else fails the launch
immediately rather than part-way through.

### Reclaiming disk space

`work/` and `tmp/` are the bulk of a cohort's disk and inode use, and are usually deleted by a separate clean-up
script you run yourself rather than by the wrapper. So the wrapper leaves three dot-files in
`${PROJECT_DIR}/<pipeline_slug>/` that let such a script tell a live run from a finished one - **including a run
started by a different user, with no LSF tools involved**.

<details>
<summary><strong>The artefacts, and how to delete safely around them</strong></summary>

| Artefact | Meaning |
| --- | --- |
| `.lock` | created once and **never removed**. Its presence says only that this directory uses the scheme. It never means a run is live. |
| `.completed_successfully` | the last run finished successfully |
| `.completed_with_error` | the last run reached a conclusion and failed - `bkill` and LSF limit kills included |

Liveness is not a file. It is an exclusive `flock` held on `.lock` for as long as the wrapper owns the directory,
and the kernel releases it when the process dies by any means, including `kill -9` and a node crash. So there is
never a stale lock to clear - and `.lock` must never be deleted, because unlinking it lets the next run lock a
fresh inode and exclude nobody.

Both sentinels are cleared when a run starts and exactly one is written when it ends, so their absence is a
truthful "no verdict for what is on disk right now".

A second submission of a cohort while one is already running fails immediately with exit 75, naming the holder.
That is deliberate: both runs would otherwise share one `work/`, and the first to finish would delete it under
the second.

#### Reading the state

| State | `flock -n` | `.completed_successfully` | `.completed_with_error` |
| --- | --- | --- | --- |
| running now | busy | - | - |
| succeeded | free | yes | - |
| failed, incl. `bkill`ed | free | - | yes |
| died mid-run (`kill -9`, node crash) | free | - | - |

`flock -n <file> <command>` takes the lock, runs the command, and releases it - or, if something else already
holds the lock, runs nothing at all and exits with the code given to `-E`. So a check and a deletion are the same
one-liner with a different command on the end:

```bash
p="${PROJECT_DIR}/hotspot_pipe"

# 1. Is a run using this directory? `true` does nothing, so this only reports.
if flock -n -E 75 "$p/.lock" true; then
    echo "free - nothing is using $p"
else
    echo "RUNNING - held by:"; cat "$p/.lock"
fi

# 2. Move the work directory, but only if nothing is using it. The lock is held
#    for as long as the mv takes, so a run cannot start underneath it.
flock -n -E 75 "$p/.lock" mv "$p/work" /path/to/to_delete/
echo $?   # 0 = moved.  75 = a run owns it, and nothing was touched.
```

Testing the lock needs only **read** permission on `.lock`, so this works against another user's running
pipeline. Moving their `work/` afterwards still needs write permission on their pipeline directory.

#### Writing the clean-up statement

Take the lock across both the decision and the move, never test-then-move, and require `.lock` to exist first:
on a directory that pre-dates this scheme `flock` would create one and report a live run as idle.

```bash
cd "${PROJECT_DIR}/.."
mkdir -p to_delete

find . -type d \( -name '*_pipe' -o -name '*_pipeline' \) -print0 |
while IFS= read -r -d '' p; do
    [[ -e "$p/.lock" ]] || { echo "SKIP (no .lock) $p"; continue; }

    flock -n -E 75 "$p/.lock" bash -c '
        p="$1"
        # --- the policy: pick one ---------------------------------------
        [[ -e "$p/.completed_successfully" ]] || exit 3    # succeeded only
        # [[ -e "$p/.completed_with_error" ]] || exit 3    # failed only
        # ! [[ -e "$p/.completed_successfully" || -e "$p/.completed_with_error" ]] || exit 3   # died mid-run
        # (no test at all)                                 # anything not running
        # ----------------------------------------------------------------
        for d in work tmp; do
            [[ -d "$p/$d" ]] || continue
            # ${p#./} first: a leading "./" would turn into "._" and hide the result
            mv -v "$p/$d" "to_delete/$(echo "${p#./}" | tr / _)_${d}"
        done
    ' _ "$p"

    case $? in
      0)  ;;
      75) echo "SKIP (RUNNING)  $p" ;;
      3)  echo "SKIP (policy)   $p" ;;
      *)  echo "ERROR           $p" ;;
    esac
done
# rm -rf to_delete/
```

Rules that keep this safe: **neither sentinel present means "died mid-run", never "succeeded"**; never unlink or
replace `.lock`; and if the pipeline directory is on a filesystem not mounted with `flock` (Lustre `localflock`,
NFS `local_lock=`) the lock is node-local and a sweep running elsewhere will not see it - the wrapper warns about
this at launch, but a script that deletes data should check `findmnt -T "$p" -no FSTYPE,OPTIONS` itself and refuse.

A lock that looks stale is a live file descriptor, not a leftover file: `lsof "$p/.lock"` names the process
holding it. `nextflow run` inherits the descriptor, so an orphaned nextflow keeps its directory protected even
after the wrapper is gone - which is the intended behaviour.

</details>

## Testing

Stub tests ([nf-test](http://nf-test.com)) exercise the data flow without running the tool or needing a
container. The farm runs Nextflow 23.10.0; newer Nextflow (25+) rejects the `def check_max` helper in
`nextflow.config`, so pin the version:

```bash
NXF_VER=23.10.0 nf-test test
```

## Cutting a release

Cutting a new release requires a new semantic version tag, a changelog entry and
a commit of the updated version in every file that records it. 

### One-off setup, per clone

Releases go through `git hf` (HubFlow). If it is not on your `PATH`, `module load git`.
In a fresh clone, enable it once:

```bash
git hf init   # writes this clone's hubflow branch/prefix config; the defaults are correct
```

That is the only setup required.

### Steps

1. `git hf release start <version>`
2. `./.update-version.sh <version>` — sets the semantic version in every file that
   records it (`assets/run_hotspot.sh`, `nextflow.config`).
   Run `./.update-version.sh --help` for details. Commit the changes.
3. Update `CHANGELOG.md` and commit it.
4. `git hf release finish <version>`

## Asset release bundles

`assets/` is published to GitHub Releases as `projectify_asset_bundle.tar.gz` (plus a
`.sha256` of it) by `.github/workflows/publish-assets.yml`, so `dermanager projectify` can
fetch the files straight from the release CDN - no API call, no token, no rate limit:

```
https://github.com/team113sanger/dermatlas_hotspot_nf/releases/download/<ref>/projectify_asset_bundle.tar.gz
```

| `<ref>` | Bundle contents | Updated |
| --- | --- | --- |
| `X.Y.Z` | `assets/` at that release tag | once, then immutable |
| `main-latest` | `assets/` at the head of `main`, i.e. the latest released state | every push to `main` |
| `develop-latest` | `assets/` at the head of `develop` | every push to `develop` |

The two `-latest` refs are fixed tags on pre-releases. Each push replaces the bundle attached
to the tag, so the download URL never changes and always serves that branch's current assets.

