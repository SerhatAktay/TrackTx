// ============================================================================
// check_and_merge_replicates.nf — Replicate Concordance Check & BAM Merging
// ============================================================================
//
// Purpose:
//   Groups BAMs from the same condition+timepoint, computes genome-wide
//   pairwise correlation between replicates, and merges them if concordance
//   passes a configurable threshold.
//
// Workflow:
//   1. Group BAMs by (condition, timepoint)
//   2. For 2+ replicates: bin the genome into fixed-size windows (bedtools
//      makewindows), count reads per window per replicate (bedtools multicov),
//      then compute Pearson/Spearman correlation across bins (custom python)
//   3. If min(pairwise correlations) >= concordance_min → merge with samtools merge
//      If concordance is below threshold → warn and emit individual BAMs unchanged
//   4. Single-replicate groups are passed through unmodified
//
// Key Design Decisions:
//   • Genome-wide bedtools multicov bins (default 10 kb) for correlation, not
//     per-chromosome read totals: chromosome totals are dominated by
//     chromosome length and so have little power to catch real replicate
//     discordance (deepTools multiBamSummary was tried first for the same
//     bin-level idea but returned Pearson = 0 for every condition regardless
//     of data quality; bedtools multicov gives the same bin-count matrix
//     without that failure mode)
//   • allMap BAMs are also merged in parallel (always match filtered BAM fate)
//   • Merged sample_id is: {condition}_{timepoint}_merged
//   • Replicate metadata is collapsed (replicate set to 0 for merged samples)
//   • Spike-in BAMs are merged the same way (if present)
//   • Bin counts are log2(n+1)-transformed before correlation (added
//     2026-09): raw untransformed Pearson on genome-wide bin counts is
//     heavily skewed by a handful of extreme-count bins and over-penalizes
//     ordinary technical noise at low/moderate counts, where most of the
//     genome sits. Found by comparing this check's own output against
//     several source papers' published replicate correlations for the
//     same underlying data (rho 0.93-0.98 published vs. 0.58-0.85 from
//     this check pre-fix, same replicate pairs) -- recomputing gene-level
//     log2(cpm+1) Pearson on the identical raw data reproduced the
//     published values within ~0.01-0.02 in every case checked. The
//     replicate data was fine; the missing transform was not. log2 is
//     monotonic so this is a no-op for concordance_method=spearman
//     (already rank-based) and only changes the pearson path.
//
// Inputs:
//   tuple(condition, timepoint, sample_ids[], bam_files[], allmap_bams[], spike_bams[])
//
// Outputs:
//   tuple(sample_id, filtered_bam, allmap_bam, spikein_bam, condition, timepoint, replicate)
//   path  concordance_report
//
// Parameters:
//   params.replicates.concordance_min       : Minimum correlation (default: 0.9)
//   params.replicates.concordance_method    : pearson | spearman (default: pearson)
//   params.replicates.concordance_bin_size  : Genome bin size, bp (default: 10000)
//
// ============================================================================


process check_and_merge_replicates {

  tag        { "${condition}_${timepoint}" }
  label      'conda'
  cache      'lenient'
  storeDir   { Stamp.dir('05b_check_and_merge_replicates', params, projectDir, [condition, timepoint, sample_ids, bam_files, allmap_bams, spike_bams], "${condition}_${timepoint}") }

  publishDir "${params.output_dir}/02_alignments/_merged",
             mode: params.publish_mode,
             overwrite: true,
             pattern: "*.{bam,bai,tsv,txt,log}"

  // ── Inputs ────────────────────────────────────────────────────────────────
  input:
    tuple val(condition), val(timepoint),
          val(sample_ids),
          path(bam_files),
          path(allmap_bams),
          path(spike_bams)

  // ── Outputs ───────────────────────────────────────────────────────────────
  output:
    // Use exact filenames (not broad globs) so *.merged.bam doesn't capture
    // *.allMap.merged.bam and *.spikein.merged.bam as well, which would turn
    // filt_bam into a 3-element list and silently empty the downstream channel.
    tuple val(condition), val(timepoint),
          path("${mergedPrefix}.bam"),
          path("${mergedPrefix}.allMap.merged.bam"),
          path("${mergedPrefix}.spikein.merged.bam"),
          emit: merged_bams,
          optional: true

    // Passthrough: individual BAMs when not merging (concordance failed or single replicate).
    // Files are written to typed subdirs so the three globs are non-overlapping.
    tuple val(condition), val(timepoint),
          path("passthrough/filt/*.bam"),
          path("passthrough/allmap/*.bam"),
          path("passthrough/spike/*.bam"),
          emit: passthrough_bams,
          optional: true

    // Per-replicate UMI-deduplicated BAMs (merge branch only, UMI on). The merged
    // BAM is deduplicated downstream in module 06, but per-replicate Pol-II
    // metrics (step 13b) need each replicate deduplicated on its own; without
    // this they would be computed on the raw alignment BAMs (PCR duplicates
    // included). Named <sample_id>.bam. Not published (subdirectory).
    tuple val(condition), val(timepoint),
          path("replicate_dedup/*.bam"),
          emit: replicate_dedup_bams,
          optional: true

    // Use condition+timepoint in the filename so each parallel invocation
    // produces a uniquely-named file.  main.nf collects and concatenates
    // these into a single cohort concordance_report.tsv via collectFile.
    // (Previously all conditions wrote to the same "concordance_report.tsv"
    // in the shared _merged/ publishDir with overwrite: true, so only the
    // last condition to finish survived.)
    path "${conditionStr}_${timepointStr}_concordance.tsv", emit: concordance_report
    path "merge_replicates.log",                            emit: log

  // ── Script ────────────────────────────────────────────────────────────────
  script:
  concordanceMin    = params.replicates?.concordance_min    ?: 0.9
  concordanceMethod = params.replicates?.concordance_method ?: 'pearson'
  concordanceBinSize = params.replicates?.concordance_bin_size ?: 10000
  sampleIdList      = sample_ids instanceof List ? sample_ids.join(' ') : sample_ids.toString()
  conditionStr      = condition.toString().replaceAll(/[^a-zA-Z0-9_-]/, '_')
  timepointStr      = timepoint.toString().replaceAll(/[^a-zA-Z0-9_-]/, '_')
  mergedPrefix      = "${conditionStr}_${timepointStr}_merged"
  """
  #!/usr/bin/env bash
  set -euo pipefail
  export LC_ALL=C

  # Shared error helper (defined once in bin/tracktx_error_fragment.sh)
  source tracktx_error_fragment.sh

  exec > >(tee -a merge_replicates.log)
  exec 2> >(tee -a merge_replicates.log >&2)

  CONDITION="${condition}"
  TIMEPOINT="${timepoint}"
  MERGED_PREFIX="${mergedPrefix}"
  CONCORDANCE_MIN="${concordanceMin}"
  CONCORDANCE_METHOD="${concordanceMethod}"
  BIN_SIZE="${concordanceBinSize}"
  SAMPLE_IDS=(${sampleIdList})

  # Cross-sample I/O lock (see modules/06_generate_coverage_tracks.nf for the
  # full writeup): this pipeline's work volume is a single USB/HDD-backed
  # drive, and running several samples' whole-BAM sequential passes (merge,
  # index) at once measured at ~7MB/s EACH instead of the drive's real
  # ~80-130MB/s single-stream ceiling -- concurrent big reads/writes on one
  # physical disk interleave into seek-thrashing, not parallel throughput.
  # This module is exactly where the largest merged BAMs get produced
  # (samtools merge writes N replicate BAMs into one multi-GB file), so it's
  # a prime contention source. Lock file lives on the shared bind-mounted
  # work volume so every concurrent task sees the same one.
  # Shared with_io_lock()/init (bin/tracktx_error_fragment.sh); override the
  # slot-wait timeout with TRACKS_IO_LOCK_TIMEOUT (default 1800s).
  tracktx_io_lock_init "${projectDir}/.tracktx_io.lock"

  echo "════════════════════════════════════════════════════════════"
  echo "REPLICATE MERGE | \${CONDITION} @ t=\${TIMEPOINT}"
  echo "════════════════════════════════════════════════════════════"
  echo "Samples: \${SAMPLE_IDS[*]}"
  echo "Concordance method: \${CONCORDANCE_METHOD}"
  echo "Concordance threshold: \${CONCORDANCE_MIN}"
  echo ""

  # Typed passthrough subdirs so output globs don't overlap
  mkdir -p passthrough/filt passthrough/allmap passthrough/spike

  # ── Collect BAM files ──────────────────────────────────────────────────────
  # Nextflow stages files flat; reconstruct lists from staged names
  FILTERED_BAMS=()
  FILTERED_SIDS=()
  ALLMAP_BAMS=()
  SPIKE_BAMS=()

  for sid in "\${SAMPLE_IDS[@]}"; do
    # Filtered BAMs: look for {sid}.bam (not allMap, not spikein)
    for f in *.bam; do
      [[ "\$f" == *"allMap"* ]] && continue
      [[ "\$f" == *"spikein"* ]] && continue
      [[ "\$f" == "\${sid}.bam" ]] && FILTERED_BAMS+=("\$f") && FILTERED_SIDS+=("\$sid") && break
      [[ "\$f" == "\${sid}_"*.bam ]] && FILTERED_BAMS+=("\$f") && FILTERED_SIDS+=("\$sid") && break
    done
    for f in *allMap*.bam; do
      [[ "\$f" == *"\${sid}"* ]] && ALLMAP_BAMS+=("\$f") && break
    done
    for f in *spikein*.bam; do
      [[ "\$f" == *"\${sid}"* ]] && SPIKE_BAMS+=("\$f") && break
    done
  done

  N_REPLICATES=\${#FILTERED_BAMS[@]}
  echo "Detected \${N_REPLICATES} replicate BAM(s)"

  # ── Single replicate: passthrough immediately ──────────────────────────────
  if [[ "\$N_REPLICATES" -le 1 ]]; then
    echo "Only 1 replicate — skipping concordance check, passing through unchanged."
    for f in "\${FILTERED_BAMS[@]:-}"; do [[ -f "\$f" ]] && cp "\$f" "passthrough/filt/" ; done
    for f in "\${ALLMAP_BAMS[@]:-}";   do [[ -f "\$f" ]] && cp "\$f" "passthrough/allmap/" ; done
    for f in "\${SPIKE_BAMS[@]:-}";    do [[ -f "\$f" ]] && cp "\$f" "passthrough/spike/" ; done
    echo -e "condition\\ttimepoint\\tsamples\\tmin_corr\\tmethod\\tmerged" \\
      > ${conditionStr}_${timepointStr}_concordance.tsv
    echo -e "\${CONDITION}\\t\${TIMEPOINT}\\t\${SAMPLE_IDS[*]}\\tNA\\t\${CONCORDANCE_METHOD}\\tno_single" \\
      >> ${conditionStr}_${timepointStr}_concordance.tsv
    echo "MERGE | SKIP | Single replicate — no merge needed."
    exit 0
  fi

  # ── Multi-replicate: compute concordance ───────────────────────────────────
  echo "Computing genome-wide correlation (\${CONCORDANCE_METHOD})..."

  # Index BAMs if not already indexed (needed for samtools idxstats)
  for bam in "\${FILTERED_BAMS[@]}"; do
    [[ -f "\${bam}.bai" ]] || with_io_lock samtools index -@ ${task.cpus} "\$bam"
  done

  # ── Genome-wide binned read counts via bedtools multicov ──────────────────
  # Per-chromosome idxstats totals (used here previously) are dominated by
  # chromosome length: two samples score a near-1.0 correlation just because
  # both put proportionally more reads on bigger chromosomes, regardless of
  # whether their actual signal patterns agree -- weak power to catch real
  # replicate discordance. deepTools multiBamSummary was tried for genuine
  # bin-level correlation (10kb bins and TSS ±500bp windows) but returned
  # Pearson = 0 for all conditions regardless of actual data quality (root
  # cause not tracked down). bedtools multicov gives the same 10kb-bin
  # read-count matrix this check was always meant to use, without that
  # failure mode, using a tool already required elsewhere in this pipeline.
  GENOME_FILE="chrom_sizes.genome"
  samtools idxstats "\${FILTERED_BAMS[0]}" \\
    | awk '\$1 != "*" && \$2 > 0 {print \$1"\\t"\$2}' \\
    > "\${GENOME_FILE}"

  bedtools makewindows -g "\${GENOME_FILE}" -w "\${BIN_SIZE}" > bins.bed

  bedtools multicov -bams "\${FILTERED_BAMS[@]}" -bed bins.bed > multicov.tsv

  # Keep zero-count bins: with log2(n+1) below, zero is a valid data point,
  # and dropping bins where one replicate is 0 would discard exactly the
  # "signal in one replicate, none in the other" bins that most reveal real
  # discordance, biasing the correlation upward.
  for i in "\${!FILTERED_BAMS[@]}"; do
    col=\$(( i + 4 ))
    awk -v c="\${col}" '{print \$1":"\$2"-"\$3"\\t"\$c}' multicov.tsv \\
      > "counts_\${i}.tsv"
  done

  # ── Python: Pearson / Spearman on genome-wide bin-level counts ───────────
  MIN_CORR=\$(python3 - << 'PYEOF'
import math, glob, sys

def read_counts(path):
    # log2(n+1) transform: genome-wide bin/gene read counts are heavily
    # right-skewed (a handful of very-high-count loci, most bins low/sparse).
    # Raw untransformed Pearson on data this skewed is dominated by the few
    # extreme-count bins and heavily penalized by ordinary technical noise
    # at low-to-moderate counts -- exactly where most of the genome sits.
    # Found 2026-09 comparing this check's own output against source papers'
    # published replicate correlations for the same raw data: papers
    # consistently report rho 0.93-0.98 using log/rank-based correlation on
    # gene-level CPM, while this check (raw-count Pearson) flagged the same
    # replicate pairs as low as 0.58-0.85. Recomputing gene-level log2(cpm+1)
    # Pearson on the identical underlying data reproduced the published
    # values within ~0.01-0.02 in every case checked (3 independent
    # datasets/papers) -- the discordance was the missing transform, not the
    # underlying replicate data. log2 is monotonic, so this is a no-op for
    # spearman() below (rank-based) and only changes the pearson() path.
    counts = {}
    with open(path) as f:
        for line in f:
            bin_id, n = line.strip().split("\\t")
            counts[bin_id] = math.log2(int(n) + 1)
    return counts

def pearson(d1, d2):
    keys = sorted(set(d1) & set(d2))
    if not keys:
        return float("nan")
    v1 = [d1[c] for c in keys]
    v2 = [d2[c] for c in keys]
    n = len(v1)
    m1, m2 = sum(v1)/n, sum(v2)/n
    cov = sum((v1[i]-m1)*(v2[i]-m2) for i in range(n))
    s1 = math.sqrt(sum((x-m1)**2 for x in v1))
    s2 = math.sqrt(sum((x-m2)**2 for x in v2))
    return cov/(s1*s2) if s1*s2 > 0 else float("nan")

def spearman(d1, d2):
    keys = sorted(set(d1) & set(d2))
    if not keys:
        return float("nan")
    v1 = [d1[c] for c in keys]
    v2 = [d2[c] for c in keys]
    def ranks(lst):
        s = sorted(range(len(lst)), key=lambda i: lst[i])
        r = [0]*len(lst)
        for rank, idx in enumerate(s):
            r[idx] = rank + 1
        return r
    r1, r2 = ranks(v1), ranks(v2)
    d1r = dict(zip(keys, r1))
    d2r = dict(zip(keys, r2))
    return pearson(d1r, d2r)

files = sorted(glob.glob("counts_*.tsv"))
data = [read_counts(f) for f in files]

method = "${concordanceMethod}"
corr_fn = spearman if method == "spearman" else pearson

min_corr = None
for i in range(len(data)):
    for j in range(i+1, len(data)):
        r = corr_fn(data[i], data[j])
        print(f"  Pair {i+1} vs {j+1}: {method} = {r:.4f}", file=sys.stderr)
        if not math.isnan(r):
            if min_corr is None or r < min_corr:
                min_corr = r

print("NA" if min_corr is None else f"{min_corr:.6f}")
PYEOF
)

  echo "Minimum pairwise \${CONCORDANCE_METHOD} correlation: \${MIN_CORR}"

  # ── Decide: merge or passthrough ──────────────────────────────────────────
  WILL_MERGE=false
  if [[ "\${MIN_CORR}" != "NA" ]]; then
    # Use awk for floating-point comparison
    PASSES=\$(awk -v corr="\${MIN_CORR}" -v thr="\${CONCORDANCE_MIN}" \\
      'BEGIN { print (corr >= thr) ? "yes" : "no" }')
    [[ "\$PASSES" == "yes" ]] && WILL_MERGE=true
  fi

  echo -e "condition\\ttimepoint\\tsamples\\tmin_corr\\tmethod\\tmerged" > ${conditionStr}_${timepointStr}_concordance.tsv

  if [[ "\$WILL_MERGE" == true ]]; then
    echo "✓ Concordance passed (\${MIN_CORR} >= \${CONCORDANCE_MIN}) — merging replicates."

    # Merge filtered BAMs
    with_io_lock samtools merge \\
      -f -@ ${task.cpus} \\
      "\${MERGED_PREFIX}.bam" \\
      "\${FILTERED_BAMS[@]}"
    with_io_lock samtools index -@ ${task.cpus} "\${MERGED_PREFIX}.bam"

    # Merge allMap BAMs
    if [[ "\${#ALLMAP_BAMS[@]}" -gt 0 ]]; then
      with_io_lock samtools merge \\
        -f -@ ${task.cpus} \\
        "\${MERGED_PREFIX}.allMap.merged.bam" \\
        "\${ALLMAP_BAMS[@]}"
      with_io_lock samtools index -@ ${task.cpus} "\${MERGED_PREFIX}.allMap.merged.bam"
    else
      # Create empty placeholder
      touch "\${MERGED_PREFIX}.allMap.merged.bam"
    fi

    # Merge spike-in BAMs (if they exist and are non-empty)
    REAL_SPIKE_BAMS=()
    for f in "\${SPIKE_BAMS[@]:-}"; do
      [[ -f "\$f" && -s "\$f" ]] && REAL_SPIKE_BAMS+=("\$f")
    done
    if [[ "\${#REAL_SPIKE_BAMS[@]}" -gt 0 ]]; then
      with_io_lock samtools merge \\
        -f -@ ${task.cpus} \\
        "\${MERGED_PREFIX}.spikein.merged.bam" \\
        "\${REAL_SPIKE_BAMS[@]}"
      with_io_lock samtools index -@ ${task.cpus} "\${MERGED_PREFIX}.spikein.merged.bam"
    else
      touch "\${MERGED_PREFIX}.spikein.merged.bam"
    fi

    # ── Per-replicate UMI deduplication (for step 13b per-replicate metrics) ──
    # Same sharded umi_tools routine module 06 applies to the merged BAM, run on
    # each replicate BAM on its own, so per-replicate counts are comparable to
    # the unmerged path and to the merged result.
    UMI_ENABLED="${params.umi?.enabled ? 'true' : 'false'}"
    UMI_LENGTH=${params.umi?.length ?: 0}
    IS_PE="${params.paired_end ? 'true' : 'false'}"
    if [[ "\${UMI_ENABLED}" == "true" && \${UMI_LENGTH} -gt 0 ]]; then
      mkdir -p replicate_dedup
      export MPLCONFIGDIR="\${TMPDIR:-/tmp}/matplotlib"
      THREADS=${task.cpus}
      readonly FLAG_PRIMARY_MAPPED=260
      source tracktx_umi_dedup.sh
      for i in "\${!FILTERED_BAMS[@]}"; do
        rep_bam="\${FILTERED_BAMS[\$i]}"
        rep_sid="\${FILTERED_SIDS[\$i]}"
        SAMPLE_ID="\${rep_sid}"
        if command -v umi_tools >/dev/null 2>&1 \\
           && perform_umi_dedup "\${rep_bam}" "replicate_dedup/\${rep_sid}.bam" "\${IS_PE}" "replicate_dedup/\${rep_sid}.dedup_stats.txt"; then
          echo "MERGE | DEDUP | \${rep_sid}: per-replicate deduplicated BAM written"
        else
          # Same fallback as module 06: keep going with the undeduplicated BAM.
          echo "MERGE | WARNING | \${rep_sid}: UMI deduplication unavailable/failed; per-replicate BAM is NOT deduplicated"
          cp "\${rep_bam}" "replicate_dedup/\${rep_sid}.bam"
        fi
      done
    fi

    echo -e "\${CONDITION}\\t\${TIMEPOINT}\\t\${SAMPLE_IDS[*]}\\t\${MIN_CORR}\\t\${CONCORDANCE_METHOD}\\tyes" \\
      >> ${conditionStr}_${timepointStr}_concordance.tsv
    echo "MERGE | SUCCESS | \${MERGED_PREFIX} created"

  else
    echo "✗ Concordance FAILED (\${MIN_CORR} < \${CONCORDANCE_MIN}) — keeping individual replicates."
    echo "  WARNING: Replicates for \${CONDITION}@\${TIMEPOINT} are too discordant to merge."
    echo "  Proceeding with individual replicates."

    for f in "\${FILTERED_BAMS[@]:-}"; do [[ -f "\$f" ]] && cp "\$f" "passthrough/filt/" ; done
    for f in "\${ALLMAP_BAMS[@]:-}";   do [[ -f "\$f" ]] && cp "\$f" "passthrough/allmap/" ; done
    for f in "\${SPIKE_BAMS[@]:-}";    do [[ -f "\$f" ]] && cp "\$f" "passthrough/spike/" ; done

    echo -e "\${CONDITION}\\t\${TIMEPOINT}\\t\${SAMPLE_IDS[*]}\\t\${MIN_CORR}\\t\${CONCORDANCE_METHOD}\\tno_failed" \\
      >> ${conditionStr}_${timepointStr}_concordance.tsv
    echo "MERGE | SKIP | Concordance below threshold — individual replicates retained."
  fi
  """
}
