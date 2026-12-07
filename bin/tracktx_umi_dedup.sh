#!/usr/bin/env bash
# =============================================================================
# TrackTx shared UMI deduplication (umi_tools dedup, sharded by chromosome)
# =============================================================================
# Sourced by modules 05b (per-replicate dedup before merging) and 06 (tracks)
# so both produce identical deduplicated BAMs.
#
# Caller must define: THREADS, FLAG_PRIMARY_MAPPED (samtools -F value, 260),
# SAMPLE_ID, and with_io_lock (from tracktx_error_fragment.sh).
# Usage: perform_umi_dedup <in.bam (sorted+indexed)> <out.bam> <is_pe true|false> [stats_file]
# =============================================================================

# Perform UMI deduplication if enabled
perform_umi_dedup() {
  local input_bam="$1"
  local output_bam="$2"
  local is_pe="$3"
  local stats_file="${4:-${SAMPLE_ID}.dedup_stats.txt}"

  echo "TRACKS | DEDUP | Starting UMI deduplication..."
  echo "TRACKS | DEDUP | Mode: $([ "${is_pe}" == "true" ] && echo "Paired-end" || echo "Single-end")"
  
  # Parallelize across chromosomes: umi_tools calls duplicates from
  # (chromosome, position, UMI[, mate position]) only — it never compares
  # reads across chromosomes — so per-chromosome dedup is provably
  # identical to whole-BAM dedup. umi_tools has no thread flag of its own
  # and was observed pinned at ~95-98% of ONE core for 8-19min on
  # 91M/155M-read BAMs while the task holds ${THREADS} cpus (3 of 4 idle).
  # PE mates only land in the same chromosome shard when properly paired
  # (flag 2); everything else (discordant / mate-unmapped) dedups as ONE
  # unsplit job so cross-chromosome pairing is never broken. Shards are
  # extracted with samtools view from a coordinate-sorted BAM, so each
  # stays internally sorted and samtools merge k-way merges them straight
  # back into the original order.
  mkdir -p dedup_shards
  rm -f dedup_shards/* dedup_fail.flag 2>/dev/null || true

  mapfile -t DEDUP_CHROMS < <(samtools view -H "${input_bam}" | \
    awk -F'\t' '$1=="@SQ"{for(i=2;i<=NF;i++) if($i ~ /^SN:/){sub(/^SN:/,"",$i); print $i}}')

  dedup_shard() {
    local shard_in="$1" shard_out="$2" paired_flag="$3"
    if ! umi_tools dedup ${paired_flag} -I "${shard_in}" -S "${shard_out}" \
         --log="${shard_out}.log" >>"${shard_out}.err" 2>&1; then
      echo "FAIL: ${shard_in}" >> dedup_fail.flag
    fi
  }

  DEDUP_PIDS=()
  launch_dedup_shard() {
    while :; do
      local alive=0 p
      for p in "${DEDUP_PIDS[@]:-}"; do
        [ -n "${p}" ] && kill -0 "${p}" 2>/dev/null && alive=$(( alive + 1 ))
      done
      [ "${alive}" -lt "${THREADS}" ] && break
      sleep 0.5
    done
    dedup_shard "$1" "$2" "$3" &
    DEDUP_PIDS+=($!)
  }

  SHARD_OUT_BAMS=()
  if [[ "${is_pe}" == "true" ]]; then
    for chr in "${DEDUP_CHROMS[@]}"; do
      safe_chr="${chr//[^A-Za-z0-9_.-]/_}"
      shard_in="dedup_shards/pp_${safe_chr}.bam"
      samtools view -@ "${THREADS}" -b -f 2 -F 260 "${input_bam}" "${chr}" > "${shard_in}"
      if [[ "$(samtools view -c "${shard_in}")" -eq 0 ]]; then rm -f "${shard_in}"; continue; fi
      samtools index -@ "${THREADS}" "${shard_in}"
      shard_out="dedup_shards/pp_${safe_chr}.dedup.bam"
      launch_dedup_shard "${shard_in}" "${shard_out}" "--paired"
      SHARD_OUT_BAMS+=("${shard_out}")
    done
    other_in="dedup_shards/other.bam"
    samtools view -@ "${THREADS}" -b -F 262 "${input_bam}" > "${other_in}"
    if [[ "$(samtools view -c "${other_in}")" -gt 0 ]]; then
      samtools index -@ "${THREADS}" "${other_in}"
      other_out="dedup_shards/other.dedup.bam"
      launch_dedup_shard "${other_in}" "${other_out}" "--paired"
      SHARD_OUT_BAMS+=("${other_out}")
    fi
  else
    for chr in "${DEDUP_CHROMS[@]}"; do
      safe_chr="${chr//[^A-Za-z0-9_.-]/_}"
      shard_in="dedup_shards/${safe_chr}.bam"
      samtools view -@ "${THREADS}" -b "${input_bam}" "${chr}" > "${shard_in}"
      if [[ "$(samtools view -c "${shard_in}")" -eq 0 ]]; then rm -f "${shard_in}"; continue; fi
      samtools index -@ "${THREADS}" "${shard_in}"
      shard_out="dedup_shards/${safe_chr}.dedup.bam"
      launch_dedup_shard "${shard_in}" "${shard_out}" ""
      SHARD_OUT_BAMS+=("${shard_out}")
    done
  fi

  for p in "${DEDUP_PIDS[@]}"; do
    wait "${p}" || true
  done

  if [[ -s dedup_fail.flag ]]; then
    echo "TRACKS | ERROR | Failed dedup shard(s):"
    sed 's/^/TRACKS | ERROR |   /' dedup_fail.flag
    cat dedup_shards/*.err >&2 2>/dev/null || true
    echo "TRACKS | ERROR | umi_tools deduplication failed"
    return 1
  fi

  echo "TRACKS | DEDUP | Merging ${#SHARD_OUT_BAMS[@]} chromosome shard(s)..."
  if ! samtools merge -f -@ "${THREADS}" "${output_bam}" "${SHARD_OUT_BAMS[@]}"; then
    echo "TRACKS | ERROR | Failed to merge deduplicated shards"
    return 1
  fi
  cat dedup_shards/*.dedup.bam.log > "${stats_file}" 2>/dev/null || true
  rm -rf dedup_shards
  
  # Index deduplicated BAM
  with_io_lock samtools index -@ ${THREADS} "${output_bam}"
  
  # Report statistics
  local before_reads=$(samtools view -c -F ${FLAG_PRIMARY_MAPPED} "${input_bam}")
  local after_reads=$(samtools view -c -F ${FLAG_PRIMARY_MAPPED} "${output_bam}")
  local removed=$((before_reads - after_reads))
  local pct_removed=$(awk -v b="${before_reads}" -v r="${removed}" 'BEGIN{printf "%.2f", (b>0)?(r*100.0/b):0}')
  
  echo "TRACKS | DEDUP | Reads before: ${before_reads}"
  echo "TRACKS | DEDUP | Reads after: ${after_reads}"
  echo "TRACKS | DEDUP | Removed: ${removed} (${pct_removed}%)"
  
  # Append summary to stats file
  {
    echo ""
    echo "=== Summary ==="
    echo "reads_before=${before_reads}"
    echo "reads_after=${after_reads}"
    echo "reads_removed=${removed}"
    echo "percent_removed=${pct_removed}"
  } >> "${stats_file}"
  
  return 0
}
