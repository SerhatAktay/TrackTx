#!/usr/bin/env bash
# Regenerates the tiny BAMs used by tests/modules/05b_check_and_merge_replicates.nf.test.
# Needs samtools + python3 (run inside the pipeline image to be safe):
#   docker run --rm --entrypoint bash -v "$PWD":/repo -w /repo/tests/fixtures \
#     ghcr.io/serhataktay/tracktx:<tag> make_05b_dedup_fixtures.sh
#
# Layout (identical for SE and PE, two replicates "repA"/"repB"):
#   chr1, 100 kb, ten 10 kb bins. Bin b holds (b+1) distinct molecules (distinct
#   6-nt UMIs, pairwise Hamming >= 3 so umi_tools' directional clustering cannot
#   merge them), each sequenced TWICE (exact PCR duplicate).
#   => per replicate, SE: 110 reads before / 55 after
#                     PE: 220 reads before / 110 after (55 pairs)
#   Bin counts rise 1..10, so the replicate concordance check has variance to
#   correlate and the two replicates agree (merge is taken).
set -euo pipefail
python3 - <<'PY'
import random, itertools
random.seed(7)
umis = []
while len(umis) < 10:
    u = "".join(random.choice("ACGT") for _ in range(6))
    if all(sum(a != b for a, b in zip(u, v)) >= 3 for v in umis):
        umis.append(u)
SEQ, QUAL = "A" * 20, "I" * 20
HDR = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n"
def sam(name, pe):
    out = [HDR]
    n = 0
    for b in range(10):
        pos = b * 10000 + 100
        for m in range(b + 1):
            for copy in range(2):
                rid = f"{name}_{b}_{m}_c{copy}_{umis[m]}"
                if pe:
                    out.append(f"{rid}\t99\tchr1\t{pos}\t60\t20M\t=\t{pos+100}\t120\t{SEQ}\t{QUAL}\n")
                    out.append(f"{rid}\t147\tchr1\t{pos+100}\t60\t20M\t=\t{pos}\t-120\t{SEQ}\t{QUAL}\n")
                else:
                    out.append(f"{rid}\t0\tchr1\t{pos}\t60\t20M\t*\t0\t0\t{SEQ}\t{QUAL}\n")
    return "".join(out)
for pe in (False, True):
    tag = "PE" if pe else "SE"
    for rep in ("repA", "repB"):
        open(f"dedup05b_{tag}_{rep}.sam", "w").write(sam(rep, pe))
PY
for f in dedup05b_*.sam; do
  b=${f%.sam}
  samtools sort -o "${b}.bam" "$f"
  rm -f "$f"
done
ls -l dedup05b_*.bam
