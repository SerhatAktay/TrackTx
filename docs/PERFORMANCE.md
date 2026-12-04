# Performance, Resuming and Storage

[← Back to README](../README.md)

## Resuming and the stage store

Every stage (modules 03 to 16) keeps its outputs in `<output_dir>/.store/<module>/<label>-<stamp>/`. The stamp is a hash of the module source, the `bin/` scripts it calls, the params it references, the container tag and its inputs. Files in `results/` are hardlinks into the store.

- If the stamp is unchanged and the outputs exist, the stage is skipped, **with or without a `work/` dir** and with or without `-resume`. `work/` can be deleted after every run.
- Change a module, a script or a param and only that stage reruns, plus the stages that consume its output (their stamps chain through the store paths). Everything upstream is skipped.
- A past run can be restored weeks later by running it again with its params and samplesheet. Every stage whose stamp still matches is skipped.
- `.store/_manifests/<module>/<label>-<stamp>.txt` lists what went into each stamp. Diff two of them to see why a stage reran.
- Superseded stamps stay on disk. `scripts/prune_stage_store.sh <output_dir>` lists them (dry run); `--apply` removes all but the newest per sample and stage.

Things to know:

- The store holds **every declared output** of each stage, including the ones that are not published (e.g. trimmed FASTQs with `publish_trimmed_fastq: false`, merged BAMs). With `publish_mode: link` published files cost nothing extra. With `copy` (exFAT/NAS) they are stored twice.
- Stamps see params from `-params-file` and `nextflow.config`, not undeclared `--key value` command-line overrides. Put changes in the params file.
- `capture_tool_versions` runs every time so `pipeline_info/versions.yml` always describes the environment actually used.
- A stage skipped because its stamp matches is not re-validated against the data on disk. If you edit or delete files inside `.store/` by hand, delete that stage's directory too.

## Storage Footprint

Typical sizes for a single-sample PE test run (10% subset):

| Location | Size | Contents |
|----------|------|----------|
| **results/** | ~2.3 GB | Published outputs |
| **work/** | ~1.7 GB | Nextflow intermediates (BAMs, bedgraphs, logs) |
| **.cache/genomes** | ~7 GB | Reference genomes (shared across runs) |
| **input data** | ~325 MB | Raw FASTQ (test subset) |

**Largest result folders:** `01_trimmed_fastq` (~920 MB uncompressed FASTQ), `00_references` (~800 MB, mostly GTF), `02_alignments` (~270 MB), `03_genome_tracks` (~150 MB), `05_normalized_tracks` (~165 MB).

**Ways to reduce footprint:**

1. **Skip trimmed FASTQ** — `publish_trimmed_fastq: false` (~920 MB per sample)
2. **Skip alignments** — `publish_alignments: false` (~270 MB per sample)
3. **Skip GTF** — `publish_references_gtf: false` (~790 MB one-time)
4. **Skip raw tracks** — `output.raw_tracks: false` (~150 MB; normalized tracks kept)
5. **Skip bedGraphs** — `output.bedgraph: false` (~100 MB; BigWigs kept)
6. **Skip allMap tracks** — `norm.emit_allmap: false` (~50 MB)
7. **Skip 5′ tracks** — `norm.emit_5p: false` (~75 MB; 3′ always kept)
8. **Shared genome cache** — Point `genome_cache` to a central location
9. **Clean work dir** — `nextflow clean -f` after a successful run

## Slow runs and external drives

**Problem**: Pipeline running from USB/exFAT/NAS, or getting "Failed to publish file [link]" errors?

**Solution**: Use **external drive mode** for correct behavior:

```bash
./run_pipeline.sh --external-drive
```

This automatically:
- Keeps **results** on your project directory (no local space needed for outputs)
- Fixes publish errors (uses copy instead of hard links)
- Fixes OverlappingFileLockException (cache, temp, work on local — exFAT lacks file locking)
- Disables scratch space (reduces file copying on slow storage)
- Increases task parallelism for better I/O utilization

**Note:** `--external-drive` puts cache, temp, and work (~10–50 GB) on local disk (`~/tmp/tracktx_*`); only results stay on the project dir. Ensure ~20–50 GB free on your internal drive.

## Run times

Run time depends on genome, depth, hardware and storage. `./run_pipeline.sh --help` lists rough estimates per machine type. The first run is longer because it downloads the genome and builds the index.
