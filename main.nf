// ============================================================================
// TrackTx — PRO-seq Nascent RNA Analysis Pipeline
// ============================================================================
//
// Pipeline Steps:
//   0.  Record tool versions (provenance manifest)
//   1.  Download genome annotations (GTF)
//   2.  Download SRA samples (optional)
//   3.  Preprocess and quality-filter reads
//   4.  Download genome and build alignment index (primary + spike-in)
//   5.  Align reads to genome (Bowtie2)
//   6.  Generate coverage tracks (bedGraph/BigWig)
//   7.  Quantify reads per gene
//   8.  Normalize coverage tracks (CPM/siCPM)
//   9.  Detect divergent transcription (edge-to-edge distance)
//   10. Assign signal to functional regions
//   11. Calculate polymerase occupancy metrics
//   12. Summarize polymerase metrics
//   13. Quality control aligned reads
//   14. Generate per-sample reports
//   15. Combine reports into cohort
//
// ============================================================================

// ============================================================================
// PARAMETER DEFAULTS (top-level param declarations — allowed by strict parser)
// Complex/nested param defaults and all statements live inside workflow TrackTx.
// ============================================================================

params.reports_plots    = params.reports_plots    ?: 0
params.conda_norm       = params.conda_norm       ?: null
params.conda_pol        = params.conda_pol        ?: null

// ============================================================================
// TOP-LEVEL HELPER FUNCTION
// Must be declared at top level (not inside a workflow) in strict syntax.
// ============================================================================

// Resolve local FASTQ path: use as-is if absolute, else relative to projectDir
def resolveLocalPath(path) {
  if (!path?.trim()) return null
  def p = path.trim()
  def f = new File(p)
  return f.isAbsolute() ? file(p) : file("${projectDir}/${p}")
}

// Resolve samplesheet input file path; returns File or null
def resolveSamplesheetPath(p, projectDir) {
  if (!p?.trim()) return null
  def s = p.trim()
  def f = new File(s)
  return f.isAbsolute() ? f : new File(projectDir.toString(), s)
}

// Sanitize a user-supplied custom genome/spike-in id to safe path characters
// only, since this becomes part of a storeDir path verbatim. Defined as a
// top-level function (not a workflow-block closure) -- Nextflow's script
// parser v2 fails to resolve closures assigned inside a workflow block when
// they're later invoked with call syntax (false "not defined" compile error).
def sanitizeGenomeId(raw) {
  return GenomeId.sanitize(raw)
}

// ============================================================================
// MODULE IMPORTS
// Paths inlined (def MOD = ... was a top-level statement, not allowed in strict)
// ============================================================================

include { validateParameters; paramsSummaryLog                      } from 'plugin/nf-schema'
include { capture_tool_versions                                     } from './modules/00_capture_tool_versions.nf'
include { download_genome_annotations                               } from './modules/01_download_genome_annotations.nf'
include { download_sra_samples                                      } from './modules/02_download_sra_samples.nf'
include { preprocess_and_quality_filter_reads                       } from './modules/03_preprocess_and_quality_filter_reads.nf'
include { download_genome_and_build_alignment_index as build_index  } from './modules/04_download_genome_and_build_alignment_index.nf'
include { download_genome_and_build_alignment_index as spike_index  } from './modules/04_download_genome_and_build_alignment_index.nf'
include { align_reads_to_genome                                     } from './modules/05_align_reads_to_genome.nf'
include { check_and_merge_replicates                                } from './modules/05b_check_and_merge_replicates.nf'
include { generate_coverage_tracks                                  } from './modules/06_generate_coverage_tracks.nf'
include { quantify_reads_per_gene                                   } from './modules/07_quantify_reads_per_gene.nf'
include { normalize_coverage_tracks                                 } from './modules/08_normalize_coverage_tracks.nf'
include { detect_divergent_transcription                            } from './modules/09_detect_divergent_transcription.nf'
include { assign_signal_to_functional_regions                       } from './modules/10_assign_signal_to_functional_regions.nf'
include { calculate_polymerase_occupancy_metrics                    } from './modules/11_calculate_polymerase_occupancy_metrics.nf'
include { calculate_polymerase_occupancy_metrics as pol_metrics_per_replicate } from './modules/11_calculate_polymerase_occupancy_metrics.nf'
include { collect_pol_metrics_per_replicate                         } from './modules/11b_collect_pol_metrics_per_replicate.nf'
include { summarize_polymerase_metrics                              } from './modules/12_summarize_polymerase_metrics.nf'
include { quality_control_aligned_reads                             } from './modules/13_quality_control_aligned_reads.nf'
include { generate_per_sample_reports                               } from './modules/14_generate_per_sample_reports.nf'
include { combine_reports_into_cohort                               } from './modules/15_combine_reports_into_cohort.nf'
include { cohort_multiqc; cohort_deeptools_qc; cohort_igv_session; cohort_runon_efficiency } from './modules/16_cohort_qc_and_viz.nf'

// ============================================================================
// MAIN WORKFLOW
// ============================================================================

workflow {

  // ── Nested param defaults (complex/conditional — must live inside workflow) ─

  def _qcParams  = params.qc  instanceof Map ? params.qc  : [:]
  def _polParams = params.pol instanceof Map ? params.pol : [:]

  // ── Help message ───────────────────────────────────────────────────────────

  if (params.help) {
    log.info """
    ════════════════════════════════════════════════════════════════════════
    TrackTx Pipeline — PRO-seq Nascent RNA Analysis
    ════════════════════════════════════════════════════════════════════════

    Usage:
      nextflow run main.nf -profile docker \\
        --samplesheet samples.csv \\
        --reference_genome hg38 \\
        --output_dir results/

    Required Parameters:
      --samplesheet <CSV>           Samplesheet with sample metadata
      --reference_genome <ID>       Reference genome (hg38, mm39, or 'other')
      --output_dir <DIR>            Output directory path

    Optional Parameters:
      --paired_end                  Enable paired-end mode (default: false)
      --sample_source <srr|local>   Sample source (default: local)
      --spikein_genome <ID>         Spike-in genome (optional)
      --genome_fasta <FASTA>        Custom genome (if reference_genome=other)
      --spikein_fasta <FASTA>       Custom spike-in (if spikein_genome=other)
      --debug                       Enable debug logging
      --verbose                     Enable step-by-step progress logging

    Profiles:
      -profile docker               Use Docker containers
      -profile conda                Use Conda environments
      -profile local                Local execution

    For detailed documentation, see README.md
    ════════════════════════════════════════════════════════════════════════
    """.stripIndent()
    exit 0
  }

  // ── Startup banner ─────────────────────────────────────────────────────────

  def TIMESTAMP_START = new Date().format("yyyy-MM-dd HH:mm:ss")

  log.info """
════════════════════════════════════════════════════════════════════════
TrackTx Pipeline Launch
════════════════════════════════════════════════════════════════════════
Started:          ${TIMESTAMP_START}
Output directory: ${params.output_dir}
Samplesheet:      ${params.samplesheet}
Reference genome: ${params.reference_genome}
Paired-end mode:  ${params.paired_end ?: false}
Sample source:    ${params.sample_source ?: 'local'}
Spike-in genome:  ${params.spikein_genome ?: 'None'}
Debug mode:       ${params.debug ?: false}
════════════════════════════════════════════════════════════════════════
""".stripIndent()

  // ── Parameter validation ───────────────────────────────────────────────────

  // Schema-level check first (typos/wrong types on the ~25 flags a user
  // actually types). Skipped only under conda_server: its plugin loader
  // creates a symlink under .nextflow/plr/ in the launch directory, which
  // fails with "Operation not supported" on that mount (SMB/CIFS, no
  // symlink support). Every other profile keeps this check. The
  // hand-written checks below remain the source of truth for conditional
  // business rules (e.g. reference_genome=other requiring custom_genome_id)
  // that a static schema expresses far less clearly than a plain error.
  if (!(workflow.profile ?: '').split(',')*.trim().contains('conda_server')) {
    validateParameters()
  }

  if (!params.output_dir) {
    error "PIPELINE | ERROR | Missing required parameter: --output_dir"
  }
  if (!params.samplesheet) {
    error "PIPELINE | ERROR | Missing required parameter: --samplesheet"
  }
  if (!params.reference_genome) {
    error "PIPELINE | ERROR | Missing required parameter: --reference_genome"
  }
  if (params.reference_genome == 'other' && !params.genome_fasta) {
    error "PIPELINE | ERROR | When reference_genome=other, must provide --genome_fasta"
  }
  // A custom ('other') reference genome used to collapse every dataset down
  // to the literal id 'custom' everywhere below -- harmless while only one
  // dataset at a time ever used 'other', but two different 'other' genomes
  // (e.g. maize vs. E. coli, both reference_genome='other') share nothing
  // that distinguishes them, and modules 01/04's storeDir caching is keyed
  // on exactly this id: the second such dataset to run would silently
  // reuse the first's genome, Bowtie2 index, and gene catalog (Nextflow's
  // storeDir skips re-executing a process whenever its declared outputs
  // already exist at that path -- it never inspects the actual input, and
  // this persists across separate `nextflow run` invocations, not just
  // within one). Requiring an explicit, unique name -- same
  // required-when-other pattern as --genome_fasta just above -- fails fast
  // at validation time instead of silently defaulting, and gives the cache
  // directory a human-readable name (assets/references/custom_ecoli_asm584v2/)
  // instead of an opaque one.
  if (params.reference_genome == 'other' && !params.custom_genome_id?.toString()?.trim()) {
    error "PIPELINE | ERROR | When reference_genome=other, must provide --custom_genome_id -- a short, unique name for this genome (e.g. 'ecoli_ASM584v2'). Used as the cache/output directory name so distinct custom genomes never collide; every 'other' dataset needs its own value."
  }
  if (params.spikein_genome == 'other' && !params.spikein_fasta) {
    error "PIPELINE | ERROR | When spikein_genome=other, must provide --spikein_fasta"
  }
  if (params.spikein_genome == 'other' && !params.custom_spikein_id?.toString()?.trim()) {
    error "PIPELINE | ERROR | When spikein_genome=other, must provide --custom_spikein_id -- a short, unique name for this spike-in genome, same reasoning as --custom_genome_id above."
  }

  // Sanitized to safe path characters only (see sanitizeGenomeId, defined
  // above with the other top-level helpers); prefixed so a custom id can
  // never collide with a real named-genome cache directory (e.g. someone
  // naming their custom genome "mm10").
  def customGenomeId = params.reference_genome == 'other'
    ? "custom_${sanitizeGenomeId(params.custom_genome_id)}"
    : null
  def customSpikeinId = params.spikein_genome == 'other'
    ? "custom_spike_${sanitizeGenomeId(params.custom_spikein_id)}"
    : null

  // Validate samplesheet exists (resolve relative paths from projectDir)
  def samplesheetPath = params.samplesheet?.trim()
  def samplesheetFile = (samplesheetPath && new File(samplesheetPath).isAbsolute())
    ? file(samplesheetPath)
    : file("${projectDir}/${samplesheetPath ?: 'samplesheet.csv'}")
  if (!samplesheetFile.exists()) {
    error "PIPELINE | ERROR | Samplesheet not found: ${params.samplesheet}"
  }

  def samplesheetLines = samplesheetFile.readLines()
  def dataRows         = samplesheetLines.drop(1).findAll { row -> row.trim() }
  if (dataRows.isEmpty()) {
    error "PIPELINE | ERROR | Samplesheet has no data rows. Expected format: sample,condition,timepoint,replicate,file1,file2"
  }

  // Fail-fast: validate input files exist for local samples.
  // Skipped under `-preview`, which never reads process inputs -- a preview
  // run against real params (e.g. the CI structural-dry-run job) shouldn't
  // require the referenced fastq.gz fixtures to actually be on disk.
  if (params.sample_source != 'srr' && !workflow.preview) {
    def header   = samplesheetLines[0]?.split(',')?.collect { col -> col.trim() }
    def sampleIdx = header?.findIndexOf { col -> col?.toLowerCase() == 'sample' }
    def file1Idx  = header?.findIndexOf { col -> col?.toLowerCase() == 'file1' }
    def file2Idx  = header?.findIndexOf { col -> col?.toLowerCase() == 'file2' }
    if (sampleIdx != null && sampleIdx >= 0 && file1Idx != null && file1Idx >= 0) {
      def missing = []
      dataRows.eachWithIndex { line, _i ->
        def cols   = line.split(',', -1).collect { col -> col?.trim() }
        def sample = cols.size() > sampleIdx ? cols[sampleIdx] : ''
        def f1 = cols.size() > file1Idx ? resolveSamplesheetPath(cols[file1Idx], projectDir) : null
        def f2 = (params.paired_end && file2Idx != null && file2Idx >= 0 && cols.size() > file2Idx)
          ? resolveSamplesheetPath(cols[file2Idx], projectDir) : null
        if (f1 && !f1.exists()) missing << "${sample}: file1 not found: ${f1}"
        if (f2 && !f2.exists()) missing << "${sample}: file2 not found: ${f2}"
      }
      if (!missing.isEmpty()) {
        error """PIPELINE | ERROR | Input files not found (${missing.size()} issue(s)).
Fix paths in samplesheet or ensure files exist before running.

Missing/not found:
${missing.take(10).join('\n')}${missing.size() > 10 ? '\n... and ' + (missing.size() - 10) + ' more' : ''}

Expected format: sample,condition,timepoint,replicate,file1,file2
Paths are relative to: ${projectDir}"""
      }
    }
  }

  if (params.verbose) log.info "PIPELINE | VALIDATE | Parameter validation complete"
  if (params.verbose) log.info "PIPELINE | IMPORT | All modules loaded successfully"

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 0: Record Tool Versions (provenance, no upstream dependencies)
  // ══════════════════════════════════════════════════════════════════════════

  capture_tool_versions()

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 1: Download Annotations
  // ══════════════════════════════════════════════════════════════════════════

  // Fail fast if a custom GTF path was supplied but does not exist. (Module 01
  // consumes params.gtf_path internally when reference_genome='other'; checking
  // here is cheaper than failing deep inside a task.)
  if (params.gtf_path?.trim()) {
    file(params.gtf_path, checkIfExists: true)
  }

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 1 | Download Genome Annotations"
    log.info "-".multiply(80)
  }

  download_genome_annotations()

  def gtf_ch   = download_genome_annotations.out.gtf
  def genes_ch = download_genome_annotations.out.genes
  def tss_ch   = download_genome_annotations.out.tss
  def tes_ch   = download_genome_annotations.out.tes

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 2: Parse Samplesheet
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 2 | Parse Samplesheet"
    log.info "-".multiply(80)
    log.info "STEP 2 | INPUT | File: ${params.samplesheet}"
  }

  def samples_ch = channel
    .fromPath(samplesheetFile)
    .splitCsv(header: true)
    .toList()
    .flatMap { rows ->
      // Two-pass: some samplesheets put the SAME sample+replicate on multiple
      // rows to mean "one library split across lanes" (see e.g.
      // drosophila_S2_duarte2016.csv), expecting TrackTx to combine them.
      // "${sample}_r${replicate}" alone collapses those rows to one sample_id,
      // which made align_reads_to_genome emit two different BAMs under the
      // exact same filename -> Nextflow input file name collision in
      // check_and_merge_replicates. Give lane-duplicate rows a unique
      // "_lN" suffix so each gets its own file; check_and_merge_replicates
      // (grouped by condition+timepoint) then merges them like any other
      // multi-replicate group. Samplesheets with no duplicates are unaffected
      // (sample_id stays exactly "${sample}_r${replicate}").
      Closure<String> baseIdOf = { row -> "${row.sample}_r${row.replicate ?: 1}".toString() }
      def counts = [:].withDefault { 0 }
      rows.each { row -> counts[baseIdOf.call(row)] += 1 }
      def seen = [:].withDefault { 0 }
      rows.collect { row ->
        if (!row.sample || !row.file1) {
          error "STEP 2 | ERROR | Samplesheet row missing 'sample' or 'file1': ${row}"
        }
        if (params.sample_source != 'srr' && params.paired_end && !row.file2) {
          error "STEP 2 | ERROR | Paired-end mode requires 'file2' for sample ${row.sample}"
        }
        def baseId = baseIdOf.call(row)
        seen[baseId] += 1
        def sample_id = counts[baseId] > 1 ? "${baseId}_l${seen[baseId]}" : baseId
        def reads = (params.sample_source == 'srr')
          ? [row.file1.trim(), row.file2?.trim()]
          : (params.paired_end
              ? [resolveLocalPath(row.file1), resolveLocalPath(row.file2)]
              : [resolveLocalPath(row.file1)])
        tuple(
          sample_id,
          reads,
          (row.treatment ?: row.condition ?: row.sample) ?: '',
          row.timepoint ?: '',
          row.replicate ?: 1
        )
      }
    }
    .tap { samples_for_count }

  samples_for_count.count().subscribe { count ->
    if (count == 0) {
      error "PIPELINE | ERROR | No samples parsed from samplesheet. Check column names (sample, file1), delimiter (comma), and encoding (UTF-8)."
    }
    if (params.verbose) log.info "STEP 2 | COMPLETE | Loaded ${count} samples from samplesheet"
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 3: Download SRR Data (optional)
  // ══════════════════════════════════════════════════════════════════════════

  def prepared_input_ch    = null
  def preexisting_clean_ch = channel.empty()

  if (params.sample_source == 'srr') {
    if (params.verbose) {
      log.info "-".multiply(80)
      log.info "STEP 3 | Download SRR Data from NCBI"
      log.info "-".multiply(80)
    }

    def isPairedEnd = params.paired_end ? true : false
    def outputDir   = params.output_dir.toString()

    // storeDir cache location for raw SRA FASTQs (must mirror the storeDir
    // closure in modules/02_download_sra_samples.nf).
    def sraCacheDir = params.get('sra_cache_dir')
        ? "${params.get('sra_cache_dir')}"
        : ((params.get('publish_sra_fastq')?.toString() != 'false')
            ? "${outputDir}/00_sra_cache"
            : "${outputDir}/.sra_cache")

    // Already-preprocessed samples are NOT short-circuited here: module 03 has a
    // stamped storeDir (see lib/Stamp.groovy), so an unchanged sample is skipped
    // there and re-emits its stored trimmed FASTQs. Bypassing the module from
    // here would hand align a different input path and defeat its cache key.
    //
    // Split samples whose raw FASTQs are already in the storeDir cache from those
    // that still need downloading. A fully-stored storeDir task is SKIPPED and
    // does NOT re-emit its outputs (Nextflow behaviour), which would close the
    // downstream channel empty and deadlock the DAG. So we build the input tuple
    // for cached samples directly from disk and only run download_sra_samples for
    // the ones actually missing.
    def by_cache = samples_ch.branch { item ->
      def srr = item[1][0]
      def r1c = file("${sraCacheDir}/${srr}/${srr}_R1.fastq")
      cached:         r1c.exists() && r1c.size() > 0
      needs_download: true
    }

    def cached_input_ch = by_cache.cached.map { sid, reads, c, t, r ->
      def srr = reads[0]
      def r1  = file("${sraCacheDir}/${srr}/${srr}_R1.fastq")
      def r2  = file("${sraCacheDir}/${srr}/${srr}_R2.fastq")
      if (params.verbose) log.info "STEP 3 | CACHE | ${sid}: raw FASTQs found in ${sraCacheDir}/${srr} — skipping download"
      tuple(sid, [r1, r2].findAll { it.exists() }, c, t, r)
    }

    download_sra_samples(
      by_cache.needs_download.map { sid, reads, c, t, r ->
        tuple(sid, reads[0], c, t, r, isPairedEnd)
      }
    )

    def downloaded_input_ch = download_sra_samples.out[0].map { sid, fq1, fq2, c, t, r ->
      if (params.verbose) log.info "STEP 3 | DOWNLOAD | ${sid} complete"
      tuple(sid, [file(fq1), file(fq2)].findAll(), c, t, r)
    }

    prepared_input_ch = cached_input_ch.mix(downloaded_input_ch)


  } else {
    if (params.verbose) {
      log.info "-".multiply(80)
      log.info "STEP 3 | Using Local FASTQ Files"
      log.info "-".multiply(80)
    }
    prepared_input_ch = samples_ch
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 4: Preprocess and Clean Input Reads
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 4 | Preprocess Input Reads"
    log.info "-".multiply(80)
    log.info "STEP 4 | CONFIG | Mode: ${params.paired_end ? 'Paired-end' : 'Single-end'}"
  }

  def (preprocessed_clean_ch, _fastqc_ch) = preprocess_and_quality_filter_reads(
    prepared_input_ch,
    channel.value(params.paired_end ? 'PE' : 'SE')
  )

  def clean_fastq_ch = preprocessed_clean_ch.mix(preexisting_clean_ch)

  clean_fastq_ch.subscribe { sid, _r1, _r2opt, _cond, _time, _rep ->
    if (params.verbose) log.info "STEP 4 | CLEAN | ${sid} preprocessing complete"
  }

  // Create sentinel files for SE mode / missing tracks
  def assetsDir       = params.assets_dir ?: "${projectDir}/assets"
  new File(assetsDir).mkdirs()

  def noR2Path        = "${assetsDir}/NO_R2.fastq"
  def noBGPath        = "${assetsDir}/EMPTY.bedgraph"
  def noBGPosPath     = "${assetsDir}/EMPTY_POS.bedgraph"
  def noBGNegPath     = "${assetsDir}/EMPTY_NEG.bedgraph"
  def noBG5pPosPath   = "${assetsDir}/EMPTY_5P_POS.bedgraph"
  def noBG5pNegPath   = "${assetsDir}/EMPTY_5P_NEG.bedgraph"
  def noBGAm5pPosPath = "${assetsDir}/EMPTY_AM5P_POS.bedgraph"
  def noBGAm5pNegPath = "${assetsDir}/EMPTY_AM5P_NEG.bedgraph"
  def noSpikeFaPath   = "${assetsDir}/EMPTY_SPIKE.fa"
  def noSpikeIdxPath  = "${assetsDir}/EMPTY_SPIKE_INDEX.fa"
  def noGenomeFaPath  = "${assetsDir}/NO_GENOME.fa"
  def noConcordancePath = "${assetsDir}/NO_CONCORDANCE"
  def noFilePath         = "${assetsDir}/NO_FILE"

  [noR2Path, noBGPath, noBGPosPath, noBGNegPath,
   noBG5pPosPath, noBG5pNegPath, noBGAm5pPosPath, noBGAm5pNegPath,
   noSpikeFaPath, noSpikeIdxPath, noGenomeFaPath,
   noConcordancePath, noFilePath].each { path ->
    if (!new File(path).exists()) new File(path).text = ''
  }
  new File(noSpikeFaPath).text  = ">none\nN\n"
  new File(noSpikeIdxPath).text = ">none_index\nN\n"

  def clean_fastq_with_r2 = clean_fastq_ch.map { sid, r1, r2opt, c, t, r ->
    def r2_file = (r2opt && file(r2opt).exists() && file(r2opt).size() > 0)
      ? file(r2opt)
      : file(noR2Path)
    tuple(sid, r1, r2_file, c, t, r)
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 5: Build Genome Indices
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 5 | Build Bowtie2 Indices"
    log.info "-".multiply(80)
  }

  def localReferenceFa = file("${projectDir}/genomes/${params.reference_genome}.fa")
  def reference_fa = params.reference_genome == 'other'
    ? file(params.genome_fasta)
    : (localReferenceFa.exists() ? localReferenceFa : file(noGenomeFaPath))

  if (params.verbose) log.info "STEP 5 | INDEX | Primary genome: ${params.reference_genome}"

  build_index(
    channel.value(tuple(
      params.reference_genome == 'other' ? customGenomeId : params.reference_genome,
      params.reference_genome == 'other' ? 'custom' : 'ucsc',
      reference_fa
    ))
  )

  def ref_meta_ch = build_index.out.ref_meta
  def ref_idx_ch  = build_index.out.index_files
  def genome_sizes_ch = build_index.out.genome_sizes

  if (params.verbose) log.info "STEP 5 | INDEX | Primary genome index built"

  def noSpikeFa  = file(noSpikeFaPath)
  def noSpikeIdx = file(noSpikeIdxPath)
  def spike_meta_ch = channel.value(tuple('none', 'none', noSpikeFa))
  def spike_idx_ch  = channel.value(noSpikeIdx)

  if (params.spikein_genome && params.spikein_genome != 'None') {
    if (params.verbose) log.info "STEP 5 | INDEX | Spike-in genome: ${params.spikein_genome}"

    def localSpikeFa = file("${projectDir}/genomes/${params.spikein_genome}.fa")
    def spike_fa = params.spikein_genome == 'other'
      ? file(params.spikein_fasta)
      : (localSpikeFa.exists() ? localSpikeFa : file(noGenomeFaPath))

    spike_index(
      channel.value(tuple(
        params.spikein_genome == 'other' ? customSpikeinId : params.spikein_genome,
        params.spikein_genome == 'other' ? 'custom' : 'ucsc',
        spike_fa
      ))
    )

    spike_meta_ch = spike_index.out.ref_meta
    spike_idx_ch  = spike_index.out.index_files

    if (params.verbose) log.info "STEP 5 | INDEX | Spike-in index built"
  } else {
    if (params.verbose) log.info "STEP 5 | INDEX | No spike-in genome specified (using placeholder)"
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 6: Alignment
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 6 | Align Reads with Bowtie2"
    log.info "-".multiply(80)
    log.info "STEP 6 | CONFIG | Mode: ${params.paired_end ? 'Paired-end' : 'Single-end'}"
  }

  // Library-type-derived processing (null params auto-derive; see nextflow.config).
  //   proseq → revcomp R1, 3' signal end;  groseq → no revcomp, 5' signal end.
  // Robust bool: YAML gives a real Boolean; CLI (--revcomp_r1 false) gives the
  // String "false" (which `as boolean` would wrongly treat as true).
  def _rc = params.revcomp_r1
  def revcompR1 = (_rc == null) ? (params.library_type != 'groseq')
                  : (_rc instanceof Boolean ? _rc
                     : (_rc.toString().trim().toLowerCase() in ['true','1','yes','on']))
  def signalEnd = (params.signal_end ?: (params.library_type == 'groseq' ? '5p' : '3p'))
                    .toString().toLowerCase()
  if (params.verbose) log.info "STEP 6 | CONFIG | library_type=${params.library_type} | revcomp_r1=${revcompR1} | signal_end=${signalEnd}"

  align_reads_to_genome(
    clean_fastq_with_r2,
    ref_meta_ch,
    ref_idx_ch,
    spike_meta_ch,
    spike_idx_ch,
    params.paired_end ?: false,
    revcompR1,
    (params.align?.multimap_k ?: 0) as int
  )

  def aligned_ch = align_reads_to_genome.out[0]

  aligned_ch.subscribe { sid, _bam, _allbam, _spike, _cond, _time, _rep ->
    if (params.verbose) log.info "STEP 6 | ALIGN | ${sid} alignment complete"
  }

  // ──────────────────────────────────────────────────────────────────────────
  // STEP 6c: Collect the GENUINE bowtie2 alignment rates into one run-level table
  //
  // The per-sample QC JSON computes "mapped_reads" from the already-filtered BAM,
  // so its map rate is ~100% and not the true overall alignment rate. The real
  // numbers live in each replicate's aligner_summary.tsv (from bowtie2). Gather
  // them, tagged with sample identity, into a single glanceable TSV.
  // ──────────────────────────────────────────────────────────────────────────
  align_reads_to_genome.out.align_summary_tagged
    .map { sid, summ, c, t, r ->
      def m = [:]
      try {
        file(summ).readLines().each { ln ->
          def p = ln.split('\t')
          if (p.size() == 2) m[p[0]] = p[1]
        }
      } catch (Exception e) {
        // Leave the row's fields blank (NA) rather than failing the whole run,
        // but log it so a systematically unreadable summary doesn't go unnoticed.
        log.warn "STEP 6c | Could not parse alignment summary for sample=${sid}: ${e.message}"
      }
      // Use genome_overall_aln_rate_pct (the REAL bowtie2 rate), not
      // genome_map_rate_pct (post-filter, always ~100%). spike_fraction_pct =
      // spike-mapped / genome-mapped × 100 — a real Drosophila spike-in is
      // typically 0.2–5% in this cohort; below norm.spike_min_fraction_pct
      // (0.1%) it is cross-mapping noise and siCPM normalization is not trustworthy.
      // PE note: both counts are per-read-RECORD (genome primary flagstat counts
      // both mates; spike is SE-aligned on the unaligned mates), so the ratio is
      // dimensionally consistent in PE — do NOT "halve" it for paired-end.
      def gmap = (m['genome_mapped_reads'] ?: '').isInteger() ? (m['genome_mapped_reads'] as long) : 0L
      def smap = (m['spike_mapped_reads'] ?: '').isInteger() ? (m['spike_mapped_reads'] as long) : 0L
      def spikeFrac = (gmap > 0) ? (smap / (gmap as double)) * 100.0 : null
      [sid: sid, c: c.toString(), t: t.toString(), r: r.toString(),
       total: (m['genome_total_reads'] ?: 'NA'), gmap: gmap,
       rate: (m['genome_overall_aln_rate_pct'] ?: 'NA'), smap: smap, frac: spikeFrac]
    }
    .toList()
    .map { rows ->
      rows = rows.sort { it.sid }
      // Per-replicate factors, same convention as module 08's merged-track factors:
      //   cpm_factor   = 1e6 / genome reads
      //   sicpm_factor = (control_spike / sample_spike) x (1e6 / control_genome), control =
      //                  the pooled control_label condition (0 if no spike or no control).
      // spike_flag: LOW (< norm.spike_min_fraction_pct, likely no real spike-in),
      //             SPREAD (replicates of one condition differ >3x in spike fraction), OK, NA.
      def minPct = (params.norm?.spike_min_fraction_pct ?: 0.1) as double
      def ctl = (params.control_label ?: '').toString().trim().toLowerCase()
      def ctlRows = rows.findAll { it.c.trim().toLowerCase() == ctl && it.smap > 0 && it.gmap > 0 }
      def ctlSpike = ctlRows.sum { it.smap } ?: 0L
      def ctlGmap  = ctlRows.sum { it.gmap } ?: 0L
      def groups = rows.groupBy { "${it.c}|${it.t}" }
      def spread = groups.findAll { k, v ->
        def f = v.findAll { it.frac != null && it.frac > 0 }.collect { it.frac }
        f.size() >= 2 && f.max() / f.min() > 3.0
      }.keySet()
      def lines = rows.collect { x ->
        def cpm = x.gmap > 0 ? 1.0e6 / x.gmap : 0.0
        def si  = (ctlSpike > 0 && ctlGmap > 0 && x.smap > 0) ? (ctlSpike / (x.smap as double)) * (1.0e6 / ctlGmap) : 0.0
        def flag = (x.frac == null || x.smap == 0) ? 'NA' : (x.frac < minPct ? 'LOW' : (spread.contains("${x.c}|${x.t}".toString()) ? 'SPREAD' : 'OK'))
        [x.sid, x.c, x.t, x.r, x.total, x.gmap, x.rate, x.smap,
         x.frac == null ? 'NA' : String.format(Locale.US, '%.3f', x.frac),
         String.format(Locale.US, '%.10f', cpm), String.format(Locale.US, '%.10f', si), flag].join('\t')
      }
      def lowSamples = rows.findAll { it.frac != null && it.frac < minPct && it.smap > 0 }.collect { it.sid }
      if (lowSamples) log.warn "STEP 6c | SPIKE-IN | spike fraction < ${minPct}% in ${lowSamples.size()} sample(s) (${lowSamples.take(4).join(', ')}${lowSamples.size() > 4 ? ', ...' : ''}): likely cross-mapping noise, not a real spike-in; siCPM is not trustworthy. If this library has no spike-in, set spikein_genome: null and norm.emit_sicpm: false."
      if (spread) log.warn "STEP 6c | SPIKE-IN | replicates differ >3x in spike fraction within: ${spread.join(', ')} (see spike_flag in 02_alignments/alignment_rates_summary.tsv); spike-in factors for these conditions are noisy."
      def header = 'sample_id\tcondition\ttimepoint\treplicate\tgenome_total_reads\tgenome_mapped_reads\tgenome_overall_aln_rate_pct\tspike_mapped_reads\tspike_fraction_pct\tcpm_factor\tsicpm_factor\tspike_flag'
      ([header] + lines).join('\n') + '\n'
    }
    .collectFile(
      name:     'alignment_rates_summary.tsv',
      storeDir: "${params.output_dir}/02_alignments",
      newLine:  false
    )

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 6b: Replicate Concordance Check & BAM Merging (optional)
  // ══════════════════════════════════════════════════════════════════════════

  if (params.replicates?.merge == true) {
    if (params.verbose) {
      log.info "-".multiply(80)
      log.info "STEP 6b | Replicate Concordance Check & BAM Merging"
      log.info "-".multiply(80)
      log.info "STEP 6b | CONFIG | Method: ${params.replicates?.concordance_method ?: 'pearson'}"
      log.info "STEP 6b | CONFIG | Threshold: ${params.replicates?.concordance_min ?: 0.9}"
    }

    def merge_input_ch = aligned_ch
      .map { sid, filt_bam, all_bam, spike_bam, c, t, _r ->
        tuple(c, t, sid, filt_bam, all_bam, spike_bam ?: file('NO_SPIKE'))
      }
      .groupTuple(by: [0, 1])

    check_and_merge_replicates(merge_input_ch)

    def merged_aligned_ch = check_and_merge_replicates.out.merged_bams
      .map { cond, tpt, filt_bam, all_bam, spike_bam ->
        // spike_bam is always a real, existing BAM here (a genuine merge, or
        // the empty-but-valid placeholder module 05b touches when no sample
        // in the group had spike-in reads) -- never null. generate_coverage_tracks
        // declares this as a required `path` input it never even reads, so a
        // null here would break every merged-replicate run at that module;
        // keep this uniform with passthrough_aligned_ch below, which never nulls it.
        def merged_sid = "${cond}_${tpt}_merged".toString().replaceAll(/[^a-zA-Z0-9_-]/, '_')
        tuple(merged_sid, filt_bam, all_bam, spike_bam, cond, tpt, 0)
      }

    def passthrough_aligned_ch = check_and_merge_replicates.out.passthrough_bams
      .map { cond, tpt, filt_bams, all_bams, spike_bams ->
        [filt_bams].flatten().withIndex().collect { bam, i ->
          def allbam   = [all_bams].flatten()[i]
          def spikebam = [spike_bams].flatten()[i]
          def sid = bam.name.replaceAll(/\.bam$/, '')
          tuple(sid, bam, allbam, spikebam, cond, tpt, i + 1)
        }
      }
      .flatMap()

    aligned_ch = merged_aligned_ch.mix(passthrough_aligned_ch)

    check_and_merge_replicates.out.concordance_report
      .collectFile(
        name:     'concordance_report.tsv',
        storeDir: "${params.output_dir}/02_alignments/_merged",
        keepHeader: true,
        newLine:    false
      )

    aligned_ch.subscribe { sid, _bam, _allbam, _spike, _cond, _time, _rep ->
      if (params.verbose) log.info "STEP 6b | MERGE | ${sid} ready for track generation"
    }
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 7: Generate Coverage Tracks
  // ══════════════════════════════════════════════════════════════════════════
  
  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 7 | Generate Coverage Tracks"
    log.info "-".multiply(80)
  }

  def genome_fa_ch = ref_meta_ch.map { _id, _prov, fa -> fa }

  def tracks_input_ch = aligned_ch.map { sid, filt_bam, _all_bam, spike_bam, c, t, r ->
    tuple(sid, filt_bam, spike_bam, c, t, r)
  }

  def allmap_bam_ch = aligned_ch.map { _sid, _filt_bam, all_bam, _spike_bam, _c, _t, _r ->
    all_bam
  }

  generate_coverage_tracks(
    tracks_input_ch,
    genome_fa_ch,
    channel.value(params.paired_end ? 'true' : 'false'),
    allmap_bam_ch
  )

  def bw3p_pair_ch     = generate_coverage_tracks.out.bw3p_pair
  def bw5p_pair_ch     = generate_coverage_tracks.out.bw5p_pair
  def allmap3p_pair_ch = generate_coverage_tracks.out.allmap3p_pair
  def allmap5p_pair_ch = generate_coverage_tracks.out.allmap5p_pair
  def tracks_ch        = generate_coverage_tracks.out.track_tuple
  def dedup_stats_ch   = generate_coverage_tracks.out.dedup_stats

  tracks_ch.subscribe { sid, _fb, _sb, _p3, _n3, _p5, _n5, _cond, _time, _rep ->
    if (params.verbose) log.info "STEP 7 | TRACKS | ${sid} → 3' tracks generated"
  }

  if (params.debug) {
    tracks_ch.view { sid, _fb, _sb, p3, n3, p5, n5, _c, _t, _r ->
      "DEBUG | TRACKS | ${sid} | 3p: ${p3}, ${n3} | 5p: ${p5 ?: 'N/A'}, ${n5 ?: 'N/A'}"
    }
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 8: Collect Read Counts
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 8 | Collect Read Counts"
    log.info "-".multiply(80)
  }

  def counts_tsvs = quantify_reads_per_gene(
    aligned_ch.map { sid, filt_bam, all_bam, spike_bam, c, t, r ->
      tuple(sid, filt_bam, all_bam, spike_bam ?: '-', c, t, r)
    }
  )

  def counts_master = counts_tsvs.counts
    .map { _sid, tsv, _c, _t, _r -> tsv }
    .collectFile(
      name:      'counts_master.tsv',
      storeDir:  "${params.output_dir}/04_counts",
      keepHeader: true,
      newLine:    true
    )

  counts_master.subscribe { f ->
    if (params.verbose) log.info "STEP 8 | COMPLETE | Master counts file: ${f}"
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 9: Normalize Tracks
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 9 | Normalize Tracks"
    log.info "-".multiply(80)
  }

  def norm_main_kv = tracks_ch.map { sid, _bam, _spk, p3, n3, p5, n5, c, t, r ->
    def p3_file = file(p3)
    def n3_file = file(n3)
    def p5_file = (p5 && file(p5).exists() && file(p5).size() > 0) ? file(p5) : file(noBG5pPosPath)
    def n5_file = (n5 && file(n5).exists() && file(n5).size() > 0) ? file(n5) : file(noBG5pNegPath)
    tuple(sid, tuple(p3_file, n3_file, p5_file, n5_file, c, t, r))
  }

  def norm_allmap3_kv = allmap3p_pair_ch.map { sid, ap3, an3, _bwp, _bwn, _c, _t, _r ->
    tuple(sid, tuple(file(ap3), file(an3)))
  }

  def norm_allmap5_kv = allmap5p_pair_ch.map { sid, ap5, an5, _bwp, _bwn, _c, _t, _r ->
    def ap5_file = (ap5 && file(ap5).exists() && file(ap5).size() > 0) ? file(ap5) : file(noBGAm5pPosPath)
    def an5_file = (an5 && file(an5).exists() && file(an5).size() > 0) ? file(an5) : file(noBGAm5pNegPath)
    tuple(sid, tuple(ap5_file, an5_file))
  }

  def norm_input_ch = norm_main_kv
    .join(norm_allmap3_kv)
    .join(norm_allmap5_kv)
    .combine(counts_master)
    .combine(genes_ch)
    .map { sid, main_data, allmap3_data, allmap5_data, cm, genes ->
      def (p3, n3, p5, n5, c, t, r) = main_data
      def (ap3, an3) = allmap3_data
      def (ap5, an5) = allmap5_data
      tuple(sid, p3, n3, p5, n5, ap3, an3, ap5, an5, c, t, r, cm, genes)
    }

  normalize_coverage_tracks(norm_input_ch, genome_fa_ch)

  def norm_tracks_ch  = normalize_coverage_tracks.out.norm_tuple
  def norm_factors_ch = norm_tracks_ch.map { sid, _p3, _n3, nf, c, t, r ->
    tuple(sid, nf, c, t, r)
  }

  norm_tracks_ch.subscribe { sid, _p3, _n3, _nf, _cond, _time, _rep ->
    if (params.verbose) log.info "STEP 9 | NORMALIZE | ${sid} normalization complete"
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 10: Detect Divergent Transcription
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "=".multiply(80)
    log.info "STEP 10 | Detect Divergent Transcription"
    log.info "=".multiply(80)
  }

  // Route the configured signal end into divergent calling. PRO-seq uses 3'
  // (Pol II active site); GRO-seq uses 5' (3' end is not the Pol position).
  // bw3p_pair and bw5p_pair share the same tuple shape, so the map is identical.
  def signal_pair_ch = (signalEnd == '5p') ? bw5p_pair_ch : bw3p_pair_ch
  def divergent_input_ch = signal_pair_ch
    .map { sid, pos_bg, neg_bg, _bwp, _bwn, c, t, r ->
      tuple(sid, pos_bg, neg_bg, c, t, r)
    }

  divergent_input_ch.subscribe { sid, _pos, _neg, _cond, _time, _rep ->
    if (params.verbose) log.info "STEP 10 | INPUT | Sample ready for detection: ${sid}"
  }

  detect_divergent_transcription(
    divergent_input_ch,
    genome_sizes_ch,
    channel.value(params.library_type ?: 'proseq'),
    channel.value(params.advanced?.divergent_threshold ?: 'auto'),
    channel.value(params.advanced?.divergent_sum_thr ?: 'auto'),
    channel.value(params.advanced?.divergent_fdr ?: 0.08),
    // 'auto' (not a flat 1000/100/150 default) lets the script's own
    // organism-aware auto-scaling apply (see auto_scale_window_params in
    // detect_divergent_transcription.py) -- a value here still overrides it,
    // same pattern as divergent_threshold/divergent_sum_thr above.
    channel.value(params.advanced?.divergent_nt_window ?: 'auto'),
    channel.value(params.advanced?.divergent_balance ?: 0.0),
    channel.value(params.advanced?.divergent_bin_gap ?: 'auto'),
    channel.value(params.advanced?.divergent_calibration_percentile ?: 65.0),
    channel.value(params.advanced?.divergent_calibration_sum_multiplier ?: 1.5),
    channel.value(params.advanced?.divergent_calibration_background_lower ?: false),
    channel.value(params.advanced?.divergent_merge_gap ?: 'auto'),
    // Opt-in fallback: when no region passes the (approximate) FDR, keep this
    // top fraction by score instead of returning zero. 0.0 = disabled, so a
    // genuinely empty/noisy sample legitimately yields no divergent sites.
    channel.value(params.advanced?.divergent_fallback_top_frac ?: 0.0)
  )

  def divergent_tx_ch = detect_divergent_transcription.out.bed

  divergent_tx_ch.subscribe { sid, bed, _cond, _time, _rep ->
    def count = 0
    if (file(bed).exists() && file(bed).size() > 0) {
      count = file(bed).readLines().findAll { ln -> !ln.startsWith('#') }.size()
    }
    if (params.verbose) log.info "STEP 10 | COMPLETE | ${sid} → ${count} divergent regions detected"
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 11: Score Divergent Sites (Enhancer vs Gene)
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 11 | Call Functional Regions"
    log.info "-".multiply(80)
  }

  // Route the same signal_end used for divergent-TX calling (STEP 10) into
  // functional-region signal assignment: PRO-seq's Pol II position is the 3'
  // end, GRO-seq's is the 5' end (see nextflow.config's signal_end doc).
  // Previously this always used the 3' raw tracks regardless of signalEnd,
  // so a GRO-seq run's promoter/gene-body/CPS/enhancer signal was quantified
  // from the wrong end even though divergent-TX calling used the right one.
  def func_input_ch = divergent_tx_ch
    .map { sid, div_bed, c, t, r ->
      tuple(sid, tuple(div_bed, c, t, r))
    }
    .join(
      tracks_ch.map { sid, _bam, _spk, pos3_raw, neg3_raw, pos5_raw, neg5_raw, c, t, r ->
        def (pos_raw, neg_raw) = (signalEnd == '5p') ? [pos5_raw, neg5_raw] : [pos3_raw, neg3_raw]
        tuple(sid, tuple(pos_raw, neg_raw, c, t, r))
      }
    )
    .map { sid, div_data, track_data ->
      def (div_bed, c, t, r) = div_data
      def (pos_raw, neg_raw, _c2, _t2, _r2) = track_data
      tuple(sid, div_bed, pos_raw, neg_raw, file(noBGPosPath), file(noBGNegPath), c, t, r)
    }

  assign_signal_to_functional_regions(
    func_input_ch,
    gtf_ch,
    genes_ch,
    tss_ch,
    tes_ch
  )

  def functional_regions_ch = assign_signal_to_functional_regions.out.main

  def functional_regions_bed_ch = functional_regions_ch.map { sid, bed, _fsum, _c, _t, _r ->
    tuple(sid, bed)
  }

  def functional_regions_sum_ch = functional_regions_ch.map { sid, _bed, fsum, c, t, r ->
    tuple(sid, fsum, c, t, r)
  }

  functional_regions_ch.subscribe { sid, bed, _fsum, _cond, _time, _rep ->
    def count = 0
    if (file(bed).exists() && file(bed).size() > 0) {
      count = file(bed).readLines().findAll { ln -> !ln.startsWith('#') }.size()
    }
    if (params.verbose) log.info "STEP 11 | COMPLETE | ${sid} → ${count} functional regions annotated"
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 12: Calculate Pol-II Metrics
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 12 | Calculate Pol-II Metrics"
    log.info "-".multiply(80)
  }

  // Same signal_end routing as STEP 11: pick the 3' or 5' CPM/siCPM pair
  // (module 08's cpm5p_bg/sicpm5p_bg for GRO-seq, pos3_cpm_bg/sicpm3p_bg for
  // PRO-seq) so Pol-II density is computed from the assay's real Pol II
  // position, not always 3'.
  def norm_cpm_end_ch = (signalEnd == '5p')
    ? normalize_coverage_tracks.out.cpm5p_bg
    : norm_tracks_ch.map { sid, pos3_cpm, neg3_cpm, _factors, _c, _t, _r -> tuple(sid, pos3_cpm, neg3_cpm) }
  def norm_sicpm_end_ch = (signalEnd == '5p')
    ? normalize_coverage_tracks.out.sicpm5p_bg
    : normalize_coverage_tracks.out.sicpm3p_bg

  def pol_input_ch = generate_coverage_tracks.out.bam_for_tracks
    .map { sid, bam, c, t, r ->
      tuple(sid, tuple(bam, c, t, r))
    }
    .join(functional_regions_bed_ch)
    .join(
      // CPM + siCPM bedGraphs, both taken from Nextflow channels (work dir).
      // Previously the siCPM tracks were read from the publish dir at a wrong path
      // (sicpm/3p/ — never existed; real layout is 3p/), so siCPM silently fell back
      // to CPM. Joining the module-08 sicpm*_bg channel fixes that AND removes the
      // dependency on bedGraphs being published, so output.bedgraph=false is safe.
      norm_cpm_end_ch
        .join(norm_sicpm_end_ch)
        .map { sid, pos_cpm, neg_cpm, pos_sicpm, neg_sicpm ->
          tuple(sid, tuple(pos_cpm, neg_cpm, pos_sicpm, neg_sicpm))
        }
    )
    .map { sid, bam_data, bed, norm_data ->
      def (bam, c, t, r) = bam_data
      def (pos_cpm, neg_cpm, pos_si, neg_si) = norm_data
      tuple(sid, bam, bed, pos_cpm, neg_cpm, pos_si, neg_si, c, t, r)
    }

  // Pol-II metrics use the genes.tsv catalog (same gene model as functional
  // regions), not the raw GTF, so promoter-signal and pausing-index TSS agree.
  calculate_polymerase_occupancy_metrics(pol_input_ch, genes_ch)

  def pol_gene_ch    = calculate_polymerase_occupancy_metrics.out.genes
  def pol_density_ch = calculate_polymerase_occupancy_metrics.out.density
  def pol_pausing_ch = calculate_polymerase_occupancy_metrics.out.pausing

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 13: Summarize Pol-II Metrics (Cohort-Level)
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 13 | Summarize Pol-II Metrics"
    log.info "-".multiply(80)
  }

  def pol_sorted = pol_gene_ch
    .toSortedList { a, b -> a[0] <=> b[0] }

  // Build the manifest atomically from the SAME sorted list used for file staging,
  // so the metric_N indices and the manifest rows stay in lock-step (one row per
  // staged file). Null-safe by design — NOT Groovy-falsy: integer 0 is falsy in
  // Groovy, so the previous `${t ?: 'NA'}` / `${r ?: '1'}` silently rewrote the
  // untreated baseline (timepoint 0) and a downstream re-parse then dropped that
  // row entirely, so the control was missing from the merged table, every heatmap
  // and all contrasts. Generate the full text in one pass to avoid that path.
  def samples_tsv = pol_sorted
    .map { sorted_list ->
      def header = 'sample_id\tcondition\ttimepoint\treplicate\tfile'
      def rows = sorted_list.withIndex().collect { item, idx ->
        def (sid, _genes, c, t, r) = item
        def cc = (c == null || c.toString().trim() == '') ? 'NA' : c
        def tt = (t == null || t.toString().trim() == '') ? 'NA' : t
        def rr = (r == null || r.toString().trim() == '') ? '1'  : r
        "${sid}\t${cc}\t${tt}\t${rr}\tmetric_${idx + 1}"
      }
      if (rows.isEmpty()) {
        error 'STEP 13 | ERROR | No samples reached calculate_polymerase_occupancy_metrics — cannot build Pol-II aggregate manifest.'
      }
      if (params.verbose) log.info "STEP 13 | INPUT | Samples TSV prepared: ${rows.size()} samples"
      ([header] + rows).join('\n') + '\n'
    }
    .collectFile(name: 'samples.tsv', newLine: false)

  def pol_files_ch = pol_sorted
    .flatMap { sorted_list ->
      sorted_list.collect { _sid, genes, _c, _t, _r -> file(genes) }
    }

  summarize_polymerase_metrics(samples_tsv, pol_files_ch.collect())

  // ──────────────────────────────────────────────────────────────────────────
  // STEP 13b: Per-replicate Pol-II gene metrics (differential-analysis hand-off)
  //
  // When replicates are merged, the cohort table above is n=1 per condition and
  // cannot support per-gene statistics. Here we run the SAME gene-metric
  // calculation on each individual replicate BAM (pre-merge; UMI-deduplicated when
  // UMI dedup is on) and concatenate to a tidy long table the user can
  // feed into DESeq2/edgeR. Gene metrics depend only on BAM + GTF, so the
  // functional-region bed and normalized bedGraph inputs are passed as empty
  // placeholders (density output is skipped; gene metrics are unaffected).
  // ──────────────────────────────────────────────────────────────────────────
  if (params.replicates?.merge == true) {
    if (params.verbose) {
      log.info "-".multiply(80)
      log.info "STEP 13b | Per-replicate Pol-II metrics (differential hand-off)"
      log.info "-".multiply(80)
    }

    // Which BAM represents each replicate. With UMI dedup on, the aligned BAMs
    // still contain PCR duplicates, so use the deduplicated ones:
    //   • replicates that were merged: deduplicated individually in module 05b
    //   • replicates kept separate (single replicate, or failed concordance):
    //     module 06 already deduplicated them (replicate index != 0; merged = 0)
    // Without UMI dedup there is nothing to deduplicate: use the aligned BAM.
    def umi_dedup_on = params.umi?.enabled && ((params.umi?.length ?: 0) as int) > 0
    def per_rep_meta = align_reads_to_genome.out[0]
      .map { sid, _filt_bam, _all_bam, _spike, c, t, r -> tuple(sid, c, t, r) }

    def per_rep_bam_ch = umi_dedup_on
      ? check_and_merge_replicates.out.replicate_dedup_bams
          .flatMap { _c, _t, bams -> [bams].flatten().collect { b -> tuple(b.baseName, b) } }
          .mix(
            generate_coverage_tracks.out.bam_for_tracks
              .filter { _sid, _bam, _c, _t, r -> (r as int) != 0 }
              .map    { sid, bam, _c, _t, _r -> tuple(sid, bam) }
          )
          .join(per_rep_meta)
          .map { sid, bam, c, t, r -> tuple(sid, bam, c, t, r) }
      : align_reads_to_genome.out[0]
          .map { sid, filt_bam, _all_bam, _spike, c, t, r -> tuple(sid, filt_bam, c, t, r) }

    def per_rep_pol_in = per_rep_bam_ch
      .map { sid, filt_bam, c, t, r ->
        tuple(sid, filt_bam,
              file(noBGPath),                 // func_bed placeholder (empty → density skipped)
              file(noBGPosPath), file(noBGNegPath),   // cpm 3' bedGraphs (empty)
              file(noBGPosPath), file(noBGNegPath),   // siCPM 3' bedGraphs (empty)
              c, t, r)
      }

    pol_metrics_per_replicate(per_rep_pol_in, genes_ch)

    def per_rep_sorted = pol_metrics_per_replicate.out.genes
      .toSortedList { a, b -> a[0] <=> b[0] }

    def per_rep_manifest = per_rep_sorted
      .map { sorted_list ->
        def header = 'sample_id\tcondition\ttimepoint\treplicate\tfile'
        def rows = sorted_list.withIndex().collect { item, idx ->
          def (sid, _genes, c, t, r) = item
          def cc = (c == null || c.toString().trim() == '') ? 'NA' : c
          def tt = (t == null || t.toString().trim() == '') ? 'NA' : t
          def rr = (r == null || r.toString().trim() == '') ? '1'  : r
          "${sid}\t${cc}\t${tt}\t${rr}\tmetric_${idx + 1}"
        }
        ([header] + rows).join('\n') + '\n'
      }
      .collectFile(name: 'per_replicate_samples.tsv', newLine: false)

    def per_rep_files = per_rep_sorted
      .flatMap { sorted_list ->
        sorted_list.collect { _sid, genes, _c, _t, _r -> file(genes) }
      }

    collect_pol_metrics_per_replicate(per_rep_manifest, per_rep_files.collect())
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 14: Quality Control
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 14 | Quality Control Analysis"
    log.info "-".multiply(80)
  }

  def qc_input_ch = aligned_ch
    .map { sid, bam, _all, _spike, c, t, r ->
      tuple(sid, tuple(bam, c, t, r))
    }
    .join(dedup_stats_ch.map { sid, dedup_stats, _c, _t, _r ->
      tuple(sid, dedup_stats)
    })
    .map { sid, bam_data, dedup_stats ->
      def (bam, c, t, r) = bam_data
      tuple(sid, bam, dedup_stats, c, t, r)
    }

  quality_control_aligned_reads(qc_input_ch)

  def qc_json_meta_ch = quality_control_aligned_reads.out.json_meta

  qc_json_meta_ch.subscribe { sid, _json, _cond, _time, _rep ->
    if (params.verbose) log.info "STEP 14 | COMPLETE | ${sid} QC analysis finished"
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 15: Generate Per-Sample Reports
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 15 | Generate Per-Sample Reports"
    log.info "-".multiply(80)
  }



  // Report track-link availability is now decided from the REAL produced files
  // carried on Nextflow channels (raw allMap 3' bedGraphs from module 06; CPM
  // 3' BigWigs from module 08's report_bw emit), not by probing the publish dir
  // with resolveOutputPath. The link TEXT is still the canonical published path
  // (so the report references the stable results layout, not ephemeral work
  // files), and availability also honours the publish toggles so we never link
  // to a track the user chose not to publish. This removes the previous silent
  // blanking (and a latent wrong "cpm/3p/" publish path that never resolved).
  def report_allmap_raw_kv = allmap3p_pair_ch
    .map { sid, ap3, an3, _bwp, _bwn, _c, _t, _r -> tuple(sid, file(ap3), file(an3)) }
  def report_bw_kv = normalize_coverage_tracks.out.report_bw
    .map { sid, pcpm, ncpm, ampcpm, amncpm ->
      tuple(sid, file(pcpm), file(ncpm), file(ampcpm), file(amncpm))
    }

  def report_input_ch = aligned_ch
    .map { sid, _bam, _all, _spike, c, t, r ->
      tuple(sid, tuple(c ?: 'NA', t ?: 'NA', r ?: '1'))
    }
    .join(divergent_tx_ch.map  { sid, bed, _c, _t, _r   -> tuple(sid, bed) })
    .join(functional_regions_sum_ch.map { sid, fsum, _c, _t, _r -> tuple(sid, fsum) })
    .join(pol_density_ch.map   { sid, dens, _c, _t, _r  -> tuple(sid, dens) })
    .join(pol_pausing_ch.map   { sid, paus, _c, _t, _r  -> tuple(sid, paus) })
    .join(norm_factors_ch.map  { sid, nf, _c, _t, _r    -> tuple(sid, nf) })
    .join(dedup_stats_ch.map   { sid, dedup, _c, _t, _r -> tuple(sid, dedup) })
    .join(qc_json_meta_ch.map  { sid, qc, _c, _t, _r    -> tuple(sid, qc) })
    .join(report_allmap_raw_kv)
    .join(report_bw_kv)
    .map { sid, meta, div_bed, fsum, dens, paus, norm, dedup, qc,
           ap3, an3, pcpm, ncpm, ampcpm, amncpm ->
      def (c, t, r) = meta
      // Absolute published paths so the links are clickable from the report HTML
      // (params.output_dir may be relative, e.g. './results_test_PE').
      def normDir   = file("${params.output_dir}/05_normalized_tracks/${sid}").toString()
      def tracksDir = file("${params.output_dir}/03_genome_tracks/${sid}").toString()

      def outMap      = (params.output instanceof Map) ? params.output : [:]
      def emitAllmap  = (params.norm?.emit_allmap?.toString() != 'false')
      def pubBedgraph = (outMap.get('bedgraph')?.toString() != 'false')
      def pubRaw      = (outMap.get('raw_tracks')?.toString() != 'false')
      // NF26 strict parser rejects calling a NAMED local closure (`has(x)`); a
      // Closure-typed var invoked via .call() is accepted.
      Closure<Boolean> has = { f -> (f && f.exists() && f.size() > 0) as Boolean }

      // raw allMap 3' bedGraph is published only when raw_tracks + bedgraph +
      // allMap are all enabled (mirrors module 06 saveAs).
      def rawAllmapPub = emitAllmap && pubBedgraph && pubRaw
      def raw_allmap_pos3 = (rawAllmapPub && has.call(ap3)) ? "${tracksDir}/3p/${sid}.allMap.3p.pos.bedgraph" : ''
      def raw_allmap_neg3 = (rawAllmapPub && has.call(an3)) ? "${tracksDir}/3p/${sid}.allMap.3p.neg.bedgraph" : ''

      // CPM BigWigs are always published when produced (non-empty); allMap CPM
      // only when emit_allmap is on.
      def bw_pos3        = has.call(pcpm)  ? "${normDir}/3p/${sid}.3p.pos.cpm.bw" : ''
      def bw_neg3        = has.call(ncpm)  ? "${normDir}/3p/${sid}.3p.neg.cpm.bw" : ''
      def bw_allmap_pos3 = (emitAllmap && has.call(ampcpm)) ? "${normDir}/3p/${sid}.allMap.3p.pos.cpm.bw" : ''
      def bw_allmap_neg3 = (emitAllmap && has.call(amncpm)) ? "${normDir}/3p/${sid}.allMap.3p.neg.cpm.bw" : ''

      tuple(
        sid,
        div_bed, fsum, dens, paus,
        norm, dedup, qc,
        raw_allmap_pos3, raw_allmap_neg3,
        bw_pos3, bw_neg3, bw_allmap_pos3, bw_allmap_neg3,
        c, t, r
      )
    }

  if (params.debug) {
    report_input_ch.view { sid, div, fsum, dens, paus, _norm, _dedup, _qc,
                                _ap, _an, _bwp, _bwn, _bwap, _bwan, _c, _t, _r ->
      "DEBUG | REPORT | ${sid} | Files: div=${div.name}, fsum=${fsum.name}, " +
      "dens=${dens.name}, paus=${paus.name}"
    }
  }

  generate_per_sample_reports(report_input_ch)

  def report_json_ch = generate_per_sample_reports.out[2]

  report_json_ch.subscribe { json_file ->
    if (params.verbose) log.info "STEP 15 | COMPLETE | Report generated: ${json_file.name}"
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 16: Cohort QC — MultiQC, deepTools PCA/Correlation, IGV, Run-on
  // (runs first so its outputs feed into the final landing page in Step 17)
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 16 | Cohort QC — MultiQC / deepTools / IGV / Run-on Efficiency"
    log.info "-".multiply(80)
  }

  // Collect per-sample BigWig and bedGraph paths in a consistent order.
  // We join all track channels on sample_id to guarantee ordering alignment,
  // then collect() into lists for the single cohort-level process invocation.

  // bw3p_pair_ch tuple: (sid, p3bg, n3bg, bwp, bwn, c, t, r)
  // After joins the cohort_tracks_ch tuple is:
  //   (sid, p3bg, n3bg, bwp, bwn, c, t, r, p5bg, n5bg, bwap, bwan)
  def cohort_tracks_ch = bw3p_pair_ch
    .join(bw5p_pair_ch.map     { sid, p5bg, n5bg, _bwp5, _bwn5, _c, _t, _r -> tuple(sid, p5bg, n5bg) })
    .join(allmap3p_pair_ch.map { sid, _ap3,  _an3,  bwap, bwan, _c, _t, _r -> tuple(sid, bwap, bwan) })

  // Gather across all samples into ONE list sorted by sample_id, then project
  // each column out of that SAME ordered list. Sorting each column independently
  // (the previous approach) only kept the path-bearing columns aligned because
  // every BigWig path embeds the sid; the condition column — sorted by its own
  // value — could land out of order, mis-mapping conditions to samples in the
  // IGV/deepTools panel. Projecting from a single sorted tuple list guarantees
  // element i refers to the same sample across every list.
  def cohort_sorted = cohort_tracks_ch.toSortedList { a, b -> a[0] <=> b[0] }

  def cohort_bw_pos3    = cohort_sorted.map { rows -> rows.collect { it[3].toString()  } }
  def cohort_bw_neg3    = cohort_sorted.map { rows -> rows.collect { it[4].toString()  } }
  def cohort_bw_ampos3  = cohort_sorted.map { rows -> rows.collect { it[10].toString() } }
  def cohort_bw_amneg3  = cohort_sorted.map { rows -> rows.collect { it[11].toString() } }
  def cohort_sample_ids = cohort_sorted.map { rows -> rows.collect { it[0]             } }
  def cohort_conditions = cohort_sorted.map { rows -> rows.collect { it[5] ?: 'unknown' } }
  def cohort_pos3_bg    = cohort_sorted.map { rows -> rows.collect { it[1].toString()  } }
  def cohort_neg3_bg    = cohort_sorted.map { rows -> rows.collect { it[2].toString()  } }

  // Collect all QC log files staged into a single directory for MultiQC.
  // Includes: bowtie2 logs, flagstats, trimming logs — all already emitted
  // from earlier modules as path outputs that land in the work directory.
  def multiqc_logs_ch = channel.empty()
    .mix(align_reads_to_genome.out.align_logs.flatten())
    .mix(align_reads_to_genome.out.flagstats.flatten())
    .collect()

  // Same genome_id used to build the primary Bowtie2 index (STEP 5), so the
  // IGV session file declares the correct reference instead of a hardcoded one.
  def cohort_genome_id = (params.reference_genome == 'other') ? customGenomeId : params.reference_genome

  // Four independent processes (no data dependency between them) run
  // concurrently instead of the previous single sequential script.
  cohort_multiqc(multiqc_logs_ch)
  cohort_deeptools_qc(cohort_bw_pos3, cohort_sample_ids)
  cohort_igv_session(
    cohort_bw_pos3, cohort_bw_neg3, cohort_bw_ampos3, cohort_bw_amneg3,
    cohort_sample_ids, cohort_conditions, cohort_genome_id
  )
  cohort_runon_efficiency(cohort_sample_ids, cohort_pos3_bg, cohort_neg3_bg, genes_ch)

  if (params.verbose) {
    cohort_runon_efficiency.out.runon_efficiency.subscribe { tsv ->
      log.info "STEP 16 | COMPLETE | Run-on efficiency: ${tsv.name}"
    }
  }

  // ══════════════════════════════════════════════════════════════════════════
  // STEP 17: Combine Reports + Landing Page  (final step — runs last)
  // Module 16 outputs feed into the landing page so it is the definitive
  // entry point for the full run.
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    log.info "-".multiply(80)
    log.info "STEP 17 | Combine Reports + Landing Page"
    log.info "-".multiply(80)
  }

  def per_sample_reports = report_json_ch
    .toSortedList { a, b -> a.name <=> b.name }

  def concordance_for_cohort = (params.replicates?.merge == true)
    ? channel.fromPath("${params.output_dir}/02_alignments/_merged/concordance_report.tsv", checkIfExists: false)
             .ifEmpty(file(noConcordancePath))
    : channel.value(file(noConcordancePath))

  // Optional outputs from module 16 — use sentinel file when not produced
  // (e.g. deepTools plots require ≥2 samples; MultiQC may not be installed)
  def qc_multiqc_html  = cohort_multiqc.out.multiqc_html        .ifEmpty(file(noFilePath))
  def qc_igv_session   = cohort_igv_session.out.igv_session
  def qc_runon_tsv     = cohort_runon_efficiency.out.runon_efficiency
  def qc_pca_plot      = cohort_deeptools_qc.out.pca_plot       .ifEmpty(file(noFilePath))
  def qc_corr_heatmap  = cohort_deeptools_qc.out.corr_heatmap   .ifEmpty(file(noFilePath))

  combine_reports_into_cohort(
    per_sample_reports,
    concordance_for_cohort,
    qc_multiqc_html,
    qc_igv_session,
    qc_runon_tsv,
    qc_pca_plot,
    qc_corr_heatmap
  )

  // ══════════════════════════════════════════════════════════════════════════
  // PIPELINE COMPLETE
  // ══════════════════════════════════════════════════════════════════════════

  if (params.verbose) {
    def TIMESTAMP_END = new Date().format("yyyy-MM-dd HH:mm:ss")
    log.info "=".multiply(80)
    log.info "PIPELINE COMPLETE | TrackTx Analysis Finished Successfully"
    log.info "=".multiply(80)
    log.info "Started:   ${TIMESTAMP_START}"
    log.info "Finished:  ${TIMESTAMP_END}"
    log.info "Results:   ${params.output_dir}"
    log.info "=".multiply(80)
    log.info ""
    log.info "Next Steps:"
    log.info "  • MultiQC report:        ${params.output_dir}/12_cohort_qc/multiqc/multiqc_report.html"
    log.info "  • deepTools PCA:         ${params.output_dir}/12_cohort_qc/deeptools/pca_plot.pdf"
    log.info "  • Correlation heatmap:   ${params.output_dir}/12_cohort_qc/deeptools/correlation_heatmap.pdf"
    log.info "  • IGV session:           ${params.output_dir}/12_cohort_qc/igv_session.xml"
    log.info "  • Run-on efficiency:     ${params.output_dir}/12_cohort_qc/runon_efficiency.tsv"
    log.info "  • Per-sample QC:         ${params.output_dir}/10_qc/"
    log.info "  • HTML reports:          ${params.output_dir}/11_reports/"
    log.info "  • Divergent tx:          ${params.output_dir}/06_divergent_tx/"
    log.info "  • Pol-II metrics:        ${params.output_dir}/08_pol_metrics/"
    log.info "=".multiply(80)
  }
}
