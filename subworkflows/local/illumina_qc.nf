//
// Subworkflow: ILLUMINA_QC
//
// NextSeq demultiplexes on-instrument, so FASTQ already exist inside the run
// folder. This branch therefore only reads: per-sample FASTQ quality (FastQC)
// and run-level metrics from the binary InterOp files (%PF, %occupied, Q30,
// phasing, PhiX error rate) — none of which reach the FASTQ at all. The
// on-instrument BCL Convert reports (index assignment, undetermined barcodes,
// per-sample Q30) go to MultiQC's bclconvert module, the Illumina counterpart
// of the bases2fastq section on AVITI.
//
// The run-level half mirrors EIT-GBI/Automate-Seq-Run-Metrics-Collection: same
// metrics, same column names, same %Occupied vs %PF plot. Two behaviours from
// that tool are handled differently here:
//
//   * Its `RTAComplete.txt` + `CopyComplete.txt` gate is kept, but lives in
//     `requireRunComplete()` in main.nf: raising it there, where run_dir is a
//     plain value, gives one clean error instead of an abort inside a channel
//     operator followed by a spurious "empty List" message.
//   * Its `monitoring_complete.txt` marker exists to stop cron reprocessing a
//     run. Nextflow's -resume covers that, so no marker is written; nothing in
//     the run directory is modified.
//

include { FASTQC_FASTQC        } from '../../modules/fastqc/fastqc/main.nf'
include { INTEROP_RUN_METRICS  } from '../../modules/interop/run_metrics/main.nf'
include { demuxSummary; withPhix; withPhixSampleReads; phixSample; barcodeName; readShareTable; demuxSummaryTable; unknownBarcodesTable } from './demux_report.nf'

// BCL Convert's report directory, wherever the FASTQ came from: Analysis/<n>/Data/Reports/
// on-instrument (NextSeq 1000/2000), Reports/ in a bcl-convert output dir. On-instrument
// runs also leave a Demultiplex_Stats.csv under RunInstrumentAnalyticsMetrics/ with the
// sample names and indices anonymised (0001, ELIDED), so a directory called Reports wins.
// Called on one analysis (analysisRoot()), so several reports mean a
// non-standard layout; the first one sorted wins.
def bclConvertReports( root ) {
    def found = ( files("${root}/**/Demultiplex_Stats.csv") + files("${root}/Demultiplex_Stats.csv") )
        .findAll { f -> f.exists() }
        .unique()
        .sort()
    def reports = found.findAll { f -> f.parent.name == 'Reports' } ?: found
    if ( !reports ) {
        log.warn "ILLUMINA_QC: no Demultiplex_Stats.csv under ${root}; the report will have no demultiplexing sections."
        return null
    }
    if ( reports.size() > 1 ) {
        log.warn "ILLUMINA_QC: ${reports.size()} BCL Convert reports under ${root}; using ${reports[0].parent}."
    }
    return reports[0].parent
}

// Inputs for MultiQC's bclconvert module. It pairs Demultiplex_Stats.csv with a RunInfo.xml
// in the same directory (all of qc/ once staged), and skips both without either one, so the
// run's RunInfo.xml goes along only when there is a demux file for it. MultiQC 1.35 does not
// read Adapter_Metrics.csv.
def bclConvertFiles( reports, run_dir ) {
    def demux = reports.resolve('Demultiplex_Stats.csv')
    def extra = [ 'Quality_Metrics.csv', 'Top_Unknown_Barcodes.csv' ]
        .collect { name -> reports.resolve(name) }
        .findAll { f -> f.exists() }
    return [ demux, run_dir.resolve('RunInfo.xml') ] + extra
}

// Reads per SampleID from Demultiplex_Stats.csv, summed over lanes, and the
// unknown barcodes from the Top_Unknown_Barcodes.csv beside it (if BCL Convert
// wrote one), as demuxSummary() takes them. null when there is nothing to
// report on.
def demuxReads( stats ) {
    def reads = [:]
    def pools = [:] // [ sample: [ lane: reads ] ]: lanes may hold separate pools
    stats.splitCsv( header: true ).each { row ->
        reads[row.SampleID] = ( reads[row.SampleID] ?: 0L ) + ( row['# Reads'] as long )
        def lanes = pools.computeIfAbsent( row.SampleID ) { _k -> [:] }
        lanes[ row.Lane.toString() ] = ( lanes[ row.Lane.toString() ] ?: 0L ) + ( row['# Reads'] as long )
    }
    def unknown  = stats.resolveSibling('Top_Unknown_Barcodes.csv')
    def barcodes = unknown.exists()
        ? unknown.splitCsv( header: true ).collect { row ->
            [ lane: row.Lane, index: barcodeName( row.index, row.index2 ), reads: row['# Reads'] as long ]
        }
        : []
    // PhiX given its own index in the sample sheet is the spike-in, not a
    // sample: its reads count in the total but it gets no sample row. Its
    // share is InterOp's (the PhiX column), which counts it wherever it went.
    def samples = reads.findAll { id, _n -> id != 'Undetermined' && !phixSample( id ) }
    def phix    = reads.findAll { id, _n -> phixSample( id ) }.values().sum() ?: 0L
    def demux = withPhixSampleReads( demuxSummary( samples, reads['Undetermined'] ?: 0L, barcodes, pools ), phix as long )
    // Its share, for the PhiX column when InterOp has none (the NextSeq 2000
    // never aligns to PhiX): without it these reads would be in no row.
    return demux && phix ? demux + [ phix_sample_pct: 100.0 * phix / demux.total ] : demux
}

// The share of PF reads the instrument aligned to PhiX, from
// INTEROP_RUN_METRICS' one-row CSV ('PhixAligned (%)', InterOp's % Aligned).
// null (no PhiX column) when the CSV is empty (stub) or % Aligned is n/a, and
// when the instrument did not align to PhiX at all: 0% aligned with a PhiX
// error rate of n/a. The NextSeq 2000 writes no error metrics and reports 0%
// aligned even on runs spiked with PhiX (SEQN2K000105, checked 2026-11-18),
// so that 0 would mislead. A non-zero % Aligned is kept even without an error
// rate (InterOp takes them from different files).
def phixAligned( csv ) {
    def rows = csv.size() ? csv.splitCsv( header: true ) : []
    def aligned = rows ? rows[0]['PhixAligned (%)']?.toString() : null
    def error   = rows ? rows[0]['PhixError (%)']?.toString() : null
    if ( !aligned?.isDouble() ) {
        return null
    }
    def pct = aligned.toDouble()
    return pct == 0 && !error?.isDouble() ? null : pct
}

// Where the FASTQ and BCL Convert reports of the chosen analysis are:
// Analysis/<n> (meta.analysis, picked in main.nf), or the whole run folder
// for a run without Analysis/. Globbing the whole folder would collect every
// analysis's FASTQ when the run was re-analysed on the instrument.
def analysisRoot( meta, run_dir ) {
    return meta.analysis ? run_dir.resolve( "Analysis/${meta.analysis}" ) : run_dir
}

// Reads BCL Convert could not assign to a sample: always delivered, QC'd only
// with --include_undetermined.
def isUndetermined( f ) {
    return f.name.startsWith('Undetermined')
}

workflow ILLUMINA_QC {

    take:
    ch_run               // channel: [ val(meta), path(run_dir) ]
    fastq_dir            // file or null: --fastq_dir, where the FASTQ live if not in the run dir
    run_metrics          // boolean: the run has RunInfo.xml and InterOp/, so InterOp can be read
    include_undetermined // boolean: --include_undetermined
    max_undetermined     // number: --max_undetermined, % of reads

    main:
    ch_versions = channel.empty()

    // FASTQ location varies by layout: Analysis/<n>/Data/... on DRAGEN-enabled
    // NextSeq 1000/2000, Alignment_*/.../Fastq on older setups. Glob instead of
    // hardcoding; --fastq_dir overrides when the FASTQ live outside the run dir.
    ch_pairs = ch_run.flatMap { meta, run_dir ->
        def root = fastq_dir ?: analysisRoot( meta, run_dir )
        def r1s  = ( files("${root}/**/*_R1_001.fastq.gz") + files("${root}/*_R1_001.fastq.gz") )
            .findAll { f -> f.exists() }
            .unique()

        if ( !r1s.findAll { f -> !isUndetermined( f ) } ) {
            error "ILLUMINA_QC: no *_R1_001.fastq.gz found under ${root}. Has the run been demultiplexed? Point --fastq_dir at the FASTQ directory if they live elsewhere."
        }

        // PhiX given its own index is the spike-in, not a sample: as on AVITI,
        // its FASTQ is neither QC'd nor delivered (its share is in the
        // Demultiplexing table).
        r1s.sort().collect { r1 ->
            def r2  = file( r1.toString().replace('_R1_001.fastq.gz', '_R2_001.fastq.gz') )
            def sid = r1.name
                .replaceAll(/_S\d+(_L\d{3})?_R1_001\.fastq\.gz$/, '')
                .replaceAll(/_R1_001\.fastq\.gz$/, '')
            tuple( meta + [ id: sid, single_end: !r2.exists(), undetermined: isUndetermined( r1 ) ], r1, r2.exists() ? r2 : [] )
        }.findAll { m, _r1, _r2 -> !phixSample( m.id ) }
    }

    FASTQC_FASTQC( ch_pairs.filter { meta, _r1, _r2 -> include_undetermined || !meta.undetermined } )
    // A run kept only as FASTQ + sample sheet has no InterOp: the process then
    // gets no input and every output below is empty.
    INTEROP_RUN_METRICS( run_metrics ? ch_run : channel.empty() )

    // flatMap, not map + filter: ch_run is a value channel, and filtering one
    // down to nothing never closes it, which leaves MULTIQC waiting forever on
    // any run without a Demultiplex_Stats.csv.
    ch_reports = ch_run
        .flatMap { meta, run_dir ->
            def reports = bclConvertReports( fastq_dir ?: analysisRoot( meta, run_dir ) )
            reports ? [ tuple( meta, run_dir, reports ) ] : []
        }

    ch_demux = ch_reports
        .map { meta, _run_dir, reports -> tuple( meta, demuxReads( reports.resolve('Demultiplex_Stats.csv') ) ) }
        .filter { _meta, demux -> demux }

    // bclconvert's own tables report each sample's share of the *assigned* reads;
    // this column adds its share of all reads, which is what drops when many
    // reads go Undetermined.
    ch_read_share = ch_demux
        .map { _meta, demux -> readShareTable( demux, 'Undetermined' ) }
        .collectFile( name: 'demux_read_share_mqc.tsv' )

    // PhiX is usually spiked in without an index, so it lands in Undetermined;
    // its share (from InterOp) tells a spike-in apart from a sample-sheet problem.
    // Without InterOp, combining with its empty output would drop the table:
    // fall back to the PhiX sample's share, as when InterOp has no alignment.
    ch_phix = run_metrics
        ? INTEROP_RUN_METRICS.out.metrics.map { _meta, csv -> [ phixAligned( csv ) ] }
        : channel.value( [ null ] )
    ch_demux_summary = ch_demux
        .combine( ch_phix )
        .map { meta, demux, phix ->
            def with_phix = phix != null
                ? withPhix( demux, phix, 'aligned to PhiX by the instrument (InterOp % Aligned), wherever it went: in Undetermined when PhiX has no index in the sample sheet' )
                : withPhix( demux, demux.phix_sample_pct, 'assigned to the PhiX sample of the sample sheet by BCL Convert (unindexed PhiX in Undetermined is not counted: the instrument does not align to PhiX)' )
            demuxSummaryTable( meta.run, with_phix, max_undetermined, 'BCL Convert Demultiplex_Stats.csv', 'Undetermined', 'ILLUMINA_QC' )
        }
        .collectFile( name: 'demux_summary_mqc.tsv' )

    ch_unknown_barcodes = ch_demux
        .flatMap { _meta, demux ->
            def table = unknownBarcodesTable( demux, 'BCL Convert Top_Unknown_Barcodes.csv', 'Undetermined', 10, 'ILLUMINA_QC' )
            table ? [ table ] : []
        }
        .collectFile( name: 'demux_unknown_barcodes_mqc.tsv' )

    ch_bclconvert = ch_reports
        .map { _meta, run_dir, reports -> bclConvertFiles( reports, run_dir ) }

    // The metrics table and occupancy plot go to MultiQC as custom content;
    // the CSV itself is the machine-readable log row and is published separately.
    ch_qc = channel.empty()
        .mix( FASTQC_FASTQC.out.zip.map { _meta, zip -> zip } )
        .mix( INTEROP_RUN_METRICS.out.mqc_table.map { _meta, tsv -> tsv } )
        .mix( INTEROP_RUN_METRICS.out.plot.map { _meta, png -> png } )
        .mix( ch_read_share )
        .mix( ch_demux_summary )
        .mix( ch_unknown_barcodes )
        .mix( ch_bclconvert )

    ch_versions = ch_versions
        .mix( FASTQC_FASTQC.out.versions_fastqc )
        .mix( INTEROP_RUN_METRICS.out.versions_interop )

    emit:
    files    = FASTQC_FASTQC.out.html.map { _meta, html -> html } // channel: path — FastQC HTML, published in qc/
    reads    = ch_pairs.map { meta, r1, r2 -> tuple( meta, [ r1, r2 ].flatten().findAll { f -> f } ) }
    qc       = ch_qc                          // channel: path — flat files for MultiQC
    metrics  = INTEROP_RUN_METRICS.out.metrics // channel: [ meta, run_metrics.csv ]
    versions = ch_versions                     // channel: version records collected from modules
}
