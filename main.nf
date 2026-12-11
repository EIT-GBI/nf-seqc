//
// nf-seqc — batch-level QC for one sequencing run.
//
// Input is the complete output directory of a sequencing run. Layout and
// metadata files differ per instrument, so the platform is detected first and
// the run is dispatched to a platform-specific subworkflow. Each branch
// normalises reads for delivery and emits QC files in a shape MultiQC can read,
// which BATCH_REPORT aggregates into one report for the whole run.
//

include { ILLUMINA_QC  } from './subworkflows/local/illumina_qc.nf'
include { AVITI_QC     } from './subworkflows/local/aviti_qc.nf'
include { NANOPORE_QC; nanoporeUnfinished; nanoporeLayoutCheck; ontPod5Folders } from './subworkflows/local/nanopore_qc.nf'
include { PACBIO_QC; revioUnfinishedCells; revioSamples } from './subworkflows/local/pacbio_qc.nf'
include { BATCH_REPORT } from './subworkflows/local/batch_report.nf'
include { COPY_READS   } from './modules/local/copy_reads/main.nf'
include { SAMPLE_METADATA } from './modules/local/sample_metadata/main.nf'
include { BAM_CHECK    } from './modules/local/bam_check/main.nf'
include { bamCheckRow; bamCheckWarnings; bamCheckTable } from './subworkflows/local/bam_check_report.nf'

// Instrument directory names start with the brand: <brand>_<model>_<machine_ID>.
// The platform each brand's run folder should be detected as; null for a brand
// not listed here.
def instrumentPlatform( String instrument ) {
    def brands = [ illumina: 'illumina', element: 'aviti', oxford_nanopore: 'nanopore', pacbio: 'pacbio' ]
    return brands.find { brand, _platform -> instrument.startsWith( "${brand}_" ) }?.value
}

// The run directory named by --instrument/--run. nextflow.config has already
// looked under every <prep_root>/<instrument>/<YYYY>/ for it (it builds the
// output path from the year) and left every match in params.run_matches,
// separated by commas; here that becomes exactly one directory or a clear error.
def resolveRun( String instrument, String run, String prep_root, String found ) {
    def machine_dir = file( "${prep_root}/${instrument}" )
    if ( !machine_dir.isDirectory() ) {
        def known = files( "${prep_root}/*", type: 'dir' ).collect { d -> d.name }.sort()
        error "No instrument directory ${machine_dir}. Instruments under ${prep_root}: ${known ? known.join(', ') : 'none'}."
    }
    def matches = found ? found.tokenize(',') : []
    if ( !matches ) {
        error "Run '${run}' not found under ${machine_dir}/<YYYY>/. Check --run against the run folder name."
    }
    if ( matches.size() > 1 ) {
        error "Run '${run}' found in more than one year under ${machine_dir}: ${matches.join(', ')}. Pass the one wanted with --input and --outdir."
    }
    return file( matches[0] )
}

// A run is published once. The first launch claims the output directory by
// creating qc/nf-seqc_session.txt, holding its session ID, before any
// task runs. A later launch into a directory with files in it is refused unless
// it is a -resume of that same session (Nextflow keeps the session ID on
// -resume; a bare -resume takes the last launch's, which after a refused
// launch is the wrong one, so the error names it) or --overwrite is given.
// The claim file is created atomically, so of two launches that both find the
// directory empty, only one proceeds.
//
// A delivered run (--instrument/--run) published before the option C layout
// (reads/, multiqc/, ...) is refused outright, even with -resume or
// --overwrite: either would add the new layout beside the old one and leave
// every read file there twice. Scratch output (--input, test profiles) is
// not checked, so old local test folders can still be written over.
// Fails at the start, with what to do, rather than on the first published
// file: the destination must be writable by the launching account (the
// default is its own Lustre space; a missing USER makes it .../users/null).
// Creates <out>/qc on the way.
def requireWritable( out ) {
    def qc = out.resolve( 'qc' )
    def hint = 'Pass --publish_root or --outdir with a directory this account can write to.'
    try {
        java.nio.file.Files.createDirectories( qc )
    }
    catch ( java.io.IOException e ) {
        error "Cannot write to ${out} (${e.class.simpleName}: ${e.message}). ${hint}"
    }
    if ( !java.nio.file.Files.isWritable( qc ) ) {
        error "Cannot write to ${qc}. ${hint}"
    }
}

def claimOutput( out, String session, boolean resuming, boolean overwrite, boolean delivered ) {
    def old_layout = delivered ? [ 'reads', 'bam', 'multiqc', 'metrics', 'pipeline_info' ].findAll { d -> out.resolve( d ).isDirectory() } : []
    if ( old_layout ) {
        error "Output directory ${out} was published in the old layout (${old_layout.collect { d -> "${d}/" }.join(', ')}). Move or remove it before publishing this run again."
    }
    def claim = out.resolve( 'qc/nf-seqc_session.txt' )
    def owner = claim.exists() ? claim.text.trim() : null
    if ( resuming && owner == session ) {
        return
    }
    // Read before anything is created here: requireWritable() makes qc/.
    def has_results = out.exists() && out.list()
    if ( has_results && !overwrite ) {
        def resume = owner ? "-resume ${owner} to continue the session that wrote them" : '-resume <session> to continue the session that wrote them'
        error "Output directory ${out} already has results. Pass ${resume}, or --overwrite to write over them."
    }
    requireWritable( out )
    if ( has_results ) {
        log.warn "Writing over the results already in ${out} (--overwrite was set)."
        claim.parent.mkdirs()
        claim.text = "${session}\n"
        return
    }
    claim.parent.mkdirs()
    try {
        java.nio.file.Files.createFile( claim )
    }
    catch ( java.nio.file.FileAlreadyExistsException _e ) {
        error "Output directory ${out} was claimed by another launch while this one was starting (${claim}). Is the same run being processed twice?"
    }
    claim.text = "${session}\n"
}

// A run with several on-instrument analyses is published one analysis per
// launch, into <run>/Analysis_<n>/, and a run with one at <run>/ itself
// (nf-seqc#38): nextflow.config picks the folder unless --outdir is given, so
// it is checked here whichever way it was named:
//  - a run with several analyses must go to a folder named Analysis_<n>, n
//    the analysis reported on (a Prefect --outdir that forgot it, or names
//    another);
//  - a folder that already holds Analysis_<n> folders is not published at its
//    top level, even with --overwrite: that would mix the two layouts;
//  - when a re-run of BCL Convert adds Analysis/2, the delivery already at
//    <run>/ must first be moved into <run>/Analysis_<m>/ (Prefect's job, by
//    hand until then), so Analysis_<n> is refused while its parent, the run's
//    folder, has anything at the top level but Analysis_* folders. A parent
//    not named after the run (a scratch --outdir) is not checked.
// The analysis a delivery holds is recorded in qc/nf-seqc_analysis.txt, which
// says where it goes when it is moved.
def checkAnalysisFolder( out, analysis, int analyses, String run_name ) {
    def name = out.name
    def wanted = analysis != null ? "Analysis_${analysis}".toString() : null
    if ( name ==~ /Analysis_\d+/ && wanted != null && name != wanted ) {
        error "Output directory ${out} is for Analysis/${name.substring( 'Analysis_'.length() )}, but this launch reports on Analysis/${analysis}. Pass an --outdir ending in ${wanted}, or the matching --illumina_analysis."
    }
    if ( analyses > 1 && name != wanted ) {
        error "Run ${run_name} has ${analyses} analyses, so each is published into its own Analysis_<n>/ folder, and ${out} is not ${wanted}. Pass an --outdir ending in ${run_name}/${wanted}, or leave --outdir out."
    }
    if ( !( name ==~ /Analysis_\d+/ ) ) {
        def split = out.exists() ? out.listFiles().findAll { e -> e.isDirectory() && e.name ==~ /Analysis_\d+/ } : []
        if ( split ) {
            error "${out} holds one delivery per analysis (${split.collect { e -> e.name }.sort().join(', ')}), so nothing is published at its top level, even with --overwrite. Publish into one of those, or a new Analysis_<n>, with --illumina_analysis <n>."
        }
        return
    }
    def parent = out.parent
    if ( parent.name != run_name || !parent.exists() ) {
        return
    }
    def stray = parent.listFiles().findAll { e -> !e.name.startsWith('.') && !( e.isDirectory() && e.name ==~ /Analysis_\d+/ ) }
    if ( stray ) {
        def record = parent.resolve( 'qc/nf-seqc_analysis.txt' )
        def where = record.exists()
            ? "${parent}/Analysis_${record.text.trim()}/ (the analysis it holds, from ${record})"
            : "${parent}/Analysis_<m>/, where <m> is the analysis it was made from (it records none: published before nf-seqc recorded it)"
        def names = stray.collect { e -> e.name }.sort()
        def listed = names.size() > 5 ? "${names.take( 5 ).join(', ')}, ... ${names.size()} in all" : names.join(', ')
        error "${parent} still holds a delivery at its top level (${listed}). Move it into ${where} before publishing ${name}."
    }
}

// Entries under a run directory matching a glob. `**/` requires at least one
// directory level, so root-level files need their own pattern alongside it.
// Kept as a named function rather than a closure: the Nextflow language server
// does not resolve closures assigned to local variables.
def matchingFiles( run_dir, String pattern ) {
    return files("${run_dir}/${pattern}").findAll { f -> f.exists() }
}

// Identify the instrument from the marker files each writes at the top of its
// run folder. AVITI is checked before Illumina because both write a file called
// RunParameters, differing only in extension (.json vs .xml).
def detectPlatform( run_dir ) {
    if ( file("${run_dir}/RunParameters.json").exists() ) {
        return 'aviti'
    }
    if ( file("${run_dir}/RunInfo.xml").exists() ) {
        return 'illumina'
    }
    // final_summary sits in each acquisition folder, <sample>/<acquisition>/,
    // and stays there when the POD5 were moved out (--pod5_dir).
    if ( matchingFiles(run_dir, 'final_summary_*.txt')
      || matchingFiles(run_dir, '**/final_summary_*.txt')
      || matchingFiles(run_dir, '*.pod5')
      || matchingFiles(run_dir, '**/*.pod5') ) {
        return 'nanopore'
    }
    // Revio writes its dataset manifests at the top of the run directory.
    if ( matchingFiles(run_dir, '*.consensusreadset.xml')
      || matchingFiles(run_dir, '**/*.consensusreadset.xml')
      || matchingFiles(run_dir, '*.hifi_reads*.bam')
      || matchingFiles(run_dir, '**/*.hifi_reads*.bam') ) {
        return 'pacbio'
    }

    error "Could not identify the sequencing platform of ${run_dir}. Expected one of: RunParameters.json (AVITI), RunInfo.xml (Illumina), final_summary_*.txt or *.pod5 (Nanopore), *.consensusreadset.xml or *.hifi_reads.bam (PacBio). Override with --platform <illumina|aviti|nanopore|pacbio>."
}

// Command-line values arrive as Strings: "--include_failed false" gives "false",
// which Groovy truth (and `as boolean`) reads as true. Config defaults arrive
// typed, so only strings need parsing.
def flag( value ) {
    return value instanceof CharSequence ? value.toString().toBoolean() : value as boolean
}

// The on-instrument analysis an Illumina run is reported from: Analysis/<n>
// holds one BCL Convert pass (FASTQ, Reports/, SampleSheet.csv), and a
// re-analysis on the instrument adds Analysis/2, 3, ... beside it, each with a
// full set of FASTQ. A run with one is reported on that one; a run with
// several needs --illumina_analysis: the latest may still be being written by
// the instrument, so the launcher (Prefect) names an analysis it knows is
// complete (nf-seqc#38). An analysis is its folder name as the instrument
// wrote it ("2"; "02" would stay "02"), so the published Analysis_<n>/ and
// qc/nf-seqc_analysis.txt match the instrument's folder exactly; the number
// asked for is matched by value, so 2 and 02 both find either. null for a
// run without Analysis/ (FASTQ elsewhere, or --fastq_dir).
def illuminaAnalyses( run_dir ) {
    return files("${run_dir}/Analysis/*", type: 'dir')
        .findAll { d -> d.name.isInteger() }
        .collect { d -> d.name }
        .sort { a -> a.toInteger() }
}

def illuminaAnalysis( run_dir, wanted ) {
    def found = illuminaAnalyses( run_dir )
    if ( wanted != null ) {
        def n = wanted.toString()
        def match = n.isInteger() ? found.findAll { a -> a.toInteger() == n.toInteger() } : []
        if ( !match ) {
            error "--illumina_analysis ${n}: no Analysis/${n} in ${run_dir}${found ? " (it has ${found.collect { a -> "Analysis/${a}" }.join(', ')})" : ''}."
        }
        if ( match.size() > 1 ) {
            error "--illumina_analysis ${n}: ${run_dir} has ${match.collect { a -> "Analysis/${a}" }.join(' and ')}, the same number twice; ask the sequencing team which one is meant."
        }
        return match.first()
    }
    if ( !found ) {
        return null
    }
    if ( found.size() > 1 ) {
        error "Run ${run_dir.name} has ${found.size()} analyses (${found.collect { a -> "Analysis/${a}" }.join(', ')}). Name the one to report on with --illumina_analysis <n>; each is published into its own Analysis_<n>/ folder."
    }
    return found.first()
}

// Refuse to report on a run the instrument has not finished writing (Illumina:
// RTAComplete.txt + CopyComplete.txt, as the original metrics collector did):
// metrics read from a partial run are misleading rather than merely
// incomplete.
//
// `missing` names what is absent: marker files (Illumina), final_summary of
// unfinished acquisitions (Nanopore) or transferdone of unfinished movies
// (PacBio).
def requireRunComplete( String run_id, List<String> missing, boolean allow_incomplete ) {
    if ( !missing ) {
        return
    }
    if ( !allow_incomplete ) {
        error "Run ${run_id} looks unfinished — missing ${missing.join(', ')}. Metrics from a partial run are misleading. Pass --allow_incomplete to override."
    }
    log.warn "Run ${run_id} is missing ${missing.join(', ')}; metrics may be incomplete (--allow_incomplete was set)."
}

workflow {

    main:
    def by_name = params.instrument || params.run
    if ( by_name && !( params.instrument && params.run ) ) {
        error "--instrument and --run go together: --instrument <brand>_<model>_<machine_ID> --run <run folder>."
    }
    if ( by_name && params.input ) {
        error "Give either --input or --instrument/--run, not both."
    }
    if ( !by_name && !params.input ) {
        error "No run given. Use --instrument <brand>_<model>_<machine_ID> --run <run folder>, or --input <run_dir> (one pipeline run = one sequencing run)."
    }

    // --container_binds becomes -B options pasted unquoted into each task's
    // command, and only Apptainer/Singularity read it.
    if ( params.container_binds instanceof CharSequence ) {
        def spaced = params.container_binds.tokenize(',').collect { p -> p.trim() }.findAll { p -> p =~ /\s/ }
        if ( spaced ) {
            error "--container_binds cannot hold a path with a space: ${spaced.join(', ')}."
        }
        if ( params.container_binds.trim() && !( workflow.containerEngine in ['apptainer', 'singularity'] ) ) {
            log.warn "--container_binds is ignored: it applies to Apptainer/Singularity only, and this run uses ${workflow.containerEngine ?: 'no container engine'}."
        }
    }

    def run_dir = by_name
        ? resolveRun( params.instrument, params.run, params.prep_root, params.run_matches )
        : file( params.input, checkIfExists: true )
    def platform = params.platform ?: detectPlatform( run_dir )
    def run_id   = params.run_id ?: run_dir.name

    // The brand in the instrument name and the files in its run folder must
    // agree; a mismatch means the wrong run, or a run filed under the wrong
    // instrument, and results would be published under that instrument.
    if ( by_name ) {
        def expected = instrumentPlatform( params.instrument )
        if ( !expected ) {
            log.warn "Unknown brand in instrument '${params.instrument}'; cannot check it against the detected platform '${platform}'."
        }
        else if ( expected != platform ) {
            error "Instrument '${params.instrument}' should hold ${expected} runs, but run ${run_dir} looks like ${platform}."
        }
    }

    log.info "nf-seqc: run '${run_id}' on platform '${platform}'"
    log.info "nf-seqc: reading ${run_dir}"

    // params are read here, in the entry workflow, and handed to the
    // subworkflows as inputs: reading params anywhere else is deprecated.
    // Directory overrides are checked now, so a typo fails before any task,
    // and before the output directory is claimed.
    def fastq_dir = params.fastq_dir ? file( params.fastq_dir, checkIfExists: true ) : null
    def pod5_dir  = params.pod5_dir  ? file( params.pod5_dir,  checkIfExists: true ) : null
    def bam_dir   = params.bam_dir   ? file( params.bam_dir,   checkIfExists: true ) : null
    def run_manifest = params.run_manifest ? file( params.run_manifest, checkIfExists: true ) : null
    def multiqc_config = params.multiqc_config ? file( params.multiqc_config, checkIfExists: true ) : null
    // Likewise a number: "2" compares with a BigDecimal without error, and
    // always false
    def max_undetermined = params.max_undetermined as BigDecimal
    def pacbio_min_p1    = params.pacbio_min_p1 as BigDecimal
    def pacbio_max_p2    = params.pacbio_max_p2 as BigDecimal

    // An unfinished run is refused before the output directory is claimed:
    // claiming first would leave qc/nf-seqc_session.txt behind, and refuse
    // the retry once the instrument has finished writing.
    def analysis = null
    def analyses = 0 // how many Analysis/<n> the run has (Illumina, without --fastq_dir)
    def run_metrics = false
    if ( platform == 'illumina' ) {
        def missing = [ 'RTAComplete.txt', 'CopyComplete.txt' ].findAll { m -> !file("${run_dir}/${m}").exists() }
        requireRunComplete( run_id, missing, flag( params.allow_incomplete ) )
        // InterOp's run metrics need RunInfo.xml and InterOp/. A run kept
        // only as its FASTQ and sample sheet has neither (the 71 NextSeq runs
        // of Jan-Jul 2026, gbi-data-platform-tracking#91): report without the
        // run-metrics section rather than fail, as for a run without
        // Demultiplex_Stats.csv.
        def no_interop = [ 'RunInfo.xml', 'InterOp' ].findAll { m -> !file("${run_dir}/${m}").exists() }
        run_metrics = !no_interop
        if ( !run_metrics ) {
            log.warn "Run ${run_id} has no ${no_interop.join(' or ')}; the report will have no Illumina run metrics (%PF, occupancy, Q30, phasing)."
        }
        if ( fastq_dir && params.illumina_analysis != null ) {
            log.warn "--illumina_analysis ${params.illumina_analysis} is ignored with --fastq_dir: the FASTQ and BCL Convert reports come from ${fastq_dir}."
        }
        analysis = fastq_dir ? null : illuminaAnalysis( run_dir, params.illumina_analysis )
        analyses = fastq_dir ? 0 : illuminaAnalyses( run_dir ).size()
        // Checked here too (ILLUMINA_QC repeats it): failing inside the
        // subworkflow would leave the output directory claimed.
        def fastq_root = fastq_dir ?: ( analysis != null ? run_dir.resolve( "Analysis/${analysis}" ) : run_dir )
        def r1s = ( files("${fastq_root}/**/*_R1_001.fastq.gz") + files("${fastq_root}/*_R1_001.fastq.gz") )
            .findAll { f -> f.exists() && !f.name.startsWith('Undetermined') }
        if ( !r1s ) {
            error "No *_R1_001.fastq.gz found under ${fastq_root}. Has the run been demultiplexed? Point --fastq_dir at the FASTQ directory if they live elsewhere, or pick another analysis with --illumina_analysis."
        }
    }
    else if ( platform == 'aviti' ) {
        // AVITI writes RunUploaded.json ("outcome":"OutcomeCompleted") once
        // the run is fully copied off the instrument: every sequencing run in
        // the prep zone has one (2026-11-25), runs still being written do not.
        // A marker with another outcome (a failed upload) counts as missing.
        def marker  = file("${run_dir}/RunUploaded.json")
        def outcome = marker.exists() ? ( marker.text =~ /"outcome"\s*:\s*"([^"]*)"/ ).with { m -> m.find() ? m.group(1) : null } : null
        def missing = !marker.exists() ? [ 'RunUploaded.json' ]
            : outcome && outcome != 'OutcomeCompleted' ? [ "RunUploaded.json with outcome OutcomeCompleted (it says ${outcome})".toString() ]
            : []
        requireRunComplete( run_id, missing, flag( params.allow_incomplete ) )
        if ( run_manifest && !run_manifest.isFile() ) {
            error "--run_manifest ${run_manifest} is not a file. Pass the corrected RunManifest.csv itself."
        }
        if ( run_manifest && !( run_manifest.text =~ /(?im)^\s*\[SAMPLES\]/ ) ) {
            error "--run_manifest ${run_manifest} is not an Element run manifest: it has no [SAMPLES] section."
        }
        if ( run_manifest ) {
            log.info "nf-seqc: demultiplexing with ${run_manifest}, not the run folder's RunManifest.csv"
        }
    }
    else if ( platform == 'nanopore' ) {
        // Acquisitions found where the POD5 are (--pod5_dir or the run
        // folder); final_summary looked for beside them and in the run
        // folder, where MinKNOW writes it, wherever the POD5 were moved.
        def unfinished = nanoporeUnfinished( pod5_dir ?: run_dir, run_dir ).collect { acq -> "${acq}/final_summary_*.txt".toString() }
        requireRunComplete( run_id, unfinished, flag( params.allow_incomplete ) )
        def layout = nanoporeLayoutCheck( pod5_dir ?: run_dir, params.barcode_kit )
        if ( layout.errors ) {
            error "Run ${run_id} has read folders the pipeline does not handle yet: ${layout.errors.join(', ')}. Their reads would be counted twice (EIT-GBI/nf-seqc#24). Move them out of the run folder, or point --pod5_dir at the folders to process."
        }
        // As NANOPORE_QC checks them, but here, before the claim.
        def folders = ontPod5Folders( [:], pod5_dir ?: run_dir, flag( params.include_failed ), params.barcode_kit )
        if ( !folders ) {
            error "No *.pod5 found under ${pod5_dir ?: run_dir}. Point --pod5_dir at the POD5 directory if they live elsewhere."
        }
        def no_kit = folders.findAll { m, _dir -> m.barcoded && !m.kit }
        if ( no_kit ) {
            error "${no_kit[0][0].flowcell} is barcoded but its final_summary names no barcoding kit. Pass --barcode_kit (e.g. SQK-RBK114-24)."
        }
        layout.warnings.each { w ->
            log.warn "Acquisition ${w} uses a barcoding kit but has no barcode folders: it will not be demultiplexed and comes out as one sample (EIT-GBI/nf-seqc#24)."
        }
    }
    else if ( platform == 'pacbio' ) {
        // The run folder, not --bam_dir: metadata/ (transferdone) stays with
        // the run wherever the BAMs were moved.
        requireRunComplete( run_id, revioUnfinishedCells( run_dir ), flag( params.allow_incomplete ) )
        // As PACBIO_QC checks them, but here, before the claim: no BAM, and
        // two BAMs that would be published under one name.
        def root = bam_dir ?: run_dir
        def bams = ( files("${root}/**/*.hifi_reads*.bam") + files("${root}/*.hifi_reads*.bam") )
            .findAll { f -> f.exists() && !f.name.contains('.unassigned.') }
            .unique()
        if ( !bams ) {
            error "No *.hifi_reads*.bam found under ${root}. Point --bam_dir at the SMRT Cell output if it lives elsewhere."
        }
        revioSamples( [:], bams.sort() )
    }
    // Not in the chain above: on another platform it would skip that
    // platform's checks.
    if ( platform != 'illumina' && params.illumina_analysis != null ) {
        log.warn "--illumina_analysis is for Illumina runs; ignored on a ${platform} run."
    }
    // Likewise, but an error, not a warning: whoever passed it meant to correct the samples.
    if ( platform != 'aviti' && run_manifest ) {
        error "--run_manifest is for AVITI runs; run ${run_id} looks like ${platform}."
    }

    checkAnalysisFolder( workflow.outputDir, analysis, analyses, run_dir.name )
    claimOutput( workflow.outputDir, workflow.sessionId.toString(), workflow.resume, flag( params.overwrite ), by_name )
    // claimOutput made qc/. Which Analysis_<m> this delivery belongs in, if
    // it is ever moved down a level (see checkAnalysisFolder()).
    if ( analysis != null ) {
        workflow.outputDir.resolve( 'qc/nf-seqc_analysis.txt' ).text = "${analysis}\n"
    }
    log.info "nf-seqc: publishing to ${workflow.outputDir}"

    ch_run = channel.value( tuple( [ id: run_id, run: run_id, platform: platform, analysis: analysis ], run_dir ) )

    ch_reads    = channel.empty()
    ch_bam      = channel.empty()
    ch_reports  = channel.empty() // instrument vendors' own HTML reports, made by the pipeline
    ch_files    = channel.empty() // more files for scientists in qc/ that MultiQC does not read
    ch_barcoding = channel.empty() // Nanopore: dorado's per-read barcode calls, per flow cell
    ch_qc       = channel.empty()
    ch_metrics  = channel.empty()
    ch_versions = channel.empty()
    ch_check    = channel.empty() // long-read BAMs as delivered, for BAM_CHECK
    def check_reads = 10000       // reads scanned for modified-base tags per BAM

    if ( platform == 'illumina' ) {
        ILLUMINA_QC( ch_run, fastq_dir, run_metrics, flag( params.include_undetermined ), max_undetermined )
        // The FASTQ are the instrument's, so copy them to make them publishable.
        COPY_READS( ILLUMINA_QC.out.reads.map { meta, fastqs -> tuple( meta, fastqs, fastqs.collect { f -> f.name } ) } )
        ch_files    = ILLUMINA_QC.out.files
        ch_reads    = COPY_READS.out.reads
        ch_qc       = ILLUMINA_QC.out.qc
        ch_metrics  = ILLUMINA_QC.out.metrics
        ch_versions = ILLUMINA_QC.out.versions
    }
    else if ( platform == 'aviti' ) {
        AVITI_QC( ch_run, run_manifest, flag( params.include_undetermined ), max_undetermined )
        ch_reads    = AVITI_QC.out.reads
        ch_reports  = AVITI_QC.out.report
        ch_files    = AVITI_QC.out.files
        ch_qc       = AVITI_QC.out.qc
        ch_versions = AVITI_QC.out.versions
    }
    else if ( platform == 'nanopore' ) {
        NANOPORE_QC( ch_run, pod5_dir, flag( params.include_failed ), params.barcode_kit, params.basecall.model, max_undetermined, params.min_barcode_reads as long )
        ch_bam      = NANOPORE_QC.out.bam
        ch_check    = NANOPORE_QC.out.bam
        ch_barcoding = NANOPORE_QC.out.barcoding
        ch_qc       = NANOPORE_QC.out.qc
        ch_versions = NANOPORE_QC.out.versions
    }
    else if ( platform == 'pacbio' ) {
        PACBIO_QC( ch_run, bam_dir, max_undetermined, pacbio_min_p1, pacbio_max_p2 )
        // The HiFi BAM are the instrument's, so copy them to make them
        // publishable, with their PacBio index (.bam.pbi) where there is one,
        // renamed after the sample: <sample>.hifi_reads.bam. The instrument's
        // names (<movie>.hifi_reads.<barcode>.bam) stay in the prep zone.
        COPY_READS( PACBIO_QC.out.reads.map { meta, bam ->
            def pbi  = file( "${bam}.pbi" )
            def name = "${meta.id}.hifi_reads.bam".toString()
            pbi.exists()
                ? tuple( meta, [ bam, pbi ], [ name, "${name}.pbi".toString() ] )
                : tuple( meta, [ bam ], [ name ] )
        } )
        ch_reads    = COPY_READS.out.reads
        ch_check    = COPY_READS.out.reads
        ch_qc       = PACBIO_QC.out.qc
        ch_versions = PACBIO_QC.out.versions
    }
    else {
        error "Unknown --platform '${platform}'. Expected one of: illumina, aviti, nanopore, pacbio."
    }

    // Every delivered long-read BAM: intact (quickcheck), and which modified
    // bases its reads carry. Unassigned / unclassified BAMs are checked and
    // warned about, but get no General Statistics row of their own.
    BAM_CHECK( ch_check, check_reads )
    def expect_mods = platform == 'nanopore' && params.basecall.modified_bases && params.basecall.modified_bases.toString() != 'false'
    ch_bam_check = BAM_CHECK.out.check
        .map { meta, tsv -> [ meta, bamCheckRow( tsv.text ) ] }
        .toList()
        .flatMap { checked ->
            bamCheckWarnings( checked.collect { c -> c[1] }, expect_mods, 'BAM_CHECK' )
            // Rows for the BAMs reported as samples only, under their sample
            // name: not a failed-reads BAM, a barcode under
            // --min_barcode_reads, or a restarted flow cell's second BAM
            // (meta.report false), and not the unassigned/unclassified reads
            // unless --include_failed.
            def rows  = checked.findAll { meta, _row -> meta.report != false && !meta.unassigned && ( meta.barcode != 'unclassified' || flag( params.include_failed ) ) }
                .collect { meta, row -> [ meta, row + [ id: meta.report_id ?: row.id ] ] }
            // Sorted, so the table (a MultiQC input) is the same on every run
            // and -resume does not rerun MULTIQC for nothing.
            def table = bamCheckTable( rows.collect { c -> c[1] }.sort { r -> r.id }, check_reads )
            table ? [ table ] : []
        }
        .collectFile( name: 'bam_check_mqc.tsv' )
    ch_qc       = ch_qc.mix( ch_bam_check )
    ch_versions = ch_versions.mix( BAM_CHECK.out.versions_samtools )

    // The run's sample sheet for scientists: one row per sample, as the
    // platform's extractor reads it from the run folder (AVITI: from
    // --run_manifest when given, the samples bases2fastq split the reads by).
    SAMPLE_METADATA( ch_run, run_manifest ?: [] )
    ch_versions = ch_versions.mix( SAMPLE_METADATA.out.versions_python )

    BATCH_REPORT( ch_qc, ch_versions, channel.value(run_id), multiqc_config )

    // Publish the [meta, files] channels as-is. Two traps to be aware of, both
    // of which fail silently rather than erroring:
    //
    //  - Do NOT reshape a channel with flatMap before publishing. That loses the
    //    task provenance the output block needs and publishes nothing. `map` is
    //    fine, as are tuple channels straight off a process.
    //  - Only task outputs can be published. Illumina FASTQ and Revio HiFi
    //    uBAM are written by the instrument, so COPY_READS copies them into a
    //    task first; AVITI (bases2fastq) FASTQ and Nanopore (dorado demux)
    //    uBAM are task outputs already.
    publish:
    reads    = ch_reads
    bam      = ch_bam
    qc       = ch_qc
    qc_files = ch_files.mix( BATCH_REPORT.out.data )
    barcoding = ch_barcoding
    metrics  = ch_metrics
    report   = BATCH_REPORT.out.report.mix( ch_reports )
    samplesheet = SAMPLE_METADATA.out.samplesheet
    versions = BATCH_REPORT.out.versions
}

// Run folder layout ("option C", agreed with the team on 2026-11-13): what
// scientists open sits at the top of the run folder (the reports and the
// reads), and everything else (FastQC, MultiQC inputs, run metrics, versions,
// the publish claim) goes in qc/.
output {
    reads {
        path '.'
    }
    // Nanopore per-sample uBAM. Renamed after the sample: dorado demux names
    // them <kit>_barcodeNN.bam under demux/.
    bam {
        path { meta, bam -> bam >> "${meta.id}.bam" }
    }
    // The MultiQC report, and on AVITI Element's own <run>_QC.html.
    report {
        path '.'
    }
    // <run>_samplesheet.csv: at the top with the report, as scientists use it
    // to find which sample is which.
    samplesheet {
        path '.'
    }
    qc {
        path 'qc'
    }
    // FastQC HTML, bases2fastq's index tables and log, and the MultiQC data
    // folder (the report's tables as text).
    qc_files {
        path 'qc'
    }
    // dorado writes demux/barcoding_summary.txt in every flow cell's task;
    // renamed so several flow cells do not overwrite each other.
    barcoding {
        path { meta, summary -> summary >> "qc/${meta.id}.barcoding_summary.txt" }
    }
    // One-row-per-run CSV: CSVs from several runs concatenate into one table.
    metrics {
        path 'qc'
    }
    versions {
        path 'qc'
    }
}
