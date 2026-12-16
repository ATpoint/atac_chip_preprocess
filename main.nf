#! /usr/bin/env nextflow

include { paramsHelp; paramsSummaryLog; samplesheetToList; validateParameters } from 'plugin/nf-schema'

include { Align        } from './modules/align'
include { Bigwigs      } from './modules/bigwigs'
include { CatFastq     } from './modules/cat_fastq'
include { Chromsizes   } from './modules/chromsizes'
include { Cutsites     } from './modules/cutsites'
include { Fastqc       } from './modules/fastqc'
include { Filter       } from './modules/filter'
include { Frips        } from './modules/frips'
include { FripsCollect } from './modules/frips'
include { Isizes       } from './modules/isizes'
include { Multiqc      } from './modules/multiqc'
include { Peaks        } from './modules/peaks'
include { Trim         } from './modules/trim'

//------------------------------------------------------------------------
// Parameters, see nextflow_schema.json for the documentation.
// Those without default here get it from nextflow.config, because the
// config itself needs them, for example to publish the results.
//------------------------------------------------------------------------

params {

    help: Boolean = false

    // input
    samplesheet: String?
    index: String?
    atacseq: Boolean = true
    species: String = 'mm'

    // trimming and alignment
    do_not_trim: Boolean = false
    trim_additional: String = '--dont_eval_duplication -z 6'
    align_additional: String = '-X 2000 --very-sensitive'
    sort_additional: String = '-l 6'

    // filtering
    flag_remove: Integer = 3332
    chr_regex: String = '^chr([0-9]+|X|Y)$'
    min_mapq: Integer = 20
    filter_additional: String = ''

    // peaks, FRiPs and bigwigs
    macs_additional: String = ''
    filter_blacklist: Boolean = true
    blacklist: String?
    fragment_length: Integer = 250

    // defaults in nextflow.config
    outdir: String
    publishmode: String
    container: String
    environment: String
    pipeline_dir: String
    merge_dir: String
    keep_merge: Boolean
    fastqc_dir: String
    multiqc_dir: String
    trim_dir: String
    keep_trim: Boolean
    align_dir: String
    filter_dir: String
    bed_dir: String
    peaks_dir: String
    frip_dir: String
    bigwig_dir: String
    misc_dir: String

}

//------------------------------------------------------------------------
// Helper functions
//------------------------------------------------------------------------

// Stop if a required parameter is missing
def checkRequiredParams(args) {

    def missing = ['samplesheet', 'index'].findAll { name -> !args[name] }
    if (missing) {
        error("Missing required parameter(s): ${missing.collect { name -> "--${name}" }.join(', ')}")
    }

}

// Nextflow turns an empty value on the command line, such as --trim_additional '', into 'true'
def toolOptions(value) {
    return value == 'true' ? '' : value
}

// Options for macs2, either from the user or the default for the assay
def macsOptions(value, atacseq) {

    def options = toolOptions(value)
    if (options) {
        return options
    }

    return atacseq ? '--keep-dup=all --nomodel --extsize 100 --shift -50 --min-length 250' : '--keep-dup=all'

}

// Blacklist to filter the peaks, either from the user or the default for species and assay. Empty list if not used.
def blacklistFile(args) {

    if (!args.filter_blacklist) {
        return []
    }

    if (args.blacklist) {
        return file(args.blacklist, checkIfExists: true)
    }

    def blacklists = args.atacseq
        ? [hs: 'hg38/hg38_combined_blacklist_v2.bed', mm: 'mm10/mm10_combined_blacklist.bed']
        : [hs: 'hg38/hg38_encode_blacklist_v2.bed', mm: 'mm10/mm10_encode_blacklist_v2.bed']

    return file("${projectDir}/assets/${blacklists[args.species]}", checkIfExists: true)

}

// The samplesheet may contain $baseDir, $projectDir and $launchDir. Stops if the file does not exist.
def resolveFastq(path) {

    def resolved = path.toString()
        .replaceAll(/\$(baseDir|\{baseDir\}|projectDir|\{projectDir\})/, projectDir.toString())
        .replaceAll(/\$(launchDir|\{launchDir\})/, launchDir.toString())

    return file(resolved, checkIfExists: true)

}

// Combine all rows of a sample to [meta, r1, r2], r1 and r2 being lists with one file per technical replicate.
// Checks what a JSON schema cannot express, which is the consistency between the rows of a sample.
def groupSamples(rows) {

    def samples = rows
        .collect { sample, r1, r2 -> [sample: sample.toString(), r1: r1, r2: r2 ?: null] }
        .groupBy { row -> row.sample }

    def errors = []
    samples.each { id, reps ->
        def r1 = reps.collect { row -> row.r1 }
        def r2 = reps.findAll { row -> row.r2 }.collect { row -> row.r2 }
        if (r2 && r2.size() != r1.size()) {
            errors << "Sample ${id} has a mix of single-end and paired-end files"
        }
        if ((r1 + r2).toUnique().size() != (r1 + r2).size()) {
            errors << "Sample ${id} has duplicated fastq files"
        }
    }
    if (errors) {
        error("Validation of the samplesheet failed:\n- ${errors.join('\n- ')}")
    }

    return samples.collect { id, reps ->
        def r1 = reps.collect { row -> resolveFastq(row.r1) }
        def r2 = reps.findAll { row -> row.r2 }.collect { row -> resolveFastq(row.r2) }
        [[id: id, single_end: r2.isEmpty()], r1, r2]
    }

}

//------------------------------------------------------------------------
// Workflow
//------------------------------------------------------------------------

workflow {

    main:

    if (params.help) {
        log.info(paramsHelp())
        exit(0)
    }

    validateParameters()
    checkRequiredParams(params)
    log.info(paramsSummaryLog())

    // Samples with more than one fastq file per read are merged first
    ch_samples = channel
        .fromList(groupSamples(samplesheetToList(params.samplesheet, "${projectDir}/assets/schema_samplesheet.json")))
        .branch { _meta, r1, _r2 ->
            merge: r1.size() > 1
            single: true
        }

    CatFastq(ch_samples.merge)

    // From here on it is always [meta, reads]
    ch_fastq = ch_samples.single
        .map { meta, r1, r2 -> [meta, r1 + r2] }
        .mix(CatFastq.out.fastq)

    Fastqc(ch_fastq)
    ch_multiqc = Fastqc.out.zip

    if (!params.do_not_trim) {
        Trim(ch_fastq, toolOptions(params.trim_additional))
        ch_fastq = Trim.out.fastq
        ch_multiqc = ch_multiqc.mix(Trim.out.json)
    }

    // Align, mark duplicates, sort
    Align(ch_fastq, file(params.index, checkIfExists: true), toolOptions(params.align_additional), toolOptions(params.sort_additional))

    // All files have the same chromosome sizes. Always use the first file by name, so that -resume works.
    Chromsizes(
        Align.out.bam
            .map { _meta, bam, _bai -> bam }
            .toSortedList { a, b -> a.name <=> b.name }
            .filter { bams -> !bams.isEmpty() }
            .map { bams -> bams.first() }
            .first()
    )

    Filter(Align.out.bam, params.flag_remove, params.chr_regex, params.min_mapq, toolOptions(params.filter_additional))

    Isizes(Filter.out.bam.filter { meta, _bam, _bai -> !meta.single_end })

    // ATAC-seq uses the cutsites for peaks and bigwigs, everything else uses the alignments
    if (params.atacseq) {
        Cutsites(Filter.out.bam)
        ch_signal = Cutsites.out.cutsites
    } else {
        ch_signal = Filter.out.bam.map { meta, bam, _bai -> [meta, bam] }
    }

    Peaks(ch_signal, blacklistFile(params), params.species, params.atacseq, macsOptions(params.macs_additional, params.atacseq))

    // FRiPs can only be calculated for samples with peaks, the others are written to a file
    ch_peaks = Peaks.out.peaks.branch { _meta, peaks ->
        found: peaks.size() > 0
        none: true
    }

    ch_peaks.none
        .map { meta, _peaks -> meta.id }
        .collectFile(name: 'no_peaks.txt', storeDir: params.peaks_dir, newLine: true, sort: true)

    Frips(
        Filter.out.bam.map { meta, bam, _bai -> [meta, bam] }.join(ch_peaks.found),
        params.atacseq,
        params.fragment_length
    )

    FripsCollect(Frips.out.frips.collect())

    Bigwigs(ch_signal, Chromsizes.out.chromsizes, params.atacseq, params.fragment_length)

    // Every process sends its software versions to the topic 'versions'. Here they are formatted as YAML.
    ch_versions = channel.topic('versions')
        .map { process, tool, version -> [process.tokenize(':').last(), "  ${tool}: '${version}'"] }
        .unique()
        .groupTuple()
        .map { process, tools -> "${process}:\n${tools.sort().join('\n')}" }
        .mix(channel.of("Workflow:\n  Nextflow: '${workflow.nextflow.version}'\n  atac_chip_preprocess: '${workflow.manifest.version}'"))

    // MultiQC recognises the versions by the file name
    ch_versions_file = ch_versions.collectFile(name: 'software_mqc_versions.yml', newLine: true, sort: true)

    // MultiQC must not write into the topic as it waits for the topic to be complete
    Multiqc(
        ch_multiqc
            .mix(Align.out.flagstat, Filter.out.flagstat, Isizes.out.isizes, Frips.out.summary, ch_versions_file)
            .collect()
    )

    ch_versions
        .mix(Multiqc.out.version.map { version -> "Multiqc:\n  multiqc: '${version}'" })
        .collectFile(name: 'software_versions.yml', storeDir: params.pipeline_dir, newLine: true, sort: true)

    onComplete:

    if (workflow.success) {
        log.info("Pipeline completed! Results are in: ${params.outdir}")
    } else {
        log.error("Pipeline FAILED! See the error message above and .nextflow.log")
    }

}
