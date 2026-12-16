process Fastqc {

    tag "$meta.id"

    input:
    tuple val(meta), path(reads, stageAs: '?/*')

    output:
    path("*.html"), emit: html
    path("*.zip"), emit: zip
    tuple val(task.process), val('fastqc'), eval("fastqc --version | sed 's/^FastQC v//'"), topic: versions

    script:
    // Name the files by sample, as files of different samples can have the same name
    def files = reads instanceof List ? reads : [reads]
    def links = files.withIndex().collect { fastq, i ->
        "ln -s $fastq ${meta.id}_R${i + 1}.fastq${fastq.name.endsWith('.gz') ? '.gz' : ''}"
    }
    """
    ${links.join('\n    ')}
    fastqc --outdir ./ --quiet ${meta.id}_R*.fastq*
    """

}
