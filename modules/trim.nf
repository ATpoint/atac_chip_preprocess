// Adapter and quality trimming

process Trim {

    tag "$meta.id"

    label 'process_trim'

    input:
    tuple val(meta), path(reads, stageAs: '?/*')
    val(args)

    output:
    tuple val(meta), path("${meta.id}_trimmed*.fq.gz"), emit: fastq
    path("${meta.id}_fastp.html"), emit: html
    path("${meta.id}_fastp.json"), emit: json
    tuple val(task.process), val('fastp'), eval("fastp --version 2>&1 | sed 's/fastp //'"), topic: versions

    script:
    def in_out = meta.single_end
        ? "--in1 $reads --out1 ${meta.id}_trimmed.fq.gz"
        : "--in1 ${reads[0]} --in2 ${reads[1]} --out1 ${meta.id}_trimmed_R1.fq.gz --out2 ${meta.id}_trimmed_R2.fq.gz"
    """
    fastp $args $in_out --thread $task.cpus --json ${meta.id}_fastp.json --html ${meta.id}_fastp.html
    """

}
