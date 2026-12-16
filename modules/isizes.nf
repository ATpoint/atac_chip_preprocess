// Insert sizes of paired-end data

process Isizes {

    tag "$meta.id"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    path("${meta.id}_isizes.txt"), emit: isizes, optional: true // picard writes no file if there are no pairs
    tuple val(task.process), val('picard'), eval("picard CollectInsertSizeMetrics --version 2>&1 | sed -n 's/^Version://p' || true"), topic: versions

    script:
    """
    picard CollectInsertSizeMetrics --INPUT $bam --OUTPUT ${meta.id}_isizes.txt --Histogram_FILE /dev/null \\
        --QUIET true --VERBOSITY ERROR --VALIDATION_STRINGENCY LENIENT
    """

}
