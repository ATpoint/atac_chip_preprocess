// Chromosome sizes from the header of a BAM file

process Chromsizes {

    input:
    path(bam)

    output:
    path("chromsizes.txt"), emit: chromsizes
    tuple val(task.process), val('samtools'), eval("samtools --version | sed -n '1s/samtools //p'"), topic: versions

    script:
    """
    samtools view -H $bam \\
    | awk 'BEGIN {FS = OFS = "\\t"} \$1 == "@SQ" {sub("SN:", "", \$2); sub("LN:", "", \$3); print \$2, \$3}' \\
    | LC_ALL=C sort -k1,1 > chromsizes.txt
    """

}
