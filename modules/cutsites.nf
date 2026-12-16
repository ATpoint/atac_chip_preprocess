// ATAC-seq insertion events: 5' end of the reads, shifted by +4 (forward) and -5 (reverse)

process Cutsites {

    tag "$meta.id"

    label 'process_cutsites'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}_cutsites.bed.gz"), emit: cutsites
    tuple val(task.process), val('bedtools'), eval("bedtools --version | sed 's/bedtools v//'"), topic: versions
    tuple val(task.process), val('bgzip'), eval("bgzip --version | sed -n '1s/.* //p'"), topic: versions

    script:
    def sort_threads = Math.max(1, task.cpus.intdiv(2))
    def sort_memory  = task.memory.toMega().intdiv(2)
    """
    bedtools bamtobed -i $bam \\
    | mawk 'BEGIN {FS = OFS = "\\t"}
        \$6 == "+" {print \$1, \$2+4, \$2+5, ".", ".", \$6}
        \$6 == "-" {print \$1, \$3-5, \$3-4, ".", ".", \$6}' \\
    | LC_ALL=C sort -k1,1 -k2,2n -k3,3n -k6,6 -S ${sort_memory}M --parallel=$sort_threads \\
    | bgzip -l 6 -@ $task.cpus > ${meta.id}_cutsites.bed.gz
    """

}
