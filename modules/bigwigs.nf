// Bigwig tracks, not normalized. These are only for visual inspection, scaling is better done later with the
// scale factors from the differential analysis, see https://www.biostars.org/p/413626/#414440

process Bigwigs {

    tag "$meta.id"

    label 'process_bigwigs'

    input:
    tuple val(meta), path(data) // cutsites for ATAC-seq, else BAM
    path(chromsizes)
    val(atacseq)
    val(fragment_length)

    output:
    path("${meta.id}_extended_unscaled.bigwig"), emit: bigwig
    tuple val(task.process), val('bedtools'), eval("bedtools --version | sed 's/bedtools v//'"), topic: versions
    tuple val(task.process), val('bedGraphToBigWig'), eval("bedGraphToBigWig 2>&1 | sed -n 's/^bedGraphToBigWig v \\([0-9.]*\\).*/\\1/p' || true"), topic: versions

    script:
    // ATAC-seq: extend cutsites by 50bp to both sides
    // Other:    use fragments for paired-end data, and extend reads to the fragment length for single-end data
    def coverage = atacseq
        ? "bedtools slop -b 50 -g $chromsizes -i $data | bedtools genomecov -bga -i - -g $chromsizes"
        : "bedtools genomecov -bga -ibam $data ${meta.single_end ? "-fs $fragment_length" : '-pc'}"
    """
    export LC_ALL=C # bedGraphToBigWig needs this sort order

    $coverage | sort -k1,1 -k2,2n --parallel $task.cpus > ${meta.id}.bedGraph

    bedGraphToBigWig ${meta.id}.bedGraph $chromsizes ${meta.id}_extended_unscaled.bigwig

    rm ${meta.id}.bedGraph
    """

}
