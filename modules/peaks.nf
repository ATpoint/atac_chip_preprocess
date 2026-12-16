// Peak calling and removal of peaks that overlap the blacklist

process Peaks {

    tag "$meta.id"

    label 'process_peaks'

    input:
    tuple val(meta), path(data) // cutsites for ATAC-seq, else BAM
    path(blacklist)
    val(species)
    val(atacseq)
    val(args)

    output:
    tuple val(meta), path("${meta.id}_peaks.narrowPeak"), emit: peaks
    path("${meta.id}_peaks.bed"), emit: summits
    tuple val(task.process), val('macs2'), eval("macs2 --version | sed 's/macs2 //'"), topic: versions
    tuple val(task.process), val('bedtools'), eval("bedtools --version | sed 's/bedtools v//'"), topic: versions

    script:
    def format = atacseq ? 'BED' : (meta.single_end ? 'BAM' : 'BAMPE')
    def filter = blacklist
        ? "bedtools intersect -v -a ${meta.id}_all_peaks.narrowPeak -b $blacklist"
        : "cat ${meta.id}_all_peaks.narrowPeak"
    """
    export OPENBLAS_NUM_THREADS=1 # should keep blas library from unwanted multithreading

    macs2 callpeak $args --tempdir ./ -f $format -g $species -t $data -n ${meta.id}_all

    $filter > ${meta.id}_peaks.narrowPeak

    # Keep the summits of the peaks that passed the filter
    awk 'BEGIN {FS = OFS = "\\t"} NR == FNR {keep[\$4]; next} \$4 in keep' ${meta.id}_peaks.narrowPeak ${meta.id}_all_summits.bed > ${meta.id}_peaks.bed
    """

}
