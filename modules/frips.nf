// Fraction of reads in peaks

process Frips {

    tag "$meta.id"

    label 'process_frips'

    input:
    tuple val(meta), path(bam), path(peaks)
    val(atacseq)
    val(fragment_length)

    output:
    path("${meta.id}_frips.txt"), emit: frips
    path("${meta.id}.txt.summary"), emit: summary
    tuple val(task.process), val('featureCounts'), eval("featureCounts -v 2>&1 | sed -n 's/^featureCounts v//p'"), topic: versions

    script:
    // ATAC-seq:   count the same cutsites that are used for peak calling, see cutsites.nf
    // Paired-end: count fragments. This needs subread < 2.0.2, newer versions need --countReadPairs in addition.
    // Single-end: extend reads to the fragment length. --readExtension3 is the length that is added to the read.
    def args = atacseq
        ? '--readShiftType downstream --readShiftSize 4 --read2pos 5'
        : (meta.single_end ? '--readExtension3 \$extension' : '-p')
    """
    # SAF is 1-based while the peaks are 0-based
    awk 'BEGIN {FS = OFS = "\\t"} {print \$1":"\$2"-"\$3, \$1, \$2+1, \$3, "."}' $peaks > peaks.saf

    extension=\$(samtools view $bam | awk -v len=$fragment_length '{sum += length(\$10)} END {x = NR ? int(len - sum/NR + 0.5) : 0; print (x > 0 ? x : 0)}')

    featureCounts $args -a peaks.saf -F SAF -T $task.cpus -o ${meta.id}.txt $bam

    awk -v id=${meta.id} 'BEGIN {FS = OFS = "\\t"}
        \$1 == "Assigned" {signal = \$2}
        \$1 == "Unassigned_NoFeatures" {noise = \$2}
        END {total = signal + noise; printf "%s\\t%.6f\\n", id, (total > 0 ? signal / total : 0)}' ${meta.id}.txt.summary > ${meta.id}_frips.txt
    """

}

// One table for all samples, sorted by decreasing FRiP

process FripsCollect {

    input:
    path(frips)

    output:
    path("frips_all.txt")

    script:
    """
    cat $frips | LC_ALL=C sort -k2,2gr -k1,1 > frips_all.txt
    """

}
