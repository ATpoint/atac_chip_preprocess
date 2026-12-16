// Filter alignments by chromosome, mapping quality and flag

process Filter {

    tag "$meta.id"

    label 'process_filter'

    input:
    tuple val(meta), path(bam), path(bai)
    val(flag_remove)
    val(chr_regex)
    val(min_mapq)
    val(args)

    output:
    tuple val(meta), path("${meta.id}_filtered.bam"), path("${meta.id}_filtered.bam.bai"), emit: bam
    path("${meta.id}_filtered.flagstat"), emit: flagstat
    tuple val(task.process), val('samtools'), eval("samtools --version | sed -n '1s/samtools //p'"), topic: versions

    script:
    """
    # Chromosomes to keep as BED file
    samtools idxstats $bam | grep -v '^\\*' > chromosomes.txt
    cut -f1 chromosomes.txt | grep -E '$chr_regex' > keep.txt || {
        echo 'No chromosome matches --chr_regex $chr_regex' >&2
        exit 1
    }
    awk 'BEGIN {FS = OFS = "\\t"} NR == FNR {keep[\$1]; next} \$1 in keep {print \$1, 0, \$2}' keep.txt chromosomes.txt > keep.bed

    samtools view $args --write-index -M -L keep.bed -q $min_mapq -F $flag_remove -@ $task.cpus \\
        -o ${meta.id}_filtered.bam##idx##${meta.id}_filtered.bam.bai $bam

    samtools flagstat ${meta.id}_filtered.bam > ${meta.id}_filtered.flagstat
    """

}
