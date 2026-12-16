// Alignment, duplicate marking and sorting

process Align {

    tag "$meta.id"

    label 'process_align'

    input:
    tuple val(meta), path(reads, stageAs: '?/*')
    path(index, stageAs: 'index')
    val(align_args)
    val(sort_args)

    output:
    tuple val(meta), path("${meta.id}_raw.bam"), path("${meta.id}_raw.bam.bai"), emit: bam
    path("${meta.id}_raw.flagstat"), emit: flagstat
    tuple val(task.process), val('bowtie2'), eval("bowtie2 --version | sed -n '1s/.*version //p'"), topic: versions
    tuple val(task.process), val('samblaster'), eval("samblaster --version 2>&1 | sed 's/.*Version //'"), topic: versions
    tuple val(task.process), val('sambamba'), eval("sambamba --version 2>&1 | sed -n 's/^sambamba \\([0-9.]*\\).*/\\1/p' | sort -u"), topic: versions
    tuple val(task.process), val('samtools'), eval("samtools --version | sed -n '1s/samtools //p'"), topic: versions

    script:
    def use_reads = meta.single_end ? "-U $reads" : "-1 ${reads[0]} -2 ${reads[1]}"
    // sambamba needs some memory on top of what is used for sorting
    def sort_memory = (task.memory.toMega() * 0.8).intValue()
    """
    # The index folder must contain exactly one index, the name of it can be anything
    use_idx=\$(find -L index/ -name '*.rev.1.bt2*' ! -name '._*' | sed 's/\\.rev\\.1\\.bt2l*\$//')
    if [[ -z "\$use_idx" || \$(wc -l <<< "\$use_idx") -ne 1 ]]; then
        echo "The folder given by --index must contain exactly one bowtie2 index, found: \${use_idx:-none}" >&2
        exit 1
    fi

    bowtie2 -x "\$use_idx" $align_args --threads $task.cpus --rg-id ${meta.id} $use_reads \\
    | samblaster --quiet --ignoreUnmated \\
    | samtools view -O bam,level=1 -@ 1 -o ${meta.id}_raw_unsorted.bam

    sambamba sort $sort_args --tmpdir ./ -t $task.cpus -m ${sort_memory}M -o ${meta.id}_raw.bam ${meta.id}_raw_unsorted.bam

    rm ${meta.id}_raw_unsorted.bam

    samtools flagstat -@ $task.cpus ${meta.id}_raw.bam > ${meta.id}_raw.flagstat
    """

}
