process CatFastq {

    tag "$meta.id"

    input:
    tuple val(meta), path(r1, stageAs: 'r1/?/*'), path(r2, stageAs: 'r2/?/*')

    output:
    tuple val(meta), path("*_merged_R*.fq.gz"), emit: fastq
    tuple val(task.process), val('cat'), eval("cat --version | sed -n '1s/.* //p'"), topic: versions

    script:
    def merge_r2 = meta.single_end ? '' : "cat $r2 > ${meta.id}_merged_R2.fq.gz"
    """
    cat $r1 > ${meta.id}_merged_R1.fq.gz
    $merge_r2
    """

}
