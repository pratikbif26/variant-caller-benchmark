process align {
    input:
    tuple val(lane), val(lib), path(r1), path(r2)
    path ref
    path idx
    output:
    tuple val("HG001"), path("${lane}.sorted.bam")
    script:
    """
    bwa mem -t ${task.cpus} -R '@RG\\tID:${lane}\\tSM:HG001\\tPL:ILLUMINA\\tLB:${lib}' ${ref} ${r1} ${r2} \
      | samtools sort -@ 2 -m 500M -o ${lane}.sorted.bam -
    """
    stub:
    "touch ${lane}.sorted.bam"
}

process merge_bams {
    input:
    tuple val(id), path(bams)
    output:
    tuple val(id), path("${id}.sorted.bam")
    script:
    "samtools merge -@ ${task.cpus} ${id}.sorted.bam ${bams}"
    stub:
    "touch ${id}.sorted.bam"
}
