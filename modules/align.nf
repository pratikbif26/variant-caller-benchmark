process bwa_mem {
    input:
    tuple val(sample), val(lane), val(lib), path(r1), path(r2)
    path ref
    path idx
    output:
    tuple val(sample), val(lane), path("${lane}.sam")
    script:
    """
    bwa mem -t ${task.cpus} -R '@RG\\tID:${lane}\\tSM:${sample}\\tPL:ILLUMINA\\tLB:${lib}' ${ref} ${r1} ${r2} > ${lane}.sam
    """
    stub:
    "touch ${lane}.sam"
}

process sort_bam {
    input:
    tuple val(id), val(lane), path(sam)
    output:
    tuple val(id), path("${lane}.sorted.bam")
    script:
    """
    samtools sort -@ 2 -m 500M -o ${lane}.sorted.bam ${sam}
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

process index_bam {
    publishDir params.outdir, mode: 'copy', pattern: '*.md5'
    input:
    tuple val(id), path(bam)
    output:
    tuple val(id), path(bam), path("${bam}.bai"), emit: bam
    path "${id}.bam_body.md5"
    script:
    // md5 of the alignments without the header, to trace differences between runs
    """
    samtools index ${bam}
    echo "\$(samtools view ${bam} | md5sum | cut -d' ' -f1)  ${bam}" > ${id}.bam_body.md5
    """
    stub:
    "touch ${bam}.bai ${id}.bam_body.md5"
}
