process call_deepvariant {
    publishDir params.outdir, mode: 'copy'
    container 'google/deepvariant:1.2.0'
    memory '8 GB'
    input:
    tuple val(id), path(bam), path(bai)
    path ref
    path idx
    output:
    tuple val("${id}_dv"), path("${id}.dv.vcf.gz"), path("${id}.dv.vcf.gz.tbi")
    script:
    """
    /opt/deepvariant/bin/run_deepvariant --model_type=WES --ref=${ref} --reads=${bam} \
      --output_vcf=${id}.dv.vcf.gz --num_shards=${task.cpus}
    """
    stub:
    "touch ${id}.dv.vcf.gz ${id}.dv.vcf.gz.tbi"
}
