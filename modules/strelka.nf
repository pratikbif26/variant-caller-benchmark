process call_strelka {
    publishDir params.outdir, mode: 'copy'
    input:
    tuple val(id), path(bam), path(bai)
    path ref
    path idx
    output:
    tuple val("${id}_st"), path("${id}.st.vcf.gz"), path("${id}.st.vcf.gz.tbi")
    script:
    """
    run() { conda run -n strelka "\$@"; }
    run configManta.py --bam ${bam} --referenceFasta ${ref} --exome --runDir manta
    run manta/runWorkflow.py -m local -j ${task.cpus} -g 4
    run configureStrelkaGermlineWorkflow.py --bam ${bam} --referenceFasta ${ref} --exome \
      --indelCandidates manta/results/variants/candidateSmallIndels.vcf.gz --runDir strelka
    run strelka/runWorkflow.py -m local -j ${task.cpus} -g 4
    cp strelka/results/variants/variants.vcf.gz ${id}.st.vcf.gz
    cp strelka/results/variants/variants.vcf.gz.tbi ${id}.st.vcf.gz.tbi
    """
    stub:
    "touch ${id}.st.vcf.gz ${id}.st.vcf.gz.tbi"
}
