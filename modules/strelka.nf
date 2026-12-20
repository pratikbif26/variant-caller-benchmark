process call_manta {
    input:
    tuple val(id), path(bam), path(bai)
    path ref
    path idx
    output:
    tuple val(id), path("${id}.candidateSmallIndels.vcf.gz"), path("${id}.candidateSmallIndels.vcf.gz.tbi")
    script:
    """
    configManta.py --bam ${bam} --referenceFasta ${ref} --exome --runDir manta
    manta/runWorkflow.py -m local -j ${task.cpus} -g 4
    cp manta/results/variants/candidateSmallIndels.vcf.gz ${id}.candidateSmallIndels.vcf.gz
    cp manta/results/variants/candidateSmallIndels.vcf.gz.tbi ${id}.candidateSmallIndels.vcf.gz.tbi
    """
    stub:
    "touch ${id}.candidateSmallIndels.vcf.gz ${id}.candidateSmallIndels.vcf.gz.tbi"
}

process call_strelka {
    publishDir params.outdir, mode: 'copy'
    input:
    tuple val(id), path(bam), path(bai), path(cand), path(cand_tbi)
    path ref
    path idx
    output:
    tuple val("${id}_st"), path("${id}.st.vcf.gz"), path("${id}.st.vcf.gz.tbi")
    script:
    """
    configureStrelkaGermlineWorkflow.py --bam ${bam} --referenceFasta ${ref} --exome \
      --indelCandidates ${cand} --runDir strelka
    strelka/runWorkflow.py -m local -j ${task.cpus} -g 4
    cp strelka/results/variants/variants.vcf.gz ${id}.st.vcf.gz
    cp strelka/results/variants/variants.vcf.gz.tbi ${id}.st.vcf.gz.tbi
    """
    stub:
    "touch ${id}.st.vcf.gz ${id}.st.vcf.gz.tbi"
}
