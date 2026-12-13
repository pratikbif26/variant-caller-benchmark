process align {
    input:
    tuple val(id), path(r1), path(r2)
    path ref
    path idx
    output:
    tuple val(id), path("${id}.sorted.bam")
    script:
    """
    bwa mem -t ${task.cpus} -R '@RG\\tID:${id}\\tSM:${id}\\tPL:ILLUMINA\\tLB:${id}' ${ref} ${r1} ${r2} \
      | samtools sort -@ 2 -m 500M -o ${id}.sorted.bam -
    """
    stub:
    "touch ${id}.sorted.bam"
}

process mark_duplicates {
    publishDir params.outdir, mode: 'copy', pattern: '*.txt'
    input:
    tuple val(id), path(bam)
    output:
    tuple val(id), path("${id}.md.bam"), path("${id}.md.bam.bai"), emit: bam
    path "${id}.dup_metrics.txt"
    script:
    """
    conda run -n gatk423 gatk --java-options -Xmx4g MarkDuplicates \
      -I ${bam} -O ${id}.md.bam -M ${id}.dup_metrics.txt
    samtools index ${id}.md.bam
    """
    stub:
    "touch ${id}.md.bam ${id}.md.bam.bai ${id}.dup_metrics.txt"
}

process call_variants {
    publishDir params.outdir, mode: 'copy'
    input:
    tuple val(id), path(bam), path(bai)
    path ref
    path idx
    path dict
    output:
    tuple val(id), path("${id}.hc.vcf.gz"), path("${id}.hc.vcf.gz.tbi")
    script:
    """
    gatk() { conda run -n gatk423 gatk --java-options -Xmx4g "\$@"; }

    gatk HaplotypeCaller -R ${ref} -I ${bam} -O raw.vcf.gz

    gatk SelectVariants -V raw.vcf.gz --select-type-to-include SNP -O snp.vcf.gz
    gatk VariantFiltration -V snp.vcf.gz -O snp.f.vcf.gz \
      --filter-name QD2 --filter-expression "QD < 2.0" \
      --filter-name QUAL30 --filter-expression "QUAL < 30.0" \
      --filter-name SOR3 --filter-expression "SOR > 3.0" \
      --filter-name FS60 --filter-expression "FS > 60.0" \
      --filter-name MQ40 --filter-expression "MQ < 40.0" \
      --filter-name MQRS --filter-expression "MQRankSum < -12.5" \
      --filter-name RPRS --filter-expression "ReadPosRankSum < -8.0"

    gatk SelectVariants -V raw.vcf.gz --select-type-to-include INDEL --select-type-to-include MIXED -O indel.vcf.gz
    gatk VariantFiltration -V indel.vcf.gz -O indel.f.vcf.gz \
      --filter-name QD2 --filter-expression "QD < 2.0" \
      --filter-name QUAL30 --filter-expression "QUAL < 30.0" \
      --filter-name FS200 --filter-expression "FS > 200.0" \
      --filter-name RPRS20 --filter-expression "ReadPosRankSum < -20.0"

    gatk MergeVcfs -I snp.f.vcf.gz -I indel.f.vcf.gz -O ${id}.hc.vcf.gz
    """
    stub:
    "touch ${id}.hc.vcf.gz ${id}.hc.vcf.gz.tbi"
}

process evaluate_happy {
    publishDir params.outdir, mode: 'copy'
    container 'jmcdani20/hap.py:v0.3.12'
    input:
    tuple val(id), path(vcf), path(tbi)
    path truth
    path truth_tbi
    path bed
    path cds
    path ref
    path idx
    output:
    path "${id}.summary.csv"
    script:
    """
    /opt/hap.py/bin/hap.py ${truth} ${vcf} -f ${bed} -T ${cds} -r ${ref} \
      -o ${id} --engine=vcfeval --threads ${task.cpus}
    """
    stub:
    "touch ${id}.summary.csv"
}

process summarize {
    publishDir params.outdir, mode: 'copy'
    input:
    path csvs
    output:
    path "summary.csv"
    script:
    """
    head -n1 ${csvs} > summary.csv
    grep -h ',PASS,' ${csvs} >> summary.csv
    """
    stub:
    "touch summary.csv"
}
