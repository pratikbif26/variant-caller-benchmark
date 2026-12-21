
process mark_duplicates {
    publishDir params.outdir, mode: 'copy', pattern: '*.txt'
    input:
    tuple val(id), path(bam)
    output:
    tuple val(id), path("${id}.md.bam"), emit: bam
    path "${id}.dup_metrics.txt"
    script:
    """
    gatk --java-options -Xmx4g MarkDuplicates \
      -I ${bam} -O ${id}.md.bam -M ${id}.dup_metrics.txt
    """
    stub:
    "touch ${id}.md.bam ${id}.dup_metrics.txt"
}

process call_variants {
    publishDir params.outdir, mode: 'copy'
    input:
    tuple val(id), path(bam), path(bai)
    path ref
    path idx
    path dict
    output:
    tuple val("${id}_hc"), path("${id}.hc.vcf.gz"), path("${id}.hc.vcf.gz.tbi")
    script:
    """
    gatk() { command gatk --java-options -Xmx4g "\$@"; }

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
    // with --stratification the extended table and the per-record VCF are published too
    publishDir params.outdir, mode: 'copy', pattern: params.stratification ? '*.{summary.csv,extended.csv,vcf.gz,vcf.gz.tbi}' : '*.summary.csv'
    input:
    tuple val(id), path(vcf), path(tbi), path(truth), path(truth_tbi), path(bed), path(cds)
    path ref
    path idx
    path strat_dir
    val strat_tsv
    output:
    path "${id}.summary.csv", emit: summary
    path "${id}.extended.csv"
    path "${id}.vcf.gz*"
    script:
    def strat = strat_tsv ? "--stratification ${strat_dir}/${strat_tsv}" : ''
    """
    /opt/hap.py/bin/hap.py ${truth} ${vcf} -f ${bed} -T ${cds} -r ${ref} \
      -o ${id} --engine=vcfeval --threads ${task.cpus} ${strat}
    """
    stub:
    "touch ${id}.summary.csv ${id}.extended.csv ${id}.vcf.gz ${id}.vcf.gz.tbi"
}


process summarize {
    publishDir params.outdir, mode: 'copy'
    input:
    path csvs
    output:
    path "summary.csv"
    script:
    """
    first=\$(ls *.summary.csv | head -n1)
    head -n1 \$first | sed 's/^/Sample,Caller,/' > summary.csv
    for f in *.summary.csv; do
      c=\$(basename \$f .summary.csv)
      grep ',PASS,' \$f | sed "s/^/\${c%_*},\$c,/" >> summary.csv
    done
    """
    stub:
    "touch summary.csv"
}
