include { bwa_mem; sort_bam; merge_bams; index_bam } from './modules/align'
include { mark_duplicates; call_variants; evaluate_happy; summarize } from './modules/processes'
include { call_deepvariant } from './modules/deepvariant'
include { call_manta; call_strelka } from './modules/strelka'

def need(p) {
    return file(p, checkIfExists: true)
}

workflow {
    if (!params.samplesheet) error "Provide --samplesheet (columns: sample,lane,library,r1,r2,truth,truth_bed,cds_bed)"
    rows = Channel.fromPath(params.samplesheet, checkIfExists: true).splitCsv(header: true)
    reads = rows.map { r -> tuple(r.sample, r.lane, r.library, need(r.r1), need(r.r2)) }
    // per-sample truth files, taken once per sample
    truths = rows.map { r -> tuple(r.sample, need(r.truth), need("${r.truth}.tbi"), need(r.truth_bed), need(r.cds_bed)) }.unique()
    ref = need(params.ref)
    idx = files("${params.ref}.*")

    bwa_mem(reads, ref, idx)
    sort_bam(bwa_mem.out)
    merge_bams(sort_bam.out.groupTuple())
    mark_duplicates(merge_bams.out)
    index_bam(mark_duplicates.out.bam)
    call_variants(index_bam.out.bam, ref, idx, need(params.dict))
    call_deepvariant(index_bam.out.bam, ref, idx)
    call_manta(index_bam.out.bam, ref, idx)
    call_strelka(index_bam.out.bam.join(call_manta.out).map { it.flatten() }, ref, idx)
    calls = call_variants.out.mix(call_deepvariant.out, call_strelka.out)
        .map { id, vcf, tbi -> tuple(id.replaceFirst(/_(hc|dv|st)$/, ''), id, vcf, tbi) }
        .combine(truths, by: 0)
        .map { sample, id, vcf, tbi, truth, truth_tbi, bed, cds -> tuple(id, vcf, tbi, truth, truth_tbi, bed, cds) }
    // optional: --stratification <dir>/stratification.tsv (name<TAB>bed per line, beds in the same dir)
    strat_dir = params.stratification ? file(params.stratification, checkIfExists: true).parent : file("${projectDir}/assets/NO_STRATIFICATION")
    strat_tsv = params.stratification ? file(params.stratification).name : ''
    evaluate_happy(calls, ref, idx, strat_dir, strat_tsv)
    summarize(evaluate_happy.out.summary.collect())
}
