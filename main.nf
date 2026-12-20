include { bwa_mem; sort_bam; merge_bams; index_bam } from './modules/align'
include { mark_duplicates; call_variants; evaluate_happy; summarize } from './modules/processes'
include { call_deepvariant } from './modules/deepvariant'
include { call_manta; call_strelka } from './modules/strelka'

def need(p) {
    return file(p, checkIfExists: true)
}

workflow {
    if (params.lanes) {
        reads = Channel.fromPath(params.lanes, checkIfExists: true)
            .splitCsv(header: true)
            .map { r -> tuple(r.lane, r.library, need(r.r1), need(r.r2)) }
    } else {
        reads = Channel.of(tuple('lane1', 'lib1', need(params.r1), need(params.r2)))
    }
    ref = need(params.ref)
    idx = files("${params.ref}.*")

    bwa_mem(reads, ref, idx)
    sort_bam(bwa_mem.out)
    merge_bams(sort_bam.out.groupTuple())
    mark_duplicates(merge_bams.out)
    index_bam(mark_duplicates.out.bam)
    call_variants(index_bam.out, ref, idx, need(params.dict))
    call_deepvariant(index_bam.out, ref, idx)
    call_manta(index_bam.out, ref, idx)
    call_strelka(index_bam.out.join(call_manta.out).map { it.flatten() }, ref, idx)
    evaluate_happy(call_variants.out.mix(call_deepvariant.out, call_strelka.out), need(params.truth),
                   need("${params.truth}.tbi"), need(params.bed), need(params.cds), ref, idx)
    summarize(evaluate_happy.out.collect())
}
