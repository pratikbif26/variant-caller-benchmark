include { align; merge_bams } from './modules/align'
include { mark_duplicates; call_variants; evaluate_happy; summarize } from './modules/processes'
include { call_deepvariant } from './modules/deepvariant'
include { call_strelka } from './modules/strelka'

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

    align(reads, ref, idx)
    merge_bams(align.out.groupTuple())
    mark_duplicates(merge_bams.out)
    call_variants(mark_duplicates.out.bam, ref, idx, need(params.dict))
    call_deepvariant(mark_duplicates.out.bam, ref, idx)
    call_strelka(mark_duplicates.out.bam, ref, idx)
    evaluate_happy(call_variants.out.mix(call_deepvariant.out, call_strelka.out), need(params.truth),
                   need("${params.truth}.tbi"), need(params.bed), need(params.cds), ref, idx)
    summarize(evaluate_happy.out.collect())
}
