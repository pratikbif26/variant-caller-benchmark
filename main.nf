include { align; mark_duplicates; call_variants; evaluate_happy; summarize } from './modules/processes'

def need(p) {
    return file(p, checkIfExists: true)
}

workflow {
    reads = Channel.of([ 'HG001', need(params.r1), need(params.r2) ])
    ref   = need(params.ref)
    idx   = files("${params.ref}.*")

    align(reads, ref, idx)
    mark_duplicates(align.out)
    call_variants(mark_duplicates.out.bam, ref, idx, need(params.dict))
    evaluate_happy(call_variants.out, need(params.truth), need("${params.truth}.tbi"),
                   need(params.bed), need(params.cds), ref, idx)
    summarize(evaluate_happy.out.collect())
}
