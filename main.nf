process align {
    input:
    tuple val(id), path(r1), path(r2)
    path ref
    output:
    tuple val(id), path("${id}.sorted.bam")
    script:
    "echo 'align: real command not added yet' >&2; exit 1"
    stub:
    "touch ${id}.sorted.bam"
}

process mark_duplicates {
    input:
    tuple val(id), path(bam)
    output:
    tuple val(id), path("${id}.md.bam"), path("${id}.md.bam.bai")
    script:
    "echo 'mark_duplicates: not added yet' >&2; exit 1"
    stub:
    "touch ${id}.md.bam ${id}.md.bam.bai"
}

process call_variants {
    input:
    tuple val(id), path(bam), path(bai)
    path ref
    path fai
    output:
    tuple val(id), path("${id}.vcf.gz")
    script:
    "echo 'call_variants: not added yet' >&2; exit 1"
    stub:
    "touch ${id}.vcf.gz"
}

process evaluate_happy {
    input:
    tuple val(id), path(vcf)
    path truth
    path bed
    path ref
    path fai
    output:
    path "${id}.happy.csv"
    script:
    "echo 'evaluate_happy: not added yet' >&2; exit 1"
    stub:
    "touch ${id}.happy.csv"
}

process summarize {
    publishDir params.outdir, mode: 'copy'
    input:
    path csvs
    output:
    path "summary.csv"
    script:
    "echo 'summarize: not added yet' >&2; exit 1"
    stub:
    "touch summary.csv"
}

workflow {
    reads = Channel.of([ 'sample',
        file(params.r1, checkIfExists: true),
        file(params.r2, checkIfExists: true) ])
    ref   = file(params.ref,   checkIfExists: true)
    fai   = file(params.fai,   checkIfExists: true)
    truth = file(params.truth, checkIfExists: true)
    bed   = file(params.bed,   checkIfExists: true)

    align(reads, ref)
    mark_duplicates(align.out)
    call_variants(mark_duplicates.out, ref, fai)
    evaluate_happy(call_variants.out, truth, bed, ref, fai)
    summarize(evaluate_happy.out.collect())
}
