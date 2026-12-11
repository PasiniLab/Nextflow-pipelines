process DESEQ2 {
    label 'process_low'
    debug true

    publishDir "${params.publish_dir}/04deseq2", mode:'copy', pattern: "*.rds"
    publishDir "${params.publish_dir}/04deseq2", mode:'copy', pattern: "*.tsv"
    publishDir "${params.publish_dir}/00log/deseq2", mode:'copy', pattern: "*.log"

    input:
    path(raw_counts)

    output:
    path("all.rds"), emit: rds
    path("normalized_counts.tsv"), emit: norm_counts
    path("init.log"), emit: log

    script:

    """
    Rscript --vanilla ${params.ext_scripts}/DESeq2.R \
    -c=${raw_counts} -s=${params.samplesheet} \
    -e="${params.exclude}" \
    -out1=all.rds -out2=normalized_counts.tsv \
    >> init.log 2>&1
    """
}