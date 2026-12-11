process RSEQC_GTF2BED {
    label 'process_low'
    debug false

    publishDir "${params.publish_dir}/01qc/rseqc/rseqc_gtf2bed", mode: 'copy', pattern: "annotation.*"
    publishDir "${params.publish_dir}/00log/rseqc/rseqc_gtf2bed", mode: 'copy', pattern: "*.log"


    input:
    path(star_annotation)


    output:
    path("annotation.bed"), emit: bed
    path("annotation.pred"), emit: pred
    path("rseqc_gtf2bed.log"), emit: log


    script:
    """
    ${params.ext_resources}/gtfToGenePred ${star_annotation} annotation.pred \
    > rseqc_gtf2bed.log 2>&1

    ${params.ext_resources}/genePredToBed annotation.pred annotation.bed \
    >> rseqc_gtf2bed.log 2>&1
    """
}

