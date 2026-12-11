process RSEQC_GENECOVERAGE {
    label 'process_low'
    debug false

    publishDir "${params.publish_dir}/01qc/rseqc/rseqc_geneCoverage", mode: 'copy', pattern: "*.geneBodyCoverage.txt"
    publishDir "${params.publish_dir}/00log/rseqc/rseqc_geneCoverage", mode: 'copy', pattern: "*.log"


    input:
    tuple val(meta), path(bam), path(bai)
    path(annotation_bed)


    output:
    tuple val(meta), path("${meta.sample}.geneBodyCoverage.txt"), emit: genecoverage
    path("${meta.sample}_genecoverage.log"), emit: log


    script:
    """
    geneBody_coverage.py -r ${annotation_bed} -i ${bam} -o ${meta.sample} 2> "${meta.sample}_genecoverage.log"
    """   


}
