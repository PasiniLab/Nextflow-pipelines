process RSEQC_READDIS {
    label 'process_low'
    debug false

    publishDir "${params.publish_dir}/01qc/rseqc/rseqc_readdis", mode: 'copy', pattern: "*.read_distribution.txt"
    publishDir "${params.publish_dir}/00log/rseqc/rseqc_readdis", mode: 'copy', pattern: "*.log"


    input:
    tuple val(meta), path(bam), path(bai)
    path(annotation_bed)


    output:
    tuple val(meta), path("${meta.sample}.read_distribution.txt"), emit: readdis
    path("${meta.sample}_readdis.log"), emit: log


    script:
    """
    read_distribution.py -r ${annotation_bed} -i ${bam} > "${meta.sample}.read_distribution.txt" 2> "${meta.sample}_readdis.log"
    """   

}

