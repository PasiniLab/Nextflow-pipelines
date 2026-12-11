process RSEQC_STAT {
    label 'process_low'
    debug false

    publishDir "${params.publish_dir}/01qc/rseqc/rseqc_stat", mode: 'copy', pattern: "*.stats.txt"
    publishDir "${params.publish_dir}/00log/rseqc/rseqc_stat", mode: 'copy', pattern: "*.log"


    input:
    tuple val(meta), path(bam), path(bai)


    output:
    tuple val(meta), path("${meta.sample}.stats.txt"), emit: stat
    path("${meta.sample}_stat.log"), emit: log


    script:
    """
    bam_stat.py -i ${bam} > "${meta.sample}.stats.txt" 2> "${meta.sample}_stat.log"
    """    

}

