process RSEQC_INNERDIS {
    label 'process_low'
    debug false
    
    publishDir "${params.publish_dir}/01qc/rseqc/rseqc_innerdis", mode: 'copy', pattern: "*.inner_distance_freq.txt"
    publishDir "${params.publish_dir}/00log/rseqc/rseqc_innerdis", mode: 'copy', pattern: "*.log"


    input:
    tuple val(meta), path(bam), path(bai)
    path(annotation_bed)


    output:
    tuple val(meta), path("${meta.sample}.inner_distance_freq.txt"), emit: innerdis
    path("${meta.sample}_innerdis.log"), emit: log


    script:
    """
    inner_distance.py -r ${annotation_bed} -i ${bam} -o ${meta.sample} > "${meta.sample}_innerdis.log" 2>&1
    """   

}

