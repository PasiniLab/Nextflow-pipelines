process BAM2BIGWIG {
    label 'process_low'

    debug true

    publishDir "${params.publish_dir}/05bigwig", mode:'copy', pattern: "*.bw"
    publishDir "${params.publish_dir}/00log/bam2bigwig", mode:'copy', pattern: "*.log"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.sample}.bw"), emit: bigwigs
    tuple val(meta), path("${meta.sample}.log"), emit: log

    script:

    """

    bamCoverage --normalizeUsing CPM -bs 1 -b "${bam}" -o "${meta.sample}.bw" -p ${task.cpus} 2> "${meta.sample}.log"
    
    """
}