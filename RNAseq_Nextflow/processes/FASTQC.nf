process FASTQC {
    label 'process_low'
    debug false

    publishDir "${params.publish_dir}/01qc/fqc", mode: 'copy', pattern: "*.zip"
    publishDir "${params.publish_dir}/01qc/fqc", mode: 'copy', pattern: "*.html"
    publishDir "${params.publish_dir}/00log/fqc", mode: 'copy', pattern: "*.log"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.sample}_fastqc.zip"), emit: fastqc_zips
    path("${meta.sample}_fastqc.html"), emit: html
    path("${meta.sample}.log"), emit: log

    

    script:
    def R1 = reads[0]
    
    """
    ln -sf "${R1}" "${meta.sample}.fastq.gz"

    fastqc -f fastq -t ${task.cpus} "${meta.sample}.fastq.gz" \\
        2> "${meta.sample}.log"
    """

}