process TRIM{
    // general resource requirements
    debug true
    label 'process_low'
    publishDir "${params.publish_dir}/00log/trim", mode: 'copy', pattern: "*.log"

    input: 
    tuple val(meta), val(reads)

    output:
    tuple val(meta), path("*.trimmed.fastq.gz"), emit: t_reads
    tuple val(meta), path("${meta.sample}.log"), emit: log

    script:
    def prefix = meta.sample

    if (meta.SE) {
        """
        fastp \
            -w ${task.cpus} \
            -i "${reads[0]}" \
            -o "${prefix}.trimmed.fastq.gz" \
            ${params.fastp_params} \
            2>> "${prefix}.log"
        """
    } else {
        """
        fastp \
            -w ${task.cpus} \
            -i "${reads[0]}" \
            -I "${reads[1]}" \
            -o "${prefix}_1.trimmed.fastq.gz" \
            -O "${prefix}_2.trimmed.fastq.gz" \
            ${params.fastp_params} \
            2>> "${prefix}.log"
        """
    }
}
