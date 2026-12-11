process TRIM{
    label 'process_medium'
    debug true

    publishDir "${params.publish_dir}/00log/trim", mode: 'copy', pattern: "*.log"

    input: 
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.trimmed.fastq.gz"), emit: t2_reads
    tuple val(meta), path("${meta.sample}.log"), emit: log

    script:
    def prefix = meta.sample

    if (meta.SE) {
        """
        fastp \
            -i "${reads[0]}" \
            -o "${prefix}.trimmed.fastq.gz" \
            ${params.adapter_polyG_fastp_params} \
            --thread ${task.cpus} \
            2>> "${prefix}.log"
        """
    } else {
        """
        fastp \
            -i "${reads[0]}" \
            -I "${reads[1]}" \
            -o "${prefix}_1.trimmed.fastq.gz" \
            -O "${prefix}_2.trimmed.fastq.gz" \
            ${params.adapter_polyG_fastp_params} \
            --thread ${task.cpus} \
            2>> "${prefix}.log"
        """
    }
}
