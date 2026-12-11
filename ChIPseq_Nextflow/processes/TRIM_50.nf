process TRIM_50{
    debug true

    publishDir "${params.publish_dir}/00log/trim", mode: 'copy', pattern: "*.log"

    input: 
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.trimmed_length.fastq.gz"), emit: t_reads
    tuple val(meta), path("${meta.sample}.log"), emit: log

    script:
    def prefix = meta.sample

    if (meta.SE) {
        """
        seqtk trimfq ${params.length_seqtk_params} "${reads[0]}" \
            2> "${prefix}.log" | gzip -c > "${prefix}.trimmed_length.fastq.gz"
        """
    } else {
        """
        seqtk trimfq ${params.length_seqtk_params} "${reads[0]}" \
            2> "${prefix}.log" | gzip -c > "${prefix}_1.trimmed_length.fastq.gz"

        seqtk trimfq ${params.length_seqtk_params} "${reads[1]}" \
            2>> "${prefix}.log" | gzip -c > "${prefix}_2.trimmed_length.fastq.gz"
        """
    }
}