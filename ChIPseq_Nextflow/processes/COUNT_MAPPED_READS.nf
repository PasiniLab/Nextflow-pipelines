process COUNT_MAPPED_READS {
    label 'process_single'
    tag "${meta.sample}"

    publishDir "${params.publish_dir}/01qc/spike_counts", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(meta), path(ref_bam), path(spike_bam)

    output:
    tuple val(meta), path("${meta.sample}.spike_counts.tsv"), emit: tsv
    tuple val(meta), env(ref_reads), env(spike_reads), env(spike_pct), emit: counts

    script:
    // exclude unmapped (0x4), secondary (0x100), supplementary (0x800);
    // for paired-end count only read 1 (0x40) so each fragment counts once
    def flags = meta.SE ? "-F 0x904" : "-F 0x904 -f 0x40"
    """
    ref_reads=\$(samtools view -c ${flags} ${ref_bam})
    spike_reads=\$(samtools view -c ${flags} ${spike_bam})

    total=\$((ref_reads + spike_reads))
    if [ "\$total" -eq 0 ]; then
        spike_pct="0"
    else
        spike_pct=\$(awk -v s="\$spike_reads" -v t="\$total" 'BEGIN { printf "%.4f", 100 * s / t }')
    fi

    printf "sample\\tref_genome\\tspike_genome\\tref_reads\\tspike_reads\\tspike_pct\\n" > ${meta.sample}.spike_counts.tsv
    printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n" \\
        "${meta.sample}" "${params.ref_name}" "${params.spike_ref_name}" \\
        "\$ref_reads" "\$spike_reads" "\$spike_pct" >> ${meta.sample}.spike_counts.tsv
    """
}
