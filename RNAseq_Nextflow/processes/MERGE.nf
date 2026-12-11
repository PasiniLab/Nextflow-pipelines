process MERGE {
    // general resource requirements
    
    debug true

    input:
    tuple val(meta), val(reads)

    output:
    tuple val(meta), path("*.merged.fastq.gz"), emit: m_reads

    script: 
    def prefix = meta.sample
    
    if (meta.SE) {
        // Single-end: just merge R1s
        def read1 = reads.flatten()
        """
        echo "Merging SE files for ${meta.sample}"
        cat ${read1.join(' ')} > ${prefix}.merged.fastq.gz
        """
    } else {
        // Paired-end: merge R1s and R2s separately
        def read1 = reads.findAll { it.toString().contains('_R1_') }
        def read2 = reads.findAll { it.toString().contains('_R2_') }
        """
        echo "Merging PE R1 files for ${meta.sample}"
        cat ${read1.join(' ')} > ${prefix}_1.merged.fastq.gz
        echo "Merging PE R2 files for ${meta.sample}"
        cat ${read2.join(' ')} > ${prefix}_2.merged.fastq.gz
        """
    }
    
}
