process MERGE {
    label 'process_single'
    tag "${meta.sample}"
    debug true

    input:
    // stageAs puts each file in its own subfolder, so two lanes whose files share a name don't collide
    tuple val(meta), path(reads, stageAs: "lane*/*")

    output:
    tuple val(meta), path("*.merged.fastq.gz"), emit: m_reads

    script:
    def prefix = meta.sample
    def files  = reads instanceof List ? reads : [reads]

    if (meta.SE) {
        // Single-end: every file is an R1
        """
        echo "Merging ${files.size()} SE files for ${prefix}"
        cat ${files.join(' ')} > ${prefix}.merged.fastq.gz
        """
    } else {
        // Paired-end: main.nf passes [L1_R1, L1_R2, L2_R1, L2_R2, ...]
        // so R1s are at even positions (0, 2, 4...) and R2s at odd positions (1, 3, 5...)
        if (files.size() % 2 != 0)
            error "MERGE: odd number of FASTQ files for paired-end sample ${prefix}: ${files}"

        def read1 = (0..<files.size()).step(2).collect { files[it] }
        def read2 = (1..<files.size()).step(2).collect { files[it] }
        """
        cat ${read1.join(' ')} > ${prefix}_1.merged.fastq.gz
        cat ${read2.join(' ')} > ${prefix}_2.merged.fastq.gz
        """
    }
}