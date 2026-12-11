process ALIGN {
    label 'process_high'
    debug true
    
    publishDir "${params.publish_dir}/02aln", mode: 'copy',
        saveAs: { filename -> meta.spike == "TRUE" ? null : filename }

    input:
    tuple val(meta), path(reads)
    val index 
    val spike

    output:
    tuple val(meta), path("*.bam"), path("*.bai"), emit: bamis
    tuple val(meta), val("${params.publish_dir}/00log/alignment/${spike == true ? meta.sample + '_spike' : meta.sample}/${meta.sample}.log"), emit: log
    tuple val(meta), val("${params.publish_dir}/00log/alignment/${spike == true ? meta.sample + '_spike' : meta.sample}/rmdup/${meta.sample}.log"), emit: rm_dup_log

    script:
    def prefix         = spike == true ? "${meta.sample}_spike" : meta.sample
    def logdir = "${params.publish_dir}/00log/alignment/${prefix}"
    def mem_per_thread = Math.max(1, (task.memory.toGiga() * 0.75 / task.cpus) as int)

    def align_cmd
    def mapq
    if (params.aligner == "Bowtie") {
        def opts  = meta.SE ? params.bowtie_global : "${params.bowtie_global} ${params.bowtie_pe}"
        def input = meta.SE ? "${reads[0]}" : "-1 ${reads[0]} -2 ${reads[1]}"
        align_cmd = "bowtie -p ${task.cpus} ${opts} -x ${index} ${input}"
        mapq      = ""          // -m 1 already keeps only unique reads; Bowtie1 MAPQ is always 255
    } else if (params.aligner == "Bowtie2") {
        def opts  = meta.SE ? params.bowtie2_global : "${params.bowtie2_global} ${params.bowtie2_pe}"
        def input = meta.SE ? "-U ${reads[0]}" : "-1 ${reads[0]} -2 ${reads[1]}"
        align_cmd = "bowtie2 -p ${task.cpus} ${opts} -x ${index} ${input}"
        mapq = "-q 30"     // same filter for SE and PE
    } else {
        error "Error: please pick an aligner between ['Bowtie', 'Bowtie2'] and specify it in params.config"
    }

    """
    mkdir -p ${logdir}/rmdup

    ${align_cmd} 2> ${logdir}/${meta.sample}.log \
    | samblaster --removeDups 2> ${logdir}/rmdup/${meta.sample}.log \
    | samtools view -b -F 4 ${mapq} - \
    | samtools sort -@ ${task.cpus} -m ${mem_per_thread}G -T ${prefix}.tmp -o ${prefix}.bam - 2>> ${logdir}/${meta.sample}.log

    samtools index ${prefix}.bam
    """
}
