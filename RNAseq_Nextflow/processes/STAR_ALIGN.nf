process STAR_ALIGN {
    label 'process_high_memory'
    debug true

    publishDir "${params.publish_dir}/02aln/${meta.sample}/", mode: 'copy', pattern: "*.bam*", enabled: params.save_bam
    publishDir "${params.publish_dir}/00log/alignments/", mode: 'copy', pattern: "*_al.log"
    publishDir "${params.publish_dir}/00log/alignments/rm_dup", mode: 'copy', pattern: "*_rmdup.log"
    publishDir "${params.publish_dir}/02aln/${meta.sample}/", mode: 'copy', pattern: "*.out"

    input:
    tuple val(meta), path(reads)
    val index 

    output:
    tuple val(meta), path("${meta.sample}.bam"), path("${meta.sample}.bam.bai"), emit: bam_bai
    tuple val(meta), path("${meta.sample}_al.log"), emit: log
    tuple val(meta), path("${meta.sample}_rmdup.log"), emit: rmdup_log
    tuple val(meta), path("${meta.sample}Log.final.out"), emit: out_files

    script: 
    def prefix = meta.sample
    def read_cmd = meta.SE ? "--readFilesIn ${reads[0]}" : "--readFilesIn ${reads[0]} ${reads[1]}"

    // STAR, samblaster and samtools sort run AT THE SAME TIME in one pipe,
    // so their memory adds up. Reserve ~34 GB for STAR's genome (mouse/human)
    // and give samtools sort what is left. -m is PER THREAD.
    def sort_t   = Math.max(1, (task.cpus / 2) as int)
    def sort_mem = ((task.memory.toMega() - 34000) / sort_t) as int
    sort_mem     = Math.min(4000, Math.max(768, sort_mem))   // 768 MB .. 4 GB per thread

    // Duplicates: always MARKED (flag 1024) so the rate is reported in _rmdup.log;
    // REMOVED from the BAM only if params.remove_dups = true (not recommended for RNA-seq without UMIs)
    def dedup = params.remove_dups ? "--removeDups" : ""

    """
    STAR --genomeDir ${index} \\
    --runThreadN ${task.cpus} \\
    ${read_cmd} \\
    --outFileNamePrefix ${prefix} \\
    --outSAMtype SAM --outStd SAM \\
    ${params.star_params} 2> ${prefix}_al.log \\
    | samblaster ${dedup} 2> ${prefix}_rmdup.log \\
    | samtools view -b -F 4 - \\
    | samtools sort -m ${sort_mem}M -@ ${sort_t} -o "${prefix}.bam" - 2>> ${prefix}_al.log

    samtools index -@ ${task.cpus} "${prefix}.bam" 2>> ${prefix}_al.log
    """
}
