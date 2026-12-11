process FEATURE_COUNTS {
    label 'process_medium'
    debug true

    publishDir "${params.publish_dir}/03featureCounts/${meta.sample}/", mode:'copy', pattern: "*.{featureCounts,featureCounts.summary,counts,rpkm}"
    publishDir "${params.publish_dir}/00log/featureCounts", mode:'copy', pattern: "*.log"


    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.sample}.featureCounts"), emit: featureCounts
    tuple val(meta), path("${meta.sample}.featureCounts.summary"), emit: summary
    tuple val(meta), path("${meta.sample}.counts"), emit: counts
    tuple val(meta), path("${meta.sample}.rpkm"), emit: rpkm
    tuple val(meta), path("${meta.sample}.log"), emit: log


    script:
    def sample = meta.sample
    // Paired-end: count FRAGMENTS, not reads (since Subread 2.0.2, -p alone counts each mate).
    // If `featureCounts -v` in the container is < 2.0.2, use just "-p".
    def pe = meta.SE ? "" : "-p --countReadPairs"
    def annot
    if (params.genome == "mouse") {
        annot = params.star_annotation_mouse
    }else if (params.genome == "human") {
        annot = params.star_annotation_human
    } else {         
        error "Error: The organism you specified as genome in the nextflow.config file is not supported. Supported: ['mouse', 'human']"
    }

    """
    featureCounts -T ${task.cpus} \
    -a ${annot} \
    -o "${sample}.featureCounts" \
    -p ${params.featcount_params} ${bam} > "${sample}.log" 2>&1

    # Create a file with the counts, another for RPKM and another for TPM
    cut -f 1,7 "${sample}.featureCounts" | tail -n +2 > "${sample}.counts"
    seqdepth=\$(awk '{sum+=\$2}END{print sum}' "${sample}.counts")
    awk -v s=\${seqdepth} 'BEGIN{OFS="\\t"}NR>2{print \$1,((\$7)*1000000*1000)/(\$6*s)}' "${sample}.featureCounts" > "${sample}.rpkm"
    """
}
