process FILTER_DEG {
    label 'process_single'
    debug true

    publishDir "${params.publish_dir}/04deseq2/${contrast_id}/log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}", mode:'copy', pattern: "*.tsv"
    publishDir "${params.publish_dir}/00log/deseq2/filter/", mode:'copy', pattern : "*.log"

    input:
    tuple val(log2fc), val(pval), val(group1), val(group2), val(contrast_label), val(contrast_id), val(contrast_id2), path(table)

    output:
    tuple val(log2fc), val(pval), val(contrast_id), path("${contrast_id}_diffexp_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.tsv"), emit: filtered_deg
    path("${contrast_id}_diffexp_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.log")

    script:

    """    
    Rscript --vanilla ${params.ext_scripts}/filter_deg.R \
    ${table} ${log2fc} ${pval} ${params.fpkm} \
    "${contrast_id}_diffexp_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.tsv" \
    ${params.ext_scripts} 2> "${contrast_id}_diffexp_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.log"
    """
}