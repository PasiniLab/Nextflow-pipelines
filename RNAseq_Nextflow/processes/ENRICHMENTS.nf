process ENRICHMENTS {
    label 'process_low'
    debug true

    publishDir "${params.publish_dir}/04deseq2/${contrast_id}/log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}", mode:'copy', pattern: "*.xlsx"
    publishDir "${params.publish_dir}/00log/deseq2/enrichments", mode:'copy', pattern: "*.log"


    input:
    tuple val(log2fc), val(pval), val(contrast_id), path(filtered_deg)

    
    output:
    path("${contrast_id}_enrichments_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.xlsx")
    path("${contrast_id}_enrichments_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.log")

    script:
    """
    Rscript --vanilla ${params.ext_scripts}/enrichments.R \
    ${filtered_deg} \
    ${params.genome} \
    ${params.enrich_pval} \
    ${params.enrich_qval} \
    ${params.set_universe} \
    ${params.fpkm} \
    ${contrast_id}_enrichments_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.xlsx \
    ${params.ext_scripts} \
    > ${contrast_id}_enrichments_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.log 2>&1     
    """
}
