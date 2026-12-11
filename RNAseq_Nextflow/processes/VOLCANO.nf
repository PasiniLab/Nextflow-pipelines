process VOLCANO {
    label 'process_low'
    debug true

    publishDir "${params.publish_dir}/04deseq2/${contrast_id}/log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}", mode:'copy', pattern: "*.pdf"
    publishDir "${params.publish_dir}/04deseq2/${contrast_id}/log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}", mode:'copy', pattern: "*.png"
    publishDir "${params.publish_dir}/00log/deseq2/volcano", mode:'copy', pattern: "*.log"

    input:
    tuple val(log2fc), val(pval), val(contrast_id), path(filtered_deg)

    output:
    path("${contrast_id}_volcano_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.pdf"), emit: volcano_pdf
    path("${contrast_id}_volcano_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.png"), emit: volcano_png
    path("${contrast_id}_volcano_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.log"), emit: log


    script:    
    """
    Rscript --vanilla ${params.ext_scripts}/volcano.R \
    ${filtered_deg} ${log2fc} ${pval} \
    ${contrast_id} \
    "${contrast_id}_volcano_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.pdf" \
    "${contrast_id}_volcano_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.png" \
    ${params.ext_scripts} \
    > ${contrast_id}_volcano_log2fc${log2fc}_pval${pval}_fpkm${params.fpkm}.log 2>&1     

    """

}
