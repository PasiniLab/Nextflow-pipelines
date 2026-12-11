process GET_CONTRASTS {
    label 'process_single'
    debug true

    publishDir "${params.publish_dir}/04deseq2/${contrast_id}/", mode:'copy', pattern: "*.tsv"
    publishDir "${params.publish_dir}/04deseq2/${contrast_id}/", mode:'copy', pattern: "*.pdf"
    publishDir "${params.publish_dir}/00log/deseq2/", mode:'copy', pattern: "*.log"

    input:
    tuple val(group1), val(group2), val(contrast_label), val(contrast_id)
    path(rds)
    path(fpkm)

    output:
    tuple val(contrast_id), path("${contrast_id}_diffexp.tsv"), emit: table
    path("${contrast_id}_ma-plot.pdf"), emit: ma_plot
    path("${contrast_id}_pval-hist.pdf"), emit: pval_hist
    path("${contrast_id}_diffexp.log"), emit: log


    script:    
    def geneInfo
    if (params.genome == "mouse") {
        geneInfo = params.file_mouse
    }else if (params.genome == "human") {
        geneInfo = params.file_human
    } else {         
        error "Error: The organism you specified as genome in the nextflow.config file is not supported. Supported: ['mouse', 'human']"
    }

    """
    Rscript --vanilla ${params.ext_scripts}/get_DESeq2_contrasts.R \
    ${contrast_id}_diffexp.log \
    ${rds} \
    ${group1} ${group2} \
    ${params.lfcShrink} ${params.samplesheet} "${params.exclude}" ${fpkm} \
    ${geneInfo} ${params.column_used} ${params.column_toAdd} ${params.name_annotation} \
    ${contrast_id}_diffexp.tsv ${contrast_id}_ma-plot.pdf ${contrast_id}_pval-hist.pdf \
    ${params.ext_scripts}
    """
}
