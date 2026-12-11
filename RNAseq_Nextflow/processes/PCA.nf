process PCA {
    label 'process_low'
    debug true

    publishDir "${params.publish_dir}/04deseq2/", mode:'copy'


    input:
    path(rds)

    output:
    path("pca_elipse_names_top${params.ntop}.pdf")
    path("pca_top${params.ntop}.pdf")
    path("pca_names_top${params.ntop}.pdf")

    script:

    """
    Rscript --vanilla ${params.ext_scripts}/plot-PCA.R \
    ${params.ntop} ${params.pca_labels} ${rds} \
    pca_elipse_names_top${params.ntop}.pdf pca_top${params.ntop}.pdf pca_names_top${params.ntop}.pdf
    """
}