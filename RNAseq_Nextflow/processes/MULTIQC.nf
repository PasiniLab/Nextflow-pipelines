process MULTIQC {
    label 'process_low'
    debug false

    publishDir "${params.publish_dir}/01qc/multiqc", mode: 'copy', pattern: "*.html"
    publishDir "${params.publish_dir}/00log/multiqc/", mode: 'copy', pattern: "*.log"

    input:
    path(qc_input_dir)

    output:
    path("multiqc_report.html")
    path("multiqc.log")



    script:
    
    """
    multiqc --file-list ${qc_input_dir} -f -v -n multiqc_report 2> multiqc.log
    """   
}
