process CREATE_TABLES_DOWNSAMPLE {

    // This process creates expression matrices (raw counts, FPKM, and TPM) from featureCounts output files.
    // Optionally, samples can be excluded, and in the downsample version, counts are normalized to the lowest-depth sample.


    label 'process_single'
    debug true
    
    publishDir "${params.publish_dir}/04deseq2/downsample", mode:'copy', pattern: "*.tsv"
    publishDir "${params.publish_dir}/00log/deseq2/downsample", mode:'copy', pattern: "create_tables.log"

    input:
    val(all_featureCounts_files_ch)


    output:
    path("tpm.tsv"), emit: tpm
    path("fpkm.tsv"), emit: fpkm
    path("raw_counts.tsv"), emit: raw_counts
    path("create_tables.log"), emit: log

    script:

    def input_files = all_featureCounts_files_ch.collect { it.toString() }.join(',')

    """

    echo "[CREATE_TABLES] Input files: ${input_files}" >> create_tables.log
    echo "[CREATE_TABLES] Exclude samples ${params.exclude}" >> create_tables.log

    Rscript --vanilla ${params.ext_scripts}/createTables_count_rpkm_tpm_downsampled.R \
    -d=${params.ext_scripts} -i=${input_files} -s=${params.seed} \
    -e="${params.exclude}" \
    -out1=raw_counts.tsv -out2=fpkm.tsv -out3=tpm.tsv \
    >> create_tables.log 2>&1
    """
}
