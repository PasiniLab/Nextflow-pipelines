process MAKE_PROMOTERS {
    label 'process_single'

    // Saved with the results so you know exactly which promoters were used
    publishDir "${params.publish_dir}/04peak_annot/promoters", mode: 'copy'

    input:
    path(gtf)
    path(fai)

    output:
    path("promoters_*.bed"), emit: beds

    script:
    """
    # \$1 = transcript_type filter ("" = all), \$2 = output file
    make_promoters() {
        gawk -v type="\$1" -f ${params.ext_scripts}/gtf_to_tss.awk ${gtf} \\
            | awk 'NR == FNR { ok[\$1] = 1; next } ok[\$1]' ${fai} - \\
            | bedtools slop -i stdin -g ${fai} -s -l ${params.bTSS} -r ${params.aTSS} \\
            | sort -k1,1 -k2,2n > "\$2"
    }

    make_promoters ""               promoters_all.bed
    make_promoters "protein_coding" promoters_proteinCoding.bed
    """
}