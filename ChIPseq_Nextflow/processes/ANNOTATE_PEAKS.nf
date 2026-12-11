process ANNOTATE_PEAKS {
    label 'process_low'
    debug true

    input:
    tuple val(meta), val(filt_bed)
    path(promoter_beds)   // promoters_<set>.bed from MAKE_PROMOTERS (empty = skip promoter annotation)
    path(gtf)             // same GTF used to build the promoters

    output:
    tuple val(meta), val("${dirs}.annot"), emit: annotated
    tuple val(meta), val("${dirs}_promoTargets.bed"), val("${dirs}_promoTargets.txt"), val("${dirs}_promoPeaks.bed"), val("${dirs}_distalPeaks.bed"), emit: other

    script:
    def sampledir = "${params.publish_dir}/04peak_annot/${meta.sample}_${meta.control}"
    def base      = file(filt_bed).baseName                 // e.g. SAMPLE_peaks_p10
    dirs = "${sampledir}/chipseeker/${base}"

    // ---- Promoter / transcript annotation, one block per promoter set (all, proteinCoding) ----
    def logroot = "${params.publish_dir}/00log/promoter_annot"
    def beds    = promoter_beds instanceof List ? promoter_beds.toList() : [promoter_beds]

    def promoter_cmds = beds.collect { bed ->
        def name = bed.baseName - 'promoters_'              // all, proteinCoding
        def out  = "${sampledir}/promoters_${name}/${base}"
        """
        # ---------- promoter set: ${name} ----------
        mkdir -p ${sampledir}/promoters_${name} ${logroot}

        # Every peak-promoter overlap
        bedtools intersect -a ${filt_bed} -b ${bed} -wa -wb \\
            > ${out}.promoter_overlaps.bed

        # Peaks overlapping at least one promoter, each peak once, sorted by position
        cut -f1-5 ${out}.promoter_overlaps.bed \\
            | sort -k4,4 -k1,1 -k2,2n -k3,3n \\
            | sort -u -k4,4 \\
            | sort -k1,1 -k2,2n -k3,3n \\
            > ${out}.promoter_peaks.bed

        # Promoter coordinates -> full transcript coordinates
        gawk -f ${params.ext_scripts}/promoter_to_transcript.awk ${gtf} \\
            ${out}.promoter_overlaps.bed \\
            > ${out}.transcript_overlaps.bed \\
            2> ${logroot}/${base}_${name}.log
        """
    }.join('\n')

    """
    # ---------- ChIPseeker annotation ----------
    mkdir -p ${sampledir}/chipseeker
    Rscript --vanilla ${params.ext_scripts}/PeakAnnot.R ${filt_bed} ${params.bTSS} ${params.aTSS} \\
        ${dirs}.annot ${dirs}_promoTargets.bed ${dirs}_promoTargets.txt ${dirs}_promoPeaks.bed ${dirs}_distalPeaks.bed ${params.ref_name}

    ${promoter_cmds}
    """
}