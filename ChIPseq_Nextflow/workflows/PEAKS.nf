include { CALL_PEAKS                   } from '../processes/CALL_PEAKS.nf'
include { CALL_BROADPEAKS                   } from '../processes/CALL_BROADPEAKS.nf'
include { FILTER_PEAKS                   } from '../processes/FILTER_PEAKS.nf'
include { ANNOTATE_PEAKS                   } from '../processes/ANNOTATE_PEAKS.nf'
include { MAKE_PROMOTERS } from '../processes/MAKE_PROMOTERS.nf'

workflow PEAKS {
    
    take:
    ch_final_al

    main:

    ch_final_al
    .combine(ch_final_al)
    .filter { meta1, bam1, x1, meta2, bam2, x2 ->
        meta1.control == meta2.sample && meta1.is_input == "FALSE"
    }
    .map { meta1, bam1, x1, meta2, bam2, x2 -> [meta1, [target: bam1, control: bam2]] }
    .set { ch_tocall }
    
    CALL_PEAKS(ch_tocall)
    .set { narrow_peaks }

    CALL_BROADPEAKS(ch_tocall)
    .set { broad_peaks }

    // only filtering narrow peaks, no need for broad peaks
    FILTER_PEAKS(narrow_peaks.narrowPeak)
    .set { filtered_peaks }
    
    if (params.promoter_gtf) {
        MAKE_PROMOTERS(
            file(params.promoter_gtf, checkIfExists: true),
            file("${params.ref_input}.fai", checkIfExists: true)
        )
        ch_promoters = MAKE_PROMOTERS.out.beds.collect()
        ch_gtf       = file(params.promoter_gtf)
    } else {
        log.warn "No promoter_gtf set for ${params.ref_name}: only ChIPseeker annotation will run"
        ch_promoters = Channel.value([])
        ch_gtf       = Channel.value([])
    }

    ANNOTATE_PEAKS( filtered_peaks.filt_bed, ch_promoters, ch_gtf )
    .set { annotated_peaks }

    emit:
    ch_tocall
    broad_peaks.broadPeak
    broad_peaks.gappedPeak
    filtered = filtered_peaks.filt_bed
    filtered_peaks.filt_summit
    annotated_peaks.other
    excel = narrow_peaks.xls
}