include { FASTQC                   } from '../processes/FASTQC.nf'
include { PHANTOM_PEAK_QUAL                   } from '../processes/PHANTOM_PEAK_QUAL.nf'
include { INSERT_SIZE                   } from '../processes/INSERT_SIZE.nf'
include { PLOT_FINGERPRINT                   } from '../processes/PLOT_FINGERPRINT.nf'
include { MULTIQC                   } from '../processes/MULTIQC.nf'

workflow QC {
    
    take:
    ch_merge
    ch_final_al
    ch_tocall
    filtered
    excel
    alignlog
    alignduplog

    main:
    FASTQC( ch_merge )

    ch_final_al
    .map { meta, bam, other -> [meta, bam] }
    .set { bams4QC }

    PHANTOM_PEAK_QUAL( bams4QC.filter { meta, bam -> meta.is_input == "FALSE" } )

    // Insert size only exists for paired-end data
    INSERT_SIZE( bams4QC.filter { meta, bam -> !meta.SE } )

    PLOT_FINGERPRINT( ch_tocall )

    alignlog.collect{it[1]}.ifEmpty([])
    .mix ( FASTQC.out.collect{it[1]}.ifEmpty([]) )
    .mix ( INSERT_SIZE.out.txt.collect{it[1]}.ifEmpty([]) )
    .mix ( PHANTOM_PEAK_QUAL.out.collect{it[1]}.ifEmpty([]) )
    .mix ( alignduplog.collect{it[1]}.ifEmpty([]) )
    .mix ( PLOT_FINGERPRINT.out.metrics.collect{it[1]}.ifEmpty([]) )
    .mix ( PLOT_FINGERPRINT.out.metrics.collect{it[2]}.ifEmpty([]) )
    .mix ( excel.collect{it[1]}.ifEmpty([]) )
    .set { multiqc_input }

    multiqc_input_ch = multiqc_input
    .collectFile(name: 'multiqc_input.txt', newLine: true, storeDir: params.publish_dir + "/01qc/multiqc") { it -> it.join('\n') }
    .map { file -> file.path }

    MULTIQC( multiqc_input_ch )

    emit:
    FASTQC.out
    MULTIQC.out
}