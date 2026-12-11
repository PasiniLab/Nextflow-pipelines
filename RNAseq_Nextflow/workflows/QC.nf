include { FASTQC                   } from "../processes/FASTQC.nf"
include { RSEQC_GTF2BED                   } from "../processes/RSEQC_GTF2BED.nf"
include { RSEQC_STAT                   } from "../processes/RSEQC_STAT.nf"
include { RSEQC_INNERDIS                   } from "../processes/RSEQC_INNERDIS.nf"
include { RSEQC_READDIS                   } from "../processes/RSEQC_READDIS.nf"
include { RSEQC_GENECOVERAGE                   } from "../processes/RSEQC_GENECOVERAGE.nf"
include { MULTIQC                   } from "../processes/MULTIQC.nf"

workflow QC {
    take:
    fastq_processed 
    align_bam_bai
    align_out
    feature_summary
    align_rmdup

    main:

    // 1. fastqc
    FASTQC( fastq_processed )

    // 2. rseqc_gtf2bed
    def annot
    if (params.genome == "mouse") {
        annot = params.star_annotation_mouse
    }else if (params.genome == "human") {
        annot = params.star_annotation_human
    } else {         
        error "Error: The organism you specified as genome in the nextflow.config file is not supported. Supported: ['mouse', 'human']"
    }
    
    RSEQC_GTF2BED ( annot )

    // 3. rseqc_stat
    RSEQC_STAT( align_bam_bai )

    // 4. rseqc_innerdis
    RSEQC_INNERDIS( align_bam_bai.filter { meta, bam, bai -> !meta.SE }, RSEQC_GTF2BED.out.bed )

    // 5. rseqc_readdis
    RSEQC_READDIS( align_bam_bai, RSEQC_GTF2BED.out.bed )

    // 6. rseq_genecoverage
    RSEQC_GENECOVERAGE( align_bam_bai, RSEQC_GTF2BED.out.bed )

    // 7. collect all QC-relevant files
    FASTQC.out.fastqc_zips.collect{it[1]}.ifEmpty([])   // fastqc output is tuple val(meta), path(qc)
    .mix ( align_out.collect{it[1]}.ifEmpty([]) )
    .mix ( feature_summary.collect{it[1]}.ifEmpty([]) )
    .mix ( RSEQC_STAT.out.stat.collect{it[1]}.ifEmpty([]) )
    .mix ( RSEQC_INNERDIS.out.innerdis.collect{it[1]}.ifEmpty([]) )
    .mix ( RSEQC_READDIS.out.readdis.collect{it[1]}.ifEmpty([]) )
    .mix ( align_rmdup.collect{it[1]}.ifEmpty([]) )
    .mix ( RSEQC_GENECOVERAGE.out.genecoverage.collect{it[1]}.ifEmpty([]) )
    .set { multiqc_input }

    multiqc_input_ch = multiqc_input
    .collectFile(name: 'multiqc_input.txt', newLine: true, storeDir: params.publish_dir + "/01qc/multiqc") { it -> it.join('\n') }

    // 8. multiqc
    MULTIQC( multiqc_input_ch )






    


}
