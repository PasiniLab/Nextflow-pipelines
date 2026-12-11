include { ALIGN                 } from '../processes/ALIGN.nf'
include { SPIKE_INDEXER         } from '../processes/SPIKE_INDEXER.nf'
include { CLEAN_SPIKE           } from '../processes/CLEAN_SPIKE.nf'
include { BAM2BIGWIG            } from '../processes/BAM2BIGWIG.nf'
include { COUNT_MAPPED_READS    } from '../processes/COUNT_MAPPED_READS.nf'

workflow SPIKES {

    take:
    spike_files // (meta, reads) of samples with spike = TRUE
    all_aligned // (meta, bam, bai) reference-genome alignments of all samples

    main:
    if (params.spike_index_exists == true) {
        spike_index = params.aligner == "Bowtie" ? params.spike_bowtie_index : params.spike_bowtie2_index
    } else {
        spike_index = SPIKE_INDEXER(params.aligner).index
    }

    ALIGN(spike_files, spike_index, true)
    .bamis
    .set { spiked_aligned }   // (meta, spike_bam, spike_bai)
    
    // Inner join on meta: keeps only spiked samples -> (meta, spike_bam, spike_bai, ref_bam, ref_bai)
    spiked_aligned
    .join(all_aligned)
    .map { meta, spike_bam, spike_bai, ref_bam, ref_bai ->
        [meta, [spike_bam, ref_bam, spike_bai, ref_bai]]   // CLEAN_SPIKE expects the spike BAM first
    }
    .set { ch_toclean }

    CLEAN_SPIKE( ch_toclean )
    .set {ch_cleaned}       // (meta, clean_ref_bam, clean_spike_bam)

    ch_cleaned
    .filter { meta, ref_bam, spike_bam -> meta.is_input == "TRUE" }
    .map    { meta, ref_bam, spike_bam -> tuple(meta, file(ref_bam), file(spike_bam)) }
    | COUNT_MAPPED_READS

    COUNT_MAPPED_READS.out.tsv
        .map { meta, tsv -> tsv }
        .collectFile(name: 'spike_counts_summary.tsv',
                     storeDir: "${params.publish_dir}/01qc/spike_counts",
                     keepHeader: true, sort: true)

    // Final alignments: cleaned BAMs for spiked samples + original BAMs for the others
    ch_cleaned
    .mix(all_aligned.filter { meta, bam, bai -> meta.spike == "FALSE" })
    .set {ch_final_al}

    // Bigwigs for non-spiked ChIP samples (inputs excluded: their control is themselves)
    ch_final_al
    .filter { meta, bam, other -> meta.spike == "FALSE" && meta.sample != meta.control }
    .map { meta, bam, other ->
        def files = [target:bam]
        def cmds = "${params.ext_scripts}/bam2bigwig_noSubtract.py"
        [meta, files, cmds]
    }
    .set { ch_1 }

    // Bigwigs for spiked ChIP samples, paired with their spike_control input
    ch_final_al
    .filter { it[0].spike == "TRUE" }
    .combine(ch_final_al)
    .filter { meta1, bam1, spike_bam1, meta2, bam2, spike_bam2 ->
        meta1.spike_control == meta2.sample && meta1.sample != meta1.spike_control
    }
    .map { meta1, bam1, spike_bam1, meta2, bam2, spike_bam2 ->
        def files = [target: bam1, spike: spike_bam1, ref_mm: bam2, ref_dm: spike_bam2]
        def cmds = "${params.ext_scripts}/bam2bigwig_spike_noSubtract.py"
        [meta1, files, cmds]
    }
    .set { ch_2 }

    BAM2BIGWIG( ch_1.mix(ch_2) )

    emit:
    ch_final_al
} 