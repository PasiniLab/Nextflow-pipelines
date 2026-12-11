include { CREATE_TABLES                   } from "../processes/CREATE_TABLES.nf"
include { CREATE_TABLES_DOWNSAMPLE                   } from "../processes/CREATE_TABLES_DOWNSAMPLE.nf"
include { DESEQ2                   } from "../processes/DESEQ2.nf"
include { GET_CONTRASTS                   } from "../processes/GET_CONTRASTS.nf"
include { PCA                   } from "../processes/PCA.nf"
include { FILTER_DEG                   } from "../processes/FILTER_DEG.nf"
include { ENRICHMENTS                   } from "../processes/ENRICHMENTS.nf"
include { VOLCANO                   } from "../processes/VOLCANO.nf"

workflow DIFF_EXP {
    take:
    thresholds_ch // tuple(log2fc, pval)
    contrasts_ch // tuple(group1, group2, contrast_label, contrast_id)
    all_featureCounts_files_ch // list of featureCounts path

    main:

    // 1. Create expression matrices: raw counts, FPKM, TPM
    if (!params.downsampling) {
        ch_tables=CREATE_TABLES( all_featureCounts_files_ch )
    } else {
        ch_tables=CREATE_TABLES_DOWNSAMPLE( all_featureCounts_files_ch )
    }

    // 2. Differential expression modeling
    DESEQ2( ch_tables.raw_counts )

    // 3. Prepare contrasts table
    GET_CONTRASTS( contrasts_ch, DESEQ2.out.rds, ch_tables.fpkm )  

    // 4. PCA visualization
    PCA( DESEQ2.out.rds )

    // 5. Generate combinations of thresholds and contrasts: tuple(log2fc, pval, group1, group2, contrast_label, contrast_id)
    ch_combinations = thresholds_ch
    .combine(contrasts_ch)
    .map { it -> new ArrayList(it) }

    // 6. Match each combination to the corresponding DE table: tuple(log2fc, pval, group1, group2, contrast_label, contrast_id, path("${contrast_id}_diffexp.tsv")
    deg_input = ch_combinations
    .combine(GET_CONTRASTS.out.table)
    .filter { it[5]==it[6]  // match contrast names: contrast_id of ch_combinations (6th) == contrast_id of GET_CONTRASTS.out.table (7th)
    }
    .map { it -> new ArrayList(it) }

    // 7. Filter DEGs using thresholds
    FILTER_DEG( deg_input )

    // 8. Functional enrichment
    if (params.perform_enrichment) {
        ENRICHMENTS( FILTER_DEG.out.filtered_deg )
    }

    // 9. Volcano plots
    VOLCANO( FILTER_DEG.out.filtered_deg )
}
