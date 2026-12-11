include { MERGE                   } from "./processes/MERGE.nf"
include { STAR_ALIGN                   } from "./processes/STAR_ALIGN.nf"
include { TRIM                   } from "./processes/TRIM.nf"
include { FEATURE_COUNTS                   } from "./processes/FEATURE_COUNTS.nf"
include { BAM2BIGWIG                   } from "./processes/BAM2BIGWIG.nf"
include { DIFF_EXP                   } from "./workflows/DIFF_EXP.nf"
include { QC                   } from "./workflows/QC.nf"

workflow { 
    
    // RNA-Seq processing pipeline: handles FASTQ merging, trimming, alignment, quantification, differential expression, and QC.
    // Inputs: sample sheet and contrast file; Outputs: aligned BAMs, BigWig, count matrices, DE results, and QC reports.
    
    // 0. Validate inputs before anything is submitted
    def unitRows  = file(params.samplesheet, checkIfExists: true).readLines().drop(1)
                        .findAll { it.trim() }.collect { it.split('\t', -1) as List }
    def contrRows = file(params.contrasts,   checkIfExists: true).readLines().drop(1)
                        .findAll { it.trim() }.collect { it.split('\t', -1) as List }

    if (!unitRows)  error "No samples in ${params.samplesheet}"
    if (!contrRows) error "No contrasts in ${params.contrasts}"

    unitRows.each { r ->
        if (r.size() < 3) error "units.tsv: need tab-separated sample, condition, fq1[, fq2] -> ${r}"
        r[2..-1].findAll { it }.each { fq -> file(fq, checkIfExists: true) }
    }
    def conditions = unitRows.collect { it[1] } as Set
    contrRows.each { r ->
        if (r.size() != 2) error "contrasts.tsv: need 2 tab-separated columns (treated, control) -> ${r}"
        r.each { g -> if (!(g in conditions)) error "contrasts.tsv: condition '${g}' is not in units.tsv" }
    }
    unitRows.groupBy { it[1] }.each { cond, rows ->
        if (rows.collect { it[0] }.unique().size() < 2)
            log.warn "Condition '${cond}' has fewer than 2 samples: DESeq2 needs replicates"
    }

    // 1. Input Sample sheet tuple(meta, [fastq1, fastq2])
    Channel
    .fromPath(params.samplesheet) 
    .splitCsv(header:false, sep:"\t", skip:1)
    .map { row ->
        def sample = row[0]
        def condition = row[1]
        def fq1 = row[2]
        def fq2 = row[3]
        if (!fq2) {
            def meta = [sample:sample, SE:true, condition:condition]
            def fastqs = [fq1]
            tuple(meta, fastqs)
        } else {
            def meta = [sample:sample, SE:false, condition:condition]
            def fastqs = [fq1, fq2]
            tuple(meta, fastqs)
        }
        
    }
    .groupTuple()
    .branch {
        meta, fastqs ->
            single: fastqs.size() == 1
                return [ meta, fastqs.flatten() ]
            multiple: fastqs.size() > 1
                return [ meta, fastqs.flatten() ]
    }
    .set {ch_fastq}

    // 2. Merge FASTQs (same sample, multiple lanes)
    MERGE(ch_fastq.multiple)
    .m_reads
    .mix(ch_fastq.single)
    .set { ch_merge }

    // 3. Optional trimming
    if (params.trimming == true) {
        TRIM(ch_merge)
        .t_reads
        .set { ch_processed }
    }else{
    	ch_merge
        .set{ ch_processed }
    }

    // 4. Alignment with STAR 
    def index   
    if (params.genome == "mouse") {
        index = params.star_index_mouse
    }else if (params.genome == "human") {
        index = params.star_index_human
    } else {         
        error "Error: The organism you specified as genome in the nextflow.config file is not supported. Supported: ['mouse', 'human']"
    }
    

    STAR_ALIGN( ch_processed, index )
    .bam_bai
    .set { ch_STAR_align }

    // 5. Generate BigWig files
    BAM2BIGWIG( ch_STAR_align )

    // 6. Count with FeatureCounts: tuple(sample_info, featureCounts_file)
    ch_featureCounts = FEATURE_COUNTS( ch_STAR_align )
    .featureCounts

    // 7. Prepare thresholds for DE analysis -> tuple(log2fc, pval)
    ch_thresholds = Channel
    .fromList(params.log2fc)
    .combine(Channel.fromList(params.de_pval))
    .map { it -> new ArrayList(it) }
    
    // 8. Input Contrasts: tuple(group1, group2, contrast_label, contrast_id)
    ch_contrasts = Channel
    .fromPath(params.contrasts)
    .splitCsv(header: false, sep: "\t", skip: 1)
    .map { row -> 
        def treated = row[0]
        def reference = row[1]
        def contrast = "${treated} vs ${reference}"
        def file_name = contrast.replaceAll(" ", "_")
        tuple(treated, reference, contrast, file_name)
    } 

    // 9. Collect all featureCounts output files -> list of files
    ch_featureCounts
    .map { sample_info, file -> file }
    .collect()
    .set { all_featureCounts_files }

    // 10. Run differential expression analysis
    DIFF_EXP( ch_thresholds, ch_contrasts, all_featureCounts_files )

    // 11. Run quality control report generation
    QC( ch_processed, ch_STAR_align, STAR_ALIGN.out.out_files, FEATURE_COUNTS.out.summary, STAR_ALIGN.out.rmdup_log)

}
