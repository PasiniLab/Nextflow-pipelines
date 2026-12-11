include { MERGE                   } from './processes/MERGE.nf'
include { TRIM                   } from './processes/TRIM.nf'
include { TRIM_50                   } from './processes/TRIM_50.nf'
include { ALIGN                   } from './processes/ALIGN.nf'
include { INDEXER                   } from './processes/INDEXER.nf'
include { SPIKES                   } from './workflows/SPIKES.nf'
include { PEAKS                   } from './workflows/PEAKS.nf'
include { QC                   } from './workflows/QC.nf'


workflow {

    // Check that every control / spike_control refers to a real sample
    def rows  = file(params.samplesheet).splitCsv(header: true, sep: '\t').findAll { it.sample?.trim() }
    def names = rows*.sample as Set
    rows.each { r ->
        if (!(r.control in names))
            error "Sample ${r.sample}: control '${r.control}' is not a sample in ${params.samplesheet}"
        if (r.spike?.trim()?.toUpperCase() == 'TRUE') {
            def sc = rows.find { it.sample == r.spike_control }
            if (!sc)
                error "Sample ${r.sample}: spike_control '${r.spike_control}' is not a sample in ${params.samplesheet}"
            if (sc.spike?.trim()?.toUpperCase() != 'TRUE')
                error "Sample ${r.sample}: its spike_control '${r.spike_control}' must also have spike = TRUE"
        }
    }

    // Check that an effective genome size exists for this genome and read length
    if (!params.egenome_size)
        error "No effective genome size for ${params.ref_name} at read length ${params.length_trimming ? params.length : params.read_length}. Use 50, 100 or 150."

    // create input channel from filename contained in INPUT parameter
    Channel
    .fromPath(params.samplesheet)
    .splitCsv(header: true, sep: '\t')
    .filter { row -> row.sample?.trim() }
    .map { row ->
        assert row.sample
        assert row.fq1

        // Normalise TRUE/FALSE columns (accepts true, True, " TRUE ", ...)
        def spike = row.spike?.trim()?.toUpperCase()
        if (!(spike in ['TRUE','FALSE']))
            error "Invalid spike '${row.spike}' for sample ${row.sample} (use TRUE or FALSE)"

        def is_input = row.is_input?.trim()?.toUpperCase()
        if (!(is_input in ['TRUE','FALSE']))
            error "Invalid is_input '${row.is_input}' for sample ${row.sample} (use TRUE or FALSE)"

        // fq2: empty, "null", "false" or "NA" all mean single-end
        def fq1 = file(row.fq1, checkIfExists: true)
        def fq2 = (row.fq2 && !(row.fq2.trim().toLowerCase() in ['null','false','na'])) \
                ? file(row.fq2, checkIfExists: true) : null

        def meta = [
            sample        : row.sample,
            SE            : !fq2,
            control       : row.control,
            spike         : spike,          // cleaned value
            is_input      : is_input,       // cleaned value
            spike_control : row.spike_control,
        ]

        tuple(meta, fq2 ? [fq1, fq2] : [fq1])
    }
    .groupTuple()
    .branch { meta, fastqs ->
        single: fastqs.size() == 1
            return [ meta, fastqs.flatten() ]
        multiple: fastqs.size() > 1
            return [ meta, fastqs.flatten() ]
    }
    .set { ch_fastq }


    // concatenate fastq files belonging to the same sample
    MERGE(ch_fastq.multiple)
    .m_reads
    .mix(ch_fastq.single)
    .set { ch_merge }

    // Optional length trimming
    ch_trimmed = params.length_trimming \
    ? TRIM_50(ch_merge).t_reads \
    : ch_merge

    // Optional adapter and polyG trimming
    ch_trimmed2 = params.adapter_polyG_trimming \
    ? TRIM(ch_trimmed).t2_reads \
    : ch_trimmed

    if (params.index_exists == true) {
        index = params.aligner == "Bowtie" ? params.bowtie_index : params.bowtie2_index
    } else {
        index = INDEXER(params.aligner).index
    }

    // perform sequence alignment using aligner specified in params
    ALIGN( ch_trimmed2, index, false )
    .bamis
    .set { ch_align }

    ch_trimmed2.branch {
        spike: it[0].spike == "TRUE"
        not_spike: it[0].spike == "FALSE"
    }
    .set { spiked_ch_trimmed2 }

    SPIKES(
        spiked_ch_trimmed2.spike, ch_align
    )

    PEAKS( SPIKES.out.ch_final_al )

    QC( ch_trimmed2, SPIKES.out.ch_final_al, PEAKS.out.ch_tocall, PEAKS.out.filtered, PEAKS.out.excel, ALIGN.out.log, ALIGN.out.rm_dup_log )
}
