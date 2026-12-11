# Replace promoter coordinates (cols 6-8) with full transcript coordinates from a GTF.
# Usage: gawk -f promoter_to_transcript.awk transcripts.gtf promoter_overlaps.bed
# GTF is 1-based inclusive, BED is 0-based half-open: start = GTF start - 1.
# If a transcript_id appears more than once in the GTF, the first occurrence is used.
BEGIN { FS = OFS = "\t" }

# First file: read transcript records from the GTF
FNR == NR {
    if ($3 != "transcript") next
    tid = ""
    if (match($9, /transcript_id "([^"]+)"/, a)) tid = a[1]
    if (tid != "" && !(tid in tx_start)) {
        tx_chr[tid]   = $1
        tx_start[tid] = $4 - 1
        tx_end[tid]   = $5
    }
    next
}

# Second file: promoter-overlap BED; col 9 is the transcript_id
{
    tid = $9
    if (tid in tx_start) {
        $6 = tx_chr[tid]; $7 = tx_start[tid]; $8 = tx_end[tid]
        print
    } else {
        print "WARNING: transcript_id not found in GTF: " tid > "/dev/stderr"
    }
}

