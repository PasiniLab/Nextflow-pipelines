# One 1-bp TSS per transcript, as BED: chr start end transcript_id 0 strand gene_id gene_name
# Usage: gawk -v type=protein_coding -f gtf_to_tss.awk transcripts.gtf   (type empty = all transcripts)
BEGIN { FS = OFS = "\t" }
$3 == "transcript" {
    if (type != "" && $0 !~ ("transcript_type \"" type "\"")) next

    gene_id = "NA"; gene_name = "NA"; transcript_id = "NA"
    if (match($0, /gene_id "([^"]+)"/, a))       gene_id = a[1]
    if (match($0, /gene_name "([^"]+)"/, b))     gene_name = b[1]
    if (match($0, /transcript_id "([^"]+)"/, c)) transcript_id = c[1]

    if      ($7 == "+") tss = $4 - 1
    else if ($7 == "-") tss = $5 - 1
    else next

    print $1, tss, tss + 1, transcript_id, 0, $7, gene_id, gene_name
}