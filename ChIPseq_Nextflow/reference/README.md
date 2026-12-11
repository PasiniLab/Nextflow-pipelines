# Reference annotation

## mm10
`mm10/gencode.vM25.transcripts.gtf`: transcript lines of GENCODE mouse release M25 (GRCm38/mm10).

    wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz
    zcat gencode.vM25.annotation.gtf.gz | awk '$3=="transcript"' > gencode.vM25.transcripts.gtf

Used by MAKE_PROMOTERS: TSS per transcript (start for +, end-1 for -), window of
bTSS bases upstream and aTSS downstream (params.config). "proteinCoding" = transcript_type "protein_coding".
