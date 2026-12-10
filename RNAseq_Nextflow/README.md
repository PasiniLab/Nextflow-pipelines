# RNAseq_Nextflow - Pasini lab RNA-seq Nextflow pipeline
 
**Reminder:** before launching the pipeline, review the `params` block of `nextflow.config`. All user-editable parameters are defined there.
 
All software used by the pipeline is the Singularity image created from this Docker image: [docker-image](https://github.com/PasiniLab/docker-image/rnaseq).
 
Current Singularity image:
 
```bash
/hpcnfs/data/DP/Singularity/rnaseq_261210.sif
```
 
---
 
## Pipeline overview
 
1. **Merge** FASTQ files of the same sample sequenced on several lanes.
2. **Trimming** (optional) with `fastp`.
3. **Alignment** to the reference genome with STAR (uniquely mapped reads only), duplicate marking with `samblaster`
   (duplicates are removed only if `remove_dups = true`), coordinate-sorted and indexed BAM.
4. **Bigwig** tracks: CPM-normalised coverage with deepTools `bamCoverage`.
5. **Quantification** with `featureCounts` at gene level (`gene_name`); paired-end data are counted as fragments.
6. **Expression tables**: raw counts, FPKM and TPM for all samples (optionally downsampled to the smallest library).
7. **Differential expression** with DESeq2: one model on all samples (`~ condition`), one results table per contrast
   (IHW-adjusted p-values, apeglm-shrunk fold changes), PCA, MA plot and p-value histogram.
8. **DEG filtering** for every combination of log2FC and p-value thresholds, with a volcano plot for each.
9. **Enrichments**: GO BP, Reactome and MSigDB (Hallmarks, C2), GSEA (Hallmarks, C2, C3-TFT).
10. **QC**: FastQC, RSeQC (bam_stat, read distribution, inner distance, gene body coverage), STAR and featureCounts statistics, MultiQC.
 
---
 
## Repository layout
 
```text
RNAseq_Nextflow/
├── main.nf                 entry workflow
├── nextflow.config         parameters, paths, profiles
├── execute_pipeline.sh     SLURM launcher
├── units.tsv               samplesheet (template)
├── contrasts.tsv           comparisons (template)
├── config/IEO_conf.config  cluster resources (IEO profile)
├── processes/              one file per process
├── workflows/              DIFF_EXP, QC sub-workflows
├── scripts/                R scripts (DESeq2, tables, PCA, filtering, volcano, enrichments, GSEA, custom_functions.R)
└── resources/              MSigDB .gmt files and UCSC tools (see resources/README.txt)
```
 
---
 
## Configuration files
 
The pipeline uses two main configuration files:
 
* `nextflow.config`: the `params` block (all user-editable parameters, reference paths) and the profiles.
* `config/IEO_conf.config`: CPU, memory and time requested for each type of job, retry rules and submission limits.
 
---
 
## Set-up
 
### Working directory
 
The pipeline will use, in order of priority:
 
1. the `workdir` environment variable;
2. the `SLURM_SUBMIT_DIR` environment variable;
3. the folder where `nextflow run` was launched (`launchDir`) as fallback.
 
`units.tsv`, `contrasts.tsv`, `scripts/` and `resources/` are read from this folder, and results are written to `<workdir>/results`.
 
### UCSC tools
 
`gtfToGenePred` and `genePredToBed` (used to build the RSeQC annotation) must be in `resources/` and executable:
 
---
 
## Raw data: the samplesheet
 
The raw data paths must be listed in the file specified by the `samplesheet` parameter (default: `${params.workdir}/units.tsv`).
 
It is a tab-separated file with a header line and these columns, in this order:
 
```text
sample	condition	fq1	fq2
```
 
Example (one sample sequenced on two lanes, one on a single lane):
 
| sample | condition | fq1 | fq2 |
|---|---|---|---|
| E14_Par_rep1 | Par | path/to/E14_Par_rep1_L001_R1_001.fastq.gz | path/to/E14_Par_rep1_L001_R2_001.fastq.gz |
| E14_Par_rep1 | Par | path/to/E14_Par_rep1_L002_R1_001.fastq.gz | path/to/E14_Par_rep1_L002_R2_001.fastq.gz |
| E14_KO_rep1 | KO | path/to/E14_KO_rep1_L001_R1_001.fastq.gz | path/to/E14_KO_rep1_L001_R2_001.fastq.gz |
 
Column description:
 
* `sample`: sample name, one per biological sample. A sample sequenced on several lanes has one row per lane with the same `sample` name; the lanes are merged in the order of the rows.
  For paired-end lane merging, R1 and R2 file names must contain `_R1_` and `_R2_`.
* `condition`: experimental group used by DESeq2. Each condition should have at least 2 samples (replicates).
* `fq1`: absolute path to the R1 FASTQ file.
* `fq2`: absolute path to the R2 FASTQ file. For single-end samples leave it empty.
  
### Contrasts
 
The comparisons are listed in the file specified by the `contrasts` parameter (default: `${params.workdir}/contrasts.tsv`):
tab-separated, a header line and two columns, `treated` and `control`. Both must be conditions of the samplesheet.
A positive log2 fold change means higher expression in `treated`.
 
| treated | control |
|---|---|
| KO | Par |
| KO_rescue | KO |
 
---
 
## User-editable parameters: `nextflow.config`
 
| Parameter | Default | Description |
|---|---:|---|
| `samplesheet` | `${params.workdir}/units.tsv` | Path to the tab-separated samplesheet. |
| `contrasts` | `${params.workdir}/contrasts.tsv` | Path to the tab-separated contrasts file. |
| `genome` | `mouse` | Reference genome. Available options: `mouse` (mm10, GENCODE vM25), `human` (GRCh38, GENCODE v35). |
| `trimming` | `true` | Whether to run `fastp`. Use `true` or `false`. |
| `remove_dups` | `true` | `true`: duplicates are removed from the BAM. `false`: they are only flagged (SAM flag 1024) and still counted. `false` is recommended for RNA-seq without UMIs. |
| `save_bam` | `false` | Whether to copy BAM files to `results/02aln/`. |
| `featcount_params` | `-s 0 -t exon -g gene_name` | `featureCounts` options. `-s` is the library strandedness: `0` unstranded, `1` forward, `2` reverse (most stranded poly-A kits). Check your library kit. |
| `exclude` | `NULL` | Samples to remove from the DE analysis: `NULL` or a comma-separated list **without spaces** (`sampleA,sampleB`). |
| `log2fc` | `[1, 1.5, 2, 2.5]` | List of log2 fold-change thresholds. Each one gives its own output folder. |
| `de_pval` | `[0.05]` | List of adjusted p-value thresholds. |
| `fpkm` | `0` | A DEG must have mean FPKM ≥ this value in at least one of the two conditions. |
| `lfcShrink` | `TRUE` | Shrink fold changes with apeglm. Use `"TRUE"` or `"FALSE"` (evaluated by R). |
| `pca_labels` | `condition` | Sample annotation used to colour the PCA. |
| `ntop` | `500` | Number of most variable genes used for the PCA. |
| `perform_enrichment` | `true` | Whether to run enrichment analyses. Use `true` or `false`. |
| `set_universe` | `TRUE` | Use expressed genes (FPKM > `fpkm`) as background for enrichments. Use `"TRUE"` or `"FALSE"` (evaluated by R). |
| `enrich_pval` | `0.05` | Adjusted p-value threshold for enrichments. |
| `enrich_qval` | `0.1` | q-value threshold for enrichments. |
| `downsampling` | `false` | Downsample all count tables to the smallest library before computing FPKM/TPM. Not recommended before DESeq2, which already corrects for library size. |
| `seed` | `1234` | Random seed for downsampling. |
 
---
 
## Main technical configuration: `nextflow.config`
 
These parameters usually do not need to be changed unless paths, references or cluster settings must be customized.
 
### Directories and scripts
 
```nextflow
workdir       = System.getenv('workdir') ?: System.getenv('SLURM_SUBMIT_DIR') ?: "${launchDir}"
ext_scripts   = "${params.workdir}/scripts"
ext_resources = "${params.workdir}/resources"
publish_dir   = "${params.workdir}/results"
```
 
* `ext_scripts`: folder containing the R scripts: `createTables_count_rpkm_tpm.R`, `createTables_count_rpkm_tpm_downsampled.R`,
  `DESeq2.R`, `get_DESeq2_contrasts.R`, `plot-PCA.R`, `filter_deg.R`, `volcano.R`, `enrichments.R`, `gsea.R`, `custom_functions.R`.
* `ext_resources`: folder containing `h.all.v6.2.symbols.gmt`, `c2.all.v6.2.symbols.gmt`, `c3.tft.v6.2.symbols.gmt` (used by GSEA),
  `gtfToGenePred` and `genePredToBed`.
* `publish_dir`: folder where final results are stored.
 
### Reference files
 
```nextflow
star_index_mouse      = "/hpcnfs/data/DP/mm10_vM25_2610/star_index/"
star_annotation_mouse = "/hpcnfs/data/DP/mm10_vM25_2610/annotation/gencode.vM25.annotation.gtf"
file_mouse            = "/hpcnfs/data/DP/mm10_vM25_2610/star_index/geneInfo.tab"
 
star_index_human      = "/hpcnfs/data/DP/STAR_INDEXES/v2.7.5a/GRCh38"
star_annotation_human = "/hpcnfs/data/DP/STAR_INDEXES/v2.7.5a/GRCh38/gencode.v35.annotation.gtf"
file_human            = "/hpcnfs/data/DP/STAR_INDEXES/v2.7.5a/GRCh38/geneInfo.tab"
```
 
The set used is selected automatically from `params.genome`. The GTF is used by `featureCounts` and RSeQC;
`geneInfo.tab` adds the ENSEMBL gene ID to the DE tables.
The STAR index must have been built with a STAR version compatible with the one in the Singularity image.
 
### Trimming parameters
 
```nextflow
fastp_params = "-t 1 -A -Q -L"
```
 
With these options `fastp` only trims the last base of R1; adapter trimming (`-A`), quality filtering (`-Q`) and length filtering (`-L`) are disabled.
STAR soft-clips adapter sequence during alignment. The number of `fastp` threads is set automatically from the resources of the job.
 
### Aligner parameters
 
```nextflow
star_params = "--outSAMattributes Standard --outFilterMultimapNmax 1 --readFilesCommand zcat"
```
 
`--outFilterMultimapNmax 1` keeps only uniquely mapped reads. STAR output is streamed through `samblaster` and sorted with `samtools`;
the number of threads and the sort memory are set automatically from the resources of the job.
 
### Gene annotation in the DE tables
 
```nextflow
column_used     = 2           // column of geneInfo.tab matching the gene names used by featureCounts (gene symbol)
column_toAdd    = 1           // column of geneInfo.tab to add to the tables (ENSEMBL ID)
name_annotation = "ENSEMBL"   // name of the added column
```
 
### Enrichment gene sets
 
GO, Reactome and the MSigDB over-representation analyses use the gene sets of the selected organism
(`org.Mm.eg.db` / `org.Hs.eg.db`, `msigdbr`). GSEA uses the MSigDB v6.2 `.gmt` files in `ext_resources`
(human symbols; mouse genes are matched by upper-casing their symbol).
 
---
 
## Profiles
 
The pipeline is run with `-profile singularity,IEO_conf`.
 
### `singularity`
 
Runs every job with SLURM inside the Singularity image, binding `/hpcnfs`, `/hpcscratch` and `/beegfs`.
 
### `IEO_conf` (`config/IEO_conf.config`)
 
* Resources per job type (`process_single`, `process_low`, `process_medium`, `process_high`, `process_long`, `process_high_memory`);
  STAR alignment has its own settings (8 CPUs, 48 GB).
* Jobs that fail for memory, time or scheduler reasons are retried up to 3 times with more memory and time (the number of CPUs stays the same);
  jobs that fail for other reasons stop the pipeline after the running jobs have finished.
* `resourceLimits` caps every request at what the largest node can give (check with `sinfo -o "%P %c %m %l"`).
* At most 20 jobs in the queue at once, and at most 10 submitted per minute.
 
Every job runs with `bash -euo pipefail`: if any command of a pipe fails, the job fails.
 
---
 
## Pipeline execution
 
After editing `nextflow.config` and filling `units.tsv` and `contrasts.tsv`, run from the working directory:
 
```bash
sbatch ./execute_pipeline.sh
```
 
To specify the working directory explicitly:
 
```bash
sbatch --export=ALL,workdir=<path> execute_pipeline.sh
```
 
The Nextflow log of each run is written to `LOG/run_<jobid>.log`. Errors that happen before the pipeline starts
(e.g. a wrong working directory) are in `RNAseq_nextflow_<jobid>.slurm.log` in the submission folder.
 
The launcher job has a 24 h time limit; for large datasets increase `--time` in `execute_pipeline.sh`.
If the run stops, submit it again: thanks to `-resume`, finished steps are not repeated.
 
---
 
## Output
 
```text
results/
├── 00log/            logs of every step
├── 01qc/             fqc, rseqc (rseqc_stat, rseqc_readdis, rseqc_innerdis, rseqc_geneCoverage, rseqc_gtf2bed), multiqc
├── 02aln/            <sample>/ STAR Log.final.out (+ BAM and index if save_bam = true)
├── 03featureCounts/  <sample>/ counts, featureCounts summary, RPKM
├── 04deseq2/         raw_counts.tsv, fpkm.tsv, tpm.tsv, normalized_counts.tsv (rlog), all.rds (DESeq2 object), PCA plots,
│                     downsample/ (if downsampling = true),
│                     <treated>_vs_<control>/ full DE table, MA plot, p-value histogram, GSEA (.xlsx),
│                         log2fc<X>_pval<Y>_fpkm<Z>/ filtered DE table, volcano plot, enrichments (.xlsx)
└── 05bigwig/         <sample>.bw
```
 
In the filtered DE tables, the `DEG` column is `Upregulated`, `Downregulated` or `NS`: a gene is a DEG if `padj ≤ de_pval`
and its (shrunk) `|log2FoldChange| ≥ log2fc`. This is a filter on the estimated fold change, not a test that the true change exceeds the threshold.
 
---
 
## After execution
 
### Clean-up
 
After the pipeline has finished, you can clean the Nextflow work directory by running the following command inside the working directory:
 
```bash
nextflow clean -f
```
 
This deletes the folders in the `work` directory created by Nextflow during the last run.
To delete work folders from multiple runs, repeat the command as needed.
 
Be careful: after cleaning the work directory, caches and temporary files are removed. This means that the `-resume` option can no longer reuse the cleaned files, and the pipeline may need to rerun those steps from scratch.
 
Final results are in `publish_dir` (default `${params.workdir}/results`).
Temporary files and intermediate Nextflow work folders should not be considered long-term storage.
 
