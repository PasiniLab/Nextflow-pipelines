# ChIPseq_Nextflow - Pasini lab ChIP-seq Nextflow pipeline

**Reminder:** before launching the pipeline, review `params.config`. Most user-editable parameters are defined there.

All software used by the pipeline is the Singularity image created from this Docker image: [docker-image](https://github.com/PasiniLab/docker-images/chipseq).

Current Singularity image:

```bash
/hpcnfs/data/DP/Singularity/chipseq_261210.sif
```

---
 
## Pipeline overview
 
1. **Merge** FASTQ files of the same sample sequenced on several lanes.
2. **Trimming** (optional): fixed-length trimming with `seqtk`, adapter and polyG trimming with `fastp`.
3. **Alignment** to the reference genome (Bowtie or Bowtie2), duplicate removal with `samblaster`.
   With Bowtie2, only reads with MAPQ ≥ 30 (uniquely mapped) are kept; with Bowtie, `-m 1` keeps only unique reads.
4. **Spike-in** (samples with `spike = TRUE`): alignment to the spike-in genome (dm6), removal of reads mapping to both genomes,
   count of reference vs spike-in reads for input samples.
5. **Bigwig** tracks: reads-per-million for non-spiked samples, spike-in normalised for spiked samples.
6. **Peak calling** with MACS2 (narrow and broad), filtering of narrow peaks.
7. **Peak annotation**: ChIPseeker, plus overlap with promoters (all transcripts and protein-coding only) and transcript coordinates.
8. **QC**: FastQC, phantompeakqualtools, insert size (paired-end only), deepTools fingerprint, MultiQC.
 
---

## Repository layout
 
```text
ChIPseq_Nextflow/
├── main.nf                 entry workflow
├── nextflow.config         technical configuration, paths, profiles
├── params.config           parameters most users change
├── execute_pipeline.sh     SLURM launcher
├── units.tsv               samplesheet (template)
├── config/IEO_conf.config  cluster resources (IEO profile)
├── processes/              one file per process
├── workflows/              SPIKES, PEAKS, QC sub-workflows
├── scripts/                helper scripts (Python, R, awk)
└── reference/              annotation files shipped with the pipeline (see reference/README.md)
```
 
---

## Configuration files

The pipeline uses three main configuration files:

* `params.config`: the parameters users are most likely to change.
* `nextflow.config`: technical configuration: paths, aligner indexes, spike-in settings, QC resources, profiles and derived parameters.
* `config/IEO_conf.config`: CPU, memory and time requested for each type of job, retry rules and submission limits.

---

## Set-up

### Working directory

The pipeline will use, in order of priority:

1. the `workdir` environment variable;
2. the `SLURM_SUBMIT_DIR` environment variable;
3. the folder where `nextflow run` was launched (`launchDir`) as fallback.
 
`params.config`, `units.tsv` and `scripts/` are read from this folder, and results are written to `<workdir>/results`.

---

## Raw data: the samplesheet

The raw data paths must be listed in the file specified by the `samplesheet` parameter in `params.config` (default: `${params.workdir}/units.tsv`).
 
It is a tab-separated file with a header line and these columns (read by name):

```text
sample	control	spike	is_input	spike_control	fq1	fq2
```
 
Example (one spiked ChIP, the spiked input used for spike-in normalization, and the input used as control for peak calling):
 
| sample | control | spike | is_input | spike_control | fq1 | fq2 |
|---|---|---|---|---|---|---|
| WT_H3K27me3_S2 | WT_input | TRUE | FALSE | WT_input_S2 | path/to/WT_H3K27me3_S2_R1.fastq.gz | path/to/WT_H3K27me3_S2_R2.fastq.gz |
| WT_input_S2 | WT_input | TRUE | TRUE | WT_input_S2 | path/to/WT_input_S2_R1.fastq.gz | path/to/WT_input_S2_R2.fastq.gz |
| WT_input | WT_input | FALSE | TRUE | NoSpike | path/to/WT_input_R1.fastq.gz | path/to/WT_input_R2.fastq.gz |
 
Column description:
 
* `sample`: sample name. A sample sequenced on several lanes has one row per lane with the same `sample` name; the lanes are merged in the order of the rows.
* `control`: name of the control (input) sample used for peak calling. For an input sample, use its own name.
* `spike`: `TRUE` if the sample has spike-in, otherwise `FALSE` (case does not matter).
* `is_input`: `TRUE` if the sample is a ChIP input, otherwise `FALSE`. Use `TRUE` also for input samples sequenced only to calculate the sample:spike-in ratio, even if they will not be used for peak calling.
* `spike_control`: name of the sample used as reference for spike-in normalization. It must itself have `spike = TRUE`. Use `NoSpike` if `spike = FALSE`.
* `fq1`: path to the R1 FASTQ file.
* `fq2`: path to the R2 FASTQ file. For single-end samples leave it empty or write `null`, `false` or `NA`.
 
The pipeline stops at launch with a clear message if a `control` or `spike_control` is not a sample of the sheet,
if a `spike_control` has `spike = FALSE`, if `spike`/`is_input` are not TRUE/FALSE or if a FASTQ file does not exist.
---

## User-editable parameters: `params.config`

| Parameter | Default | Description |
|---|---:|---|
| `samplesheet` | `${params.workdir}/units.tsv` | Path to the tab-separated samplesheet. |
| `ref_name` | `mm10` | Reference genome. Available options: `mm10`, `hg38`. |
| `length_trimming` | `false` | Whether to trim reads to a fixed length. Use `true` or `false`. |
| `length` | `50` | Read length to keep when `length_trimming = true`. |
| `adapter_polyG_trimming` | `true` | Whether to perform adapter and polyG trimming. Use `true` or `false`. |
| `read_length` | `150` | Sequencing read length (bp): `50`, `100` or `150` (choose the closest). Used to pick the effective genome size. Ignored when `length_trimming = true` (then `length` is used). |
| `aligner` | `Bowtie2` | Aligner to use. Available options: `Bowtie`, `Bowtie2`. |
| `macs2_pvalue_narrow` | `1e-5` | MACS2 p-value threshold for narrow peak calling. |
| `macs2_pvalue_broad` | `1e-5` | MACS2 p-value threshold for broad peak calling. |
| `macs2_filt_peaks_pval` | `10` | Filter on narrow peaks, as −log10(p-value): `10` keeps peaks with p ≤ 1e-10. |
| `aTSS` | `2500` | Bases after (downstream of) the TSS defining promoters, for both ChIPseeker and the promoter files. |
| `bTSS` | `2500` | Bases before (upstream of) the TSS defining promoters, for both ChIPseeker and the promoter files. |
 
---

## Main technical configuration: `nextflow.config`
 
These parameters usually do not need to be changed unless paths, indexes or cluster settings must be customized.
 
### Directories and scripts
 
```nextflow
workdir     = System.getenv('workdir') ?: System.getenv('SLURM_SUBMIT_DIR') ?: "${launchDir}"
ext_scripts = "${params.workdir}/scripts"
publish_dir = "${params.workdir}/results"
```
 
* `ext_scripts`: folder containing the helper scripts: `bam2bigwig_noSubtract.py`, `bam2bigwig_spike_noSubtract.py`,
  `remove_spikeDups.py`, `PeakAnnot.R`, `run_spp_nodups.R`, `gtf_to_tss.awk`, `promoter_to_transcript.awk`.
* `publish_dir`: folder where final results are stored.
 
### Shared data folders
 
```nextflow
refdata = "/hpcnfs/techunits/bioinformatics/refdata"   // genomes and aligner indexes
labdata = "/hpcnfs/data/DP"                            // spike-in genome, RepeatMasker, 2bit files, Singularity image
```
 
All genome, index and database paths are built from these two parameters: if one of these folders moves, change only this line.
 
### Trimming parameters
 
```nextflow
adapter_polyG_fastp_params = "--detect_adapter_for_pe --length_required 30"
```
 
The number of `fastp` threads is set automatically from the resources of the job.
PolyG trimming is enabled by default by `fastp` for NextSeq/NovaSeq data when detected from the machine ID in the FASTQ records.

### Alignment indexes
 
```nextflow
bowtie_indexes = [
  mm10: "${params.refdata}/Mus_musculus/UCSC/mm10/Sequence/BowtieIndex/genome",
  hg38: "${params.refdata}/Homo_sapiens/UCSC/hg38/Sequence/BowtieIndex/genome"
]
bowtie2_indexes = [
  mm10: "${params.refdata}/Mus_musculus/UCSC/mm10/Sequence/Bowtie2Index/genome",
  hg38: "${params.refdata}/Homo_sapiens/UCSC/hg38/Sequence/Bowtie2Index/genome"
]
```

The selected index is determined automatically from `params.ref_name` and `params.aligner`.

### Creating an alignment index
 
If an index already exists, keep `index_exists = true`.
If the pipeline should create one, set `index_exists = false`. The index is then built from the genome FASTA in `ref_inputs`
and written to `index_dir`:
 
```nextflow
ref_inputs = [
  mm10: "${params.refdata}/Mus_musculus/UCSC/mm10/Sequence/WholeGenomeFasta/genome.fa",
  hg38: "${params.refdata}/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa"
]
index_dir = "${params.labdata}"
```
 
Before creating a new index, check whether one already exists in `index_dir` from a previous run. If it does, set `index_exists = true` and point the relevant index parameter to it.
 
### Aligner parameters
 
```nextflow
bowtie_global  = "--chunkmbs 1024 -m 1 --best -S --no-unal"
bowtie_pe      = "-I 10 -X 1000"
 
bowtie2_global = "--dovetail --no-mixed --no-discordant"
bowtie2_pe     = "-I 10 -X 1000"
```
 
Bowtie2 runs in its default mode (best alignment per read, meaningful MAPQ); its output is filtered to MAPQ ≥ 30 (uniquely mapped reads).

### Spike-in alignment
 
```nextflow
spike_index_exists  = true
spike_ref_input     = "${params.labdata}/dm6/completeGenome_dm6.fa"
spike_ref_name      = "dm6"
spike_index_dir     = "${params.labdata}"
spike_bowtie_index  = "${params.labdata}/dm6/dm6"
spike_bowtie2_index = "${params.labdata}/dm6/dm6"
```
 
The `dm6` folder must contain both the Bowtie (`.ebwt`) and Bowtie2 (`.bt2`) index files.
Reads mapping to both the reference and the spike-in genome are removed from both.
Reference vs spike-in read counts of input samples are written to `results/01qc/spike_counts/spike_counts_summary.tsv`.
 
### BAM to BigWig
 
```nextflow
read_extension = 200
b2b_other      = "--binSize 50"
```
 
For single-end data, `read_extension` sets the read extension length (also used as `--extsize` by MACS2). For paired-end data, the fragment size is used automatically.
 
### MACS2 settings
 
```nextflow
macs2_gsizes = [ mm10: "mm", hg38: "hs" ]
macs2_params = "--keep-dup all -m 3 30"
```
 
The genome size shortcut is selected from `macs2_gsizes` using `params.ref_name`.

### Promoter annotation
 
```nextflow
promoter_gtfs = [
  mm10: "${projectDir}/reference/mm10/gencode.vM25.transcripts.gtf",
  hg38: null
]
```
 
From this GTF the pipeline builds two promoter files at each run (one TSS per transcript, `bTSS` bases upstream and `aTSS` downstream):
`promoters_all.bed` (all transcripts) and `promoters_proteinCoding.bed` (`transcript_type "protein_coding"`).
They are saved in `results/04peak_annot/promoters/`. How the GTF was obtained is described in `reference/README.md`.
For a genome set to `null`, only the ChIPseeker annotation runs.

### QC resources and effective genome sizes
 
```nextflow
rep_maskers = [
  mm10: "${params.labdata}/Databases/RepeatMasker_noRandom_mm10.bed",
  hg38: "${params.labdata}/Databases/RepeatMasker_noRandom_hg38.bed"
]
bits = [
  mm10: "${params.labdata}/Databases/mm10.2bit",
  hg38: "${params.labdata}/Databases/hg38.2bit"
]
// deepTools effective genome sizes (uniquely mappable bases) by read length
egenome_sizes = [
  mm10: [50: 2308125349, 100: 2467481108, 150: 2494787188],
  hg38: [50: 2701495761, 100: 2805636331, 150: 2862010578]
]
```

### Derived parameters
 
Derived automatically from `params.config` and the maps above; users normally do not need to edit them:
 
```nextflow
length_seqtk_params = "-L ${params.length}"
ref_input     = params.ref_inputs[params.ref_name]
bowtie_index  = params.bowtie_indexes[params.ref_name]
bowtie2_index = params.bowtie2_indexes[params.ref_name]
macs2_gsize   = params.macs2_gsizes[params.ref_name]
rep_masker    = params.rep_maskers[params.ref_name]
bit           = params.bits[params.ref_name]
egenome_size  = params.egenome_sizes[params.ref_name][params.length_trimming ? params.length : params.read_length]
promoter_gtf  = params.promoter_gtfs[params.ref_name]
```
 
---

## Profiles
 
The pipeline is run with `-profile singularity,IEO_conf`.
 
### `singularity`
 
Runs every job with SLURM inside the Singularity image, binding `/hpcnfs`, `/hpcscratch` and `/beegfs`.
 
### `IEO_conf` (`config/IEO_conf.config`)
 
* Resources per job type (`process_single`, `process_low`, `process_medium`, `process_high`, `process_long`, `process_high_memory`).
* Jobs that fail for memory, time or scheduler reasons are retried up to 3 times with more memory and time;
  jobs that fail for other reasons stop the pipeline after the running jobs have finished.
* `resourceLimits` caps every request at what the largest node can give (check with `sinfo -o "%P %c %m %l"`).
* At most 20 jobs in the queue at once, and at most 10 submitted per minute.
 
Every job runs with `bash -euo pipefail`: if any command of a pipe fails, the job fails.
 
---

## Pipeline execution
 
After editing `params.config` and filling `units.tsv`, run from the working directory:
 
```bash
sbatch ./execute_pipeline.sh
```
 
To specify the working directory explicitly:
 
```bash
sbatch --export=ALL,workdir=<path> execute_pipeline.sh
```
 
The Nextflow log of each run is written to `LOG/run_<jobid>.log`. Errors that happen before the pipeline starts
(e.g. a wrong working directory) are in `ChIPseq_nextflow_<jobid>.slurm.log` in the submission folder.
 
The launcher job has a 24 h time limit; for large datasets increase `--time` in `execute_pipeline.sh`.
If the run stops, submit it again: thanks to `-resume`, finished steps are not repeated.

---
 
## Output
 
```text
results/
├── 00log/            logs of every step
├── 01qc/             fqc, phantompeakqual, insert_size, fingerPrint, spike_counts, multiqc
├── 02aln/            BAM files (spike-in cleaned for spiked samples; <sample>_spike.bam = spike-in alignment)
├── 03peak_macs2/     <sample>_<control>/ narrow peaks, filtered peaks; broad/ broad peaks
├── 04peak_annot/     promoters/ (promoter files used), <sample>_<control>/ chipseeker/, promoters_all/, promoters_proteinCoding/
└── 06bigwig/         <sample>_<spike_control>.bw
```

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
