# Pasini lab Nextflow pipelines
 
[Nextflow](https://www.nextflow.io/) pipelines for ChIP-seq and RNA-seq analysis developed in the Pasini lab
at the European Institute of Oncology (IEO), Milan.
 
---
 
## Pipelines
 
| Pipeline | Description | Documentation |
|---|---|---|
| [ChIPseq_Nextflow](ChIPseq_Nextflow/) | ChIP-seq from FASTQ to peaks: trimming, Bowtie/Bowtie2 alignment, optional spike-in (dm6) normalisation, MACS2 narrow and broad peak calling, peak annotation, BigWig tracks and QC | [README](ChIPseq_Nextflow/README.md) |
| [RNAseq_Nextflow](RNAseq_Nextflow/) | RNA-seq from FASTQ to gene counts: <!-- TODO: main steps, e.g. trimming, alignment with <aligner>, quantification with <tool>, QC --> | [README](RNAseq_Nextflow/README.md) |
 
Each pipeline is self-contained in its own folder, with its own configuration, scripts and documentation.
 
---
 
## Repository layout
 
```text
Nextflow-pipelines/
├── ChIPseq_Nextflow/   ChIP-seq pipeline
├── RNAseq_Nextflow/    RNA-seq pipeline
└── README.md           this file
```
 
---
 
## Requirements
 
[Nextflow](https://www.nextflow.io/docs/latest/install.html) ≥ 24.04 (tested with 24.10.5)

All software used by the pipelines runs inside container images built from
[PasiniLab/docker-image](https://github.com/PasiniLab/docker-image), so no other tool needs to be installed.
 
---
