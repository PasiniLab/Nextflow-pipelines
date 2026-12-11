#!/bin/bash
#SBATCH --job-name=ChIPseq_nextflow_run
#SBATCH --output=ChIPseq_nextflow_%j.slurm.log
#SBATCH --error=ChIPseq_nextflow_%j.slurm.log
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G

# Usage:
# sbatch --export=ALL,workdir=<path> execute_pipeline.sh
# or:
# sbatch execute_pipeline.sh
set -eo pipefail

# 1. Work out the working directory and move there
workdir="${workdir:-$SLURM_SUBMIT_DIR}"
cd "$workdir" || { echo "ERROR: Cannot enter workdir: $workdir"; exit 1; }

# 2. Redirect everything to a per-job log BEFORE anything else can fail
LOG_LOCATION="${workdir}/LOG"
mkdir -p "$LOG_LOCATION"
exec > "$LOG_LOCATION/run_${SLURM_JOB_ID}.log" 2>&1

echo "Job ${SLURM_JOB_ID} started on $(hostname) at $(date)"
echo "Using workdir: $workdir"

# 3. Load Nextflow (now its errors go to the log)
module load Nextflow/24.10.5

# Keep the Nextflow JVM inside the 8G allocated to this job
export NXF_OPTS="-Xms1g -Xmx4g"

# 4. Run
nextflow run "${workdir}/main.nf" -profile singularity,IEO_conf -resume

echo "Job finished at $(date)"