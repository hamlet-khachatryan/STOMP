#!/bin/bash
#SBATCH --job-name=debias_job
#SBATCH --partition=cs05r
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=5G
#SBATCH --time=3-00:00:00
#SBATCH --output=<WORK>/reference/logs/%x_%A_%a.out
#SBATCH --error=<WORK>/reference/logs/%x_%A_%a.err
#SBATCH --array=1-10

module load phenix/1.21.2

TASK_INFO=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "<WORK>/reference/sbatch/omit_manifest.txt")

PARAM_FILE=$TASK_INFO
RESULT_DIR=$(dirname "$PARAM_FILE")/../results/$(basename "$PARAM_FILE" .params)

mkdir -p "$RESULT_DIR"
cd "$RESULT_DIR"
phenix.composite_omit_map "$PARAM_FILE"
