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
#SBATCH --array=1-1

module load phenix/1.21.2

TASK_INFO=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "<WORK>/reference/sbatch/preprocessing_manifest.txt")


CRYSTAL_ID=$(echo $TASK_INFO | cut -d'|' -f1)
MODEL_PATH=$(echo $TASK_INFO | cut -d'|' -f2)
REFLECTION_PATH=$(echo $TASK_INFO | cut -d'|' -f3)

OUTPUT_PATH="<WORK>/reference/$CRYSTAL_ID"
PROCESSED_PATH="$OUTPUT_PATH/processed"
mkdir -p "$PROCESSED_PATH"

cp "$MODEL_PATH" "$PROCESSED_PATH/$(basename "$MODEL_PATH" | sed 's/\.[^.]*$/_original&/')"
cd "$OUTPUT_PATH"


phenix.pdbtools "$MODEL_PATH" "$PROCESSED_PATH/pdbtools.params"
phenix.ready_set "$PROCESSED_PATH/ready_set.params"
