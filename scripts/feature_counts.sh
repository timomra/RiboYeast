#!/bin/bash -l
#SBATCH -p msc_appbio
#SBATCH --job-name=01_trim
#SBATCH --nodes=1
#SBATCH --time=4:00:00

module load anaconda3
eval "$(conda shell.bash hook)"
conda activate riboseq


featureCounts -T 2 -g gene_id -a intermediate/ScerR64-1-1.85.gtf -o intermediate/all_counts.txt intermediate/Aligning_v2/*.bam

