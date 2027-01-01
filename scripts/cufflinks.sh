#!/bin/bash -l
#SBATCH -p msc_appbio
#SBATCH --job-name=cufflinks_final
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=5:00:00
#SBATCH --output=/scratch/grp/msc_appbio/RiboYeast_G12/logs/cufflinks_final_%j.out
#SBATCH --error=/scratch/grp/msc_appbio/RiboYeast_G12/logs/cufflinks_final_%j.err

set -euo pipefail

module load anaconda3
eval "$(conda shell.bash hook)"
source activate riboseq

BASE_DIR="/scratch/grp/msc_appbio/RiboYeast_G12"
BAM_DIR="${BASE_DIR}/intermediate/Aligned_BAM"
GTF="${BASE_DIR}/intermediate/ScerR64-1-1.85.gtf"
OUT_DIR="${BASE_DIR}/intermediate/Cufflinks_final"

mkdir -p "$OUT_DIR"

for BAM in "${BAM_DIR}"/ERR2660*.bam; do

    SAMPLE=$(basename "$BAM" .bam)
	echo "processing ${SAMPLE} at $(date)"

    cufflinks -p 2 -G "$GTF" -u --no-update-check -o "${OUT_DIR}/${SAMPLE}" "$BAM"

done

