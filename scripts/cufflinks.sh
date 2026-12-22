#!/bin/bash -l
#SBATCH -p msc_appbio
#SBATCH --job-name=cufflinks
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=5:00:00
#SBATCH --output=/scratch/grp/msc_appbio/RiboYeast_G12/logs/cufflinks_%j.out
#SBATCH --error=/scratch/grp/msc_appbio/RiboYeast_G12/logs/cufflinks_%j.err

set -euo pipefail

module load anaconda3
source activate cufflinks

BASE_DIR="/scratch/grp/msc_appbio/RiboYeast_G12"
BAM_DIR="${BASE_DIR}/intermediate/Aligning_v2"
GTF="${BASE_DIR}/intermediate/ScerR64-1-1.85.gtf"
OUT_DIR="${BASE_DIR}/intermediate/Cufflinks"

mkdir -p "$OUT_DIR"

for BAM in "${BAM_DIR}"/ERR2660*.bam; do

    SAMPLE=$(basename "$BAM" .bam)
	echo "processing ${SAMPLE} at $(date)"

    cufflinks -p 2 -G "$GTF" -u --no-update-check -o "${OUT_DIR}/${SAMPLE}" "$BAM"

done

