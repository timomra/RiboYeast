#!/bin/bash -l
#SBATCH -p msc_appbio
#SBATCH --job-name=01_trim
#SBATCH --nodes=1
#SBATCH --time=4:00:00

#Load the environment
module load anaconda3
eval "$(conda shell.bash hook)"
conda activate riboseq


RAW_DIR="/scratch/grp/msc_appbio/RiboYeast_G12/data"
OUT_DIR="/scratch/grp/msc_appbio/RiboYeast_G12/intermediate/1-Trimming"
ADAPTER="CTGTAGGCACCATCAAT"


echo "Starting trimming..."

#Loop through files and trim
for file in ${RAW_DIR}/ERR2660*.fastq.gz; do filename=$(basename "$file")
echo "Trimming $filename..."

cutadapt -a $ADAPTER -m 25 -o ${OUT_DIR}/trimmed_${filename} "$file"
 done

echo "Trimming finished"
