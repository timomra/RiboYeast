#!/bin/bash -l
#SBATCH -p msc_appbio
#SBATCH --job-name=ncrna
#SBATCH --nodes=1
#SBATCH --time=4:00:00

module load anaconda3
eval "$(conda shell.bash hook)"
conda activate riboseq

BASE_DIR="/scratch/grp/msc_appbio/RiboYeast_G12/"
in_dir="${BASE_DIR}/intermediate/1-Trimming"
out_dir="${BASE_DIR}/intermediate/ncRNA-out"

mkdir -p $out_dir

echo "Starting taking out ncRNA"

for file in ${in_dir}/trimmed_ERR2660*.fastq.gz; do
filename=$(basename "$file")
clean_name=$(echo $filename | sed "s/trimmed_//")

echo "taking out ncRNA"

# using bowtie2 like paper code
bowtie2 --no-unal --trim3 1 -p 2 --un ${out_dir}/subtracted_${clean_name} \
-x ${BASE_DIR}/ncRNA_index \
-U "$file" \
-S /dev/null

done
