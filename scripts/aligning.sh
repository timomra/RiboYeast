#!/bin/bash -l
#SBATCH -p msc_appbio
#SBATCH --job-name=aligning
#SBATCH --nodes=1
#SBATCH --mem=8G
#SBATCH --time=5:00:00

set -o pipefail
module load anaconda3
source activate riboseq

BASE_DIR="/scratch/grp/msc_appbio/RiboYeast_G12"
in_dir="${BASE_DIR}/intermediate/ncRNA-out"
out_dir="${BASE_DIR}/intermediate/Aligning"
GTF="ScerR64-1-1.85.gtf"
FA="ScerR64-1-1.85.fa"
mkdir -p "$out_dir"
cd "$BASE_DIR"

#changing fastq.gz to fastq or HISAT2 crash
for f in "${in_dir}"/subtracted_ERR2660*.fastq.gz; do
[ -e "$f" ] || continue
case "$f" in *"*"*) rm -f "$f"; continue;; esac
mv "$f" "${f%.gz}"
done

#see methods section of paper
for file in "${in_dir}"/subtracted_ERR2660*.fastq; do
sample=$(basename "$file" .fastq | sed "s/subtracted_//")
echo "Aligning $sample"
hisat2 --no-unal -p 2 -k 1 --no-softclip --dta \
-x "${BASE_DIR}/hisat2_genome" \
-U "$file" \
| samtools sort -m 1G -@ 2 -o "${out_dir}/${sample}.bam" -
samtools index "${out_dir}/${sample}.bam"
done

echo "done"
