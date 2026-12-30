#!/bin/bash -l
#SBATCH -p msc_appbio
#SBATCH --job-name=Snakemake_Pipeline
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --nodes=1
#SBATCH --mem=20G
#SBATCH --time=5:00:00
#SBATCH --output=snakemake_%j.log


#Load the environment
module load anaconda3
eval "$(conda shell.bash hook)"
conda activate rpbp_new

echo "Starting Snakemake pipeline"

# snakemake --cores 1 --rerun-incomplete
snakemake --cores 1 --rerun-incomplete -R RiboSeqPy_part1


echo "Snakemake Pipeline COMPLETE!"

