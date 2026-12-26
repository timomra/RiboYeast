#!/bin/bash -l
#SBATCH -p msc_appbio
#SBATCH --job-name=RiboSeqPy_Run
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=5:00:00


#Load the environment
module load anaconda3
# (optional)
eval "$(conda shell.bash hook)"
# activate the environment
conda activate riboseq

cd intermediate/RiboSeqPy/

echo "Running Pipeline Part 1:"
python Pipeline_part_1.py


echo "Running Pipeline Part 2:"
python Pipeline_part_2.py

echo "RiboSeqPy Complete!"
