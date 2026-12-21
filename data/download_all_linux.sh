#!/bin/bash -l

#SBATCH -p msc_appbio
#SBATCH --job-name=download_riboyeast_files_linux
#SBATCH --nodes=1
#SBATCH --time=2:00:00   #allow 2hrs for download (shouldnt take longer than 20 mins however)

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR266/001/ERR2660271/ERR2660271.fastq.gz

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR266/004/ERR2660264/ERR2660264.fastq.gz

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR266/005/ERR2660265/ERR2660265.fastq.gz

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR266/003/ERR2660263/ERR2660263.fastq.gz

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR266/006/ERR2660266/ERR2660266.fastq.gz

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR266/002/ERR2660262/ERR2660262.fastq.gz

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR266/007/ERR2660267/ERR2660267.fastq.gz

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR266/009/ERR2660269/ERR2660269.fastq.gz
