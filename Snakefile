rule trimming:
    input:
        # data/{sample}.fastq
        "data/ERR2660262_sub.fastq.gz"
    output: 
        # intermediate/{sample}.fastq
        "intermediate/snake_trimmed_ERR2660262_sub.fastq.gz"
    params:
        adapter="CTGTAGGCACCATCAAT",
        cores=1

    shell:
        # Adapted from the command specified at line 334 of https://github.com/GCA-VH-lab/RiboSeqPy/blob/master/Pipeline_part_1.py
        # -j was manually set equal to 1, but since this only specifies number of cores, it doesnt matter for the overall result 
        "cutadapt --discard-untrimmed -j {params.cores} -a {params.adapter} -o '{output}' '{input}'"



rule quality_filtering_riboseq:
    input:
        # intermediate/{sample}.fastq
        "intermediate/snake_trimmed_ERR2660262_sub.fastq.gz"

    output: 
        # intermediate/{sample}.fastq
        "intermediate/snake_qual_filtered_ERR2660262_sub.fastq"

    params:
        quality_threshold="0.80",
        read_min_len = "25",
        read_max_len = "35"

    shell:
        # Adapted from the command specified at line 334 of https://github.com/GCA-VH-lab/RiboSeqPy/blob/master/Pipeline_part_1.py
        # -j was manually set equal to 1, but since this only specifies number of cores, it doesnt matter for the overall result 
        "python scripts/qual_filter.py '{input}' '{output}' {params.quality_threshold}  {params.read_min_len} {params.read_max_len}"



rule ncrna:
    input:
        "intermediate/snake_qual_filtered_ERR2660262_sub.fastq"
    output:
        "intermediate/snake_ncRNArem_ERR2660262_sub.fastq"

    params:
        ncRNA_index = "data/Indexes/ncRNA" 

    shell:
        'bowtie2 --no-unal -p 2 --un {output} -x {params.ncRNA_index} -U {input} -S "/dev/null"'
        # their original command:
        # bowtie2 --no-unal -p 6 --un" {output directory}, "-x" "0-References/Indexes/ncRNA" "-U" {input directory} -S {"4-Subtracted/SAM/" + iX + ".sam"}]
        
        
rule genome_align_riboseq:
    input:
        "intermediate/snake_ncRNArem_ERR2660262_sub.fastq"
    output:
        sam="intermediate/RiboSeqPy/5-Aligned/snake_aligned_ERR2660262_sub.sam",
        bam="intermediate/RiboSeqPy/5-Aligned/snake_aligned_ERR2660262_sub.bam",
        bai="intermediate/RiboSeqPy/5-Aligned/snake_aligned_ERR2660262_sub.bam.bai"

    params:
        cpu=6,
        genome="data/Indexes/Genome",
        mem="500M"  # <- change to 4G on HPC

    shell:
        """
        # Commands adapted from genomeAlign() and SamToBam() in RiboSeqPy's Pipeline_part_1.py on their Github

        # First we do the alignment with hisat2 which gives us a SAM file. 
        hisat2 --no-unal -p {params.cpu} -k 2 --no-softclip --dta -x {params.genome} -U {input} -S {output.sam}
        
        # We then sort the SAM file and convert it into a BAM file 
        samtools sort -m {params.mem} -@ 4 -o {output.bam} {output.sam}

        # We then create index-sorted BAM.bai file for fast random access 
        samtools index {output.bam}
        """


rule RiboSeqPy_Run:
    input:
        "intermediate/RiboSeqPy/5-Aligned/snake_aligned_ERR2660262_sub.bam"

    output:
        raw_assignments="intermediate/RiboSeqPy/6-AssignRaw/snake_aligned_ERR2660262_sub_5-End_25-35_iv.h5",
        # Specify the start file since this is the one that was important for their supplementary figure
        metagene_table="intermediate/RiboSeqPy/7-MetagTbl/snake_aligned_ERR2660262_sub_5-End_25-35_rpm_Start_iv_Meta_Sum.txt"

    shell:
        """
        bash scripts/RiboSeqPy_run.sh {input}
        """



