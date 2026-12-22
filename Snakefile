# put rule all here if want to be able to run it all.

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



rule quality_filtering:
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

    shell:
        # bowtie2 --no-unal --trim3 1 -p 2 --un ${out_dir}/subtracted_${clean_name} -x ${BASE_DIR}/ncRNA_index -U "$file" -S /dev/null
        
        # bowtie2 --no-unal -p 2 --un ${out_dir}/subtracted_${clean_name} -x ${BASE_DIR}/ncRNA_index -U "$file" -S /dev/null
        # bowtie2 --no-unal -p 6 --un" {output directory}, "-x" "0-References/Indexes/ncRNA" "-U" {input directory} -S {"4-Subtracted/SAM/" + iX + ".sam"}]

        bowtie2 --no-unal 1 -p 2 --un ${out_dir}/subtracted_${clean_name} \
            -x ${BASE_DIR}/ncRNA_index \
            -U "$file" \
            -S /dev/null
        
        
        


