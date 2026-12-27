# Use a dictionary to store samples next to their labels
# (which are needed for step 2 to access the corresponding
# offsets from their given file)

SAMPLE_NAME = {
    "ERR2660262": "WTS1_1m"    , # Treated
    "ERR2660266": "MetS2_1m"   , # Treated
    "ERR2660263": "WTS3_1m"    , # Normal
    "ERR2660267": "MetS4_1m"   , # Normal
    
    "ERR2660262_sub": "WTS1_1m"  # <- this isnt actually used in the real run, the WTS1_1m is just a placeholder  
}

def sample_to_name(sample):
    """
    An input function which gets the samples corresponding name 

    (from snakemake docs):
    Input functions take as single argument a wildcards object,
    that allows to access the wildcards values via attributes.
    They have to return a string or a list of strings 
    
    we can also use these within the parameters block if we 
    dont want to specify an input file
    """
    return SAMPLE_NAME[sample]


rule all:
    input:
        # expand will request all of the files we want from within the script 
        # rather than outside of it.
        # These will be added to the wildcards object as the 'sample' attribute
        expand("intermediate/RiboSeqPy/6-AssignRaw/{sample}_5-End_25-35_iv.h5",
                sample=[
                    #"ERR2660262",  # Treated
                    #"ERR2660266",  # Treated
                    #"ERR2660269",  # Normal
                    #"ERR2660271",  # Normal
                    "ERR2660262_sub" # dummy test file 
                    ])


rule trimming:
    input:
        # data/{sample}.fastq
        "data/{sample}.fastq.gz"
    output: 
        # intermediate/{sample}.fastq
        "intermediate/trimmed_{sample}.fastq.gz"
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
        "intermediate/trimmed_{sample}.fastq.gz"

    output: 
        # intermediate/{sample}.fastq
        "intermediate/qual_filtered_{sample}.fastq"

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
        "intermediate/qual_filtered_{sample}.fastq"
    output:
        "intermediate/ncRNArem_{sample}.fastq"

    params:
        ncRNA_index = "data/Indexes/ncRNA" 

    shell:
        'bowtie2 --no-unal -p 2 --un {output} -x {params.ncRNA_index} -U {input} -S "/dev/null"'
        # their original command:
        # bowtie2 --no-unal -p 6 --un" {output directory}, "-x" "0-References/Indexes/ncRNA" "-U" {input directory} -S {"4-Subtracted/SAM/" + iX + ".sam"}]
        
        
rule genome_align_riboseq:
    input:
        "intermediate/ncRNArem_{sample}.fastq"
    output:
        sam="intermediate/RiboSeqPy/5-Aligned/{sample}.sam",
        bam="intermediate/RiboSeqPy/5-Aligned/{sample}.bam",
        bai="intermediate/RiboSeqPy/5-Aligned/{sample}.bam.bai"

    params:
        cpu=6,
        genome="data/Indexes/Genome",
        mem="500M"   # 4G on HPC, 500M if on local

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


rule RiboSeqPy_part1:
    input:
        aligned_file=expand("intermediate/RiboSeqPy/5-Aligned/{sample}.bam",
                        sample=[
                                #"ERR2660262",  # Treated
                                #"ERR2660266",  # Treated
                                #"ERR2660269",  # Normal
                                #"ERR2660271",  # Normal
                                "ERR2660262_sub" # dummy test file 
                                ]),

        # Formally this is an input since it could have changed
        read_length_offsets="intermediate/RiboSeqPy/readlength_offsets_eEF3.txt"
    output:
        raw_assignments=expand("intermediate/RiboSeqPy/6-AssignRaw/{sample}_5-End_25-35_iv.h5",
                                sample=[
                                        #"ERR2660262",  # Treated
                                        #"ERR2660266",  # Treated
                                        #"ERR2660269",  # Normal
                                        #"ERR2660271",  # Normal
                                        "ERR2660262_sub" # dummy test file 
                                                        ]),
        # Specify the start file since this is the one that was important for their supplementary figure
        metagene_table=expand("intermediate/RiboSeqPy/7-MetagTbl/{sample}_5-End_25-35_rpm_Start_iv_Meta_Sum.txt",
                                        sample=[
                                        #"ERR2660262",  # Treated
                                        #"ERR2660266",  # Treated
                                        #"ERR2660269",  # Normal
                                        #"ERR2660271",  # Normal
                                        "ERR2660262_sub" # dummy test file 
                                                        ]),


    params:
        label=sample_to_name,

    shell:
        """
        # First remove anything from the bottom of the file (i.e., the part not containing #)
        sed -i '/#/!s/.*//' intermediate/RiboSeqPy/Param.in


        # Then Add our file names into it
        for sample in {input.aligned_file};
            do 
            # (first have to format it correctly)
            filename=$(echo "{input.aligned_file}" | grep -o "[^/]*.bam" | grep -o '^[^.]*')

            # Then add it beside it's corresponding label
            echo '{params.label}  $filename' >>  intermediate/RiboSeqPy/Param.in
            ;

        done;
        

        # Now the pipeline can be run 
        bash scripts/RiboSeqPy_run.sh {input.aligned_file} 
        """






