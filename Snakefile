RIBOSEQ_SAMPLES = [
                    "ERR2660262",  # Normal
                    "ERR2660263",  # Normal
                    "ERR2660267",  # Treated
                    "ERR2660266",  # Treated
                    ]

RNASEQ_SAMPLES = [
        "ERR2660269", # Treated
        "ERR2660271", # Treated
        "ERR2660264", # Normal
        "ERR2660265"  # Normal
] 

# Mapping the ribo-seq samples to their corresponding RNA-seq
RIBO_RNA = {
    # Ribo        # RNA
    "ERR2660263": "ERR2660265"  ,
    "ERR2660262": "ERR2660264"  ,
    "ERR2660267": "ERR2660271"  ,
    "ERR2660266": "ERR2660269"
}



rule all:
    input:
        "results/figure2plots/fig2ab_tracks.png",
        "results/figure2plots/fig2cd_reproducibility.png",
        "results/figure2plots/fig2e.png",
        "results/figure3.png",
        "results/fig4cd.png",
        "results/Fig5_tables/low_coverage_peptides.txt",
        "results/Fig5_tables/high_coverage_peptides.txt",
        "results/Fig5_tables/background_coverage_peptides.txt"



rule trimming_riboseq:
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



rule ncrna_riboseq:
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


rule RiboSeqPy:
    input:
        # expand will request all of the files we want from within the script 
        # rather than outside of it.
        # These will be added to the wildcards object as the 'sample' attribute 
        aligned_file=expand("intermediate/RiboSeqPy/5-Aligned/{sample}.bam",
                                                sample=RIBOSEQ_SAMPLES),
        
        # Formally this is an input since it could have changed
        read_length_offsets="intermediate/RiboSeqPy/readlength_offsets_eEF3.txt",

        # We need to map our samples to their name in the read lengths offsets folder.
        # For this I just put the IDs into the metadata table
        metadata="data/metadata_map.tsv",
        
        # Comment this line out if you dont want RiboSeqPy to run every time... 
        # RiboSeqPy reruns whenever the contents of Param.in change.
        # Adding or removing this line also triggers a rerun.
        param_file = "intermediate/RiboSeqPy/Param.in"


    output:
        raw_assignments=expand("intermediate/RiboSeqPy/9-Assigncorr/{sample}.h5",
                                sample=RIBOSEQ_SAMPLES),
        # Specify the start file since this is the one that was important for their supplementary figure
        metagene_table=expand("intermediate/RiboSeqPy/7-MetagTbl/{sample}_5-End_25-35_rpm_Start_iv_Meta_Sum.txt",
                                                        sample=RIBOSEQ_SAMPLES),

        master_table_1="intermediate/RiboSeqPy/12-MasterTables/Master_table_ERR2660266_ERR2660262_cleaned.txt",
        master_table_2="intermediate/RiboSeqPy/12-MasterTables/Master_table_ERR2660267_ERR2660263_cleaned.txt",


    shell:
        """
        # First remove anything from the bottom of the file (i.e., the part not containing #)
        sed -i '/#/!s/.*//' intermediate/RiboSeqPy/Param.in

        # Then Add our file names into it
        for sample in {input.aligned_file};
            do 

            # (first have to format it correctly)
            filename=$(echo "$sample" | grep -o "[^/]*.bam" | grep -o '^[^.]*')

            # get the corresponding riboseq ID for that sample
            label=$(awk -F "\t" -v id="$filename" '$1==id {{print $8}}' {input.metadata})

            # Then add it beside it's corresponding label
            echo "$label\t$filename" >>  intermediate/RiboSeqPy/Param.in
            
        done;
        
        # Now the RiboSeqPy Software can be run 
        bash scripts/RiboSeqPy_run.sh {input.aligned_file} 

	
	# Remove the tables from 11-codonTables so that RiboSeqPy will generate them newly every time
	rm -f intermediate/RiboSeqPy/11-codonTables/*_codon_table_[AB].txt

        # Annoyingly, RiboSeqPy generates weird and inconsistent file names into the 9-Assigncorr/ 
        # directory, making it difficult to chain to the rest of the pipeline. 
        # For this reason, we change the name of these files. 
        for sample in {input.aligned_file};
            do 
            filename=$(echo "$sample" | grep -o "[^/]*.bam" | grep -o '^[^.]*')

            mv intermediate/RiboSeqPy/9-Assigncorr/$filename*.h5 intermediate/RiboSeqPy/9-Assigncorr/$filename.h5

            done;
        """


rule Fig2e:
    input:
        master_table_1="intermediate/RiboSeqPy/12-MasterTables/Master_table_ERR2660266_ERR2660262_cleaned.txt",
        master_table_2="intermediate/RiboSeqPy/12-MasterTables/Master_table_ERR2660267_ERR2660263_cleaned.txt",

    output:
        "results/figure2plots/fig2e.png"

    shell:
        """
        python scripts/Fig2e.py {input.master_table_1} {input.master_table_2} {output}        
        """



# RNA-seq 
rule Trimming_rnaseq:
    input:
        expand("data/{rnaseq_sample}.fastq.gz",rnaseq_sample=RNASEQ_SAMPLES)

    output:
        expand("intermediate/1-Trimming/trimmed_{rnaseq_sample}.fastq.gz",rnaseq_sample=RNASEQ_SAMPLES)

    shell:
        """
        bash scripts/trimming.sh                
        """


rule ncrna_rnaseq:
    input:
        expand("intermediate/1-Trimming/trimmed_{rnaseq_sample}.fastq.gz",rnaseq_sample=RNASEQ_SAMPLES)

    output:
        expand("intermediate/ncRNA-out/subtracted_{rnaseq_sample}.fastq.gz", rnaseq_sample=RNASEQ_SAMPLES)

    shell:
        """
        bash scripts/ncrna.sh
        """


rule genome_align_rnaseq:
    input:
        expand("intermediate/ncRNA-out/subtracted_{rnaseq_sample}.fastq.gz", rnaseq_sample=RNASEQ_SAMPLES)

    output:
        bam=expand("intermediate/Aligning_v2/{rnaseq_sample}.bam", rnaseq_sample=RNASEQ_SAMPLES),
        bai=expand("intermediate/Aligning_v2/{rnaseq_sample}.bam.bai", rnaseq_sample=RNASEQ_SAMPLES)

    shell:
        """
        bash scripts/aligning_updated.sh
        """

rule gene_coverage_rnaseq:
    input:
        bam=expand("intermediate/Aligning_v2/{rnaseq_sample}.bam", rnaseq_sample=RNASEQ_SAMPLES),
        gtf="data/ScerR64-1-1.85.gtf"
    
    output:
        expand("intermediate/Cufflinks_final/{rnaseq_sample}/genes.fpkm_tracking",rnaseq_sample=RNASEQ_SAMPLES)


    shell:
        """
        bash scripts/cufflinks.sh
        """

rule Fig3:
    input:
        expand("intermediate/Cufflinks_final/{rnaseq_sample}/genes.fpkm_tracking",rnaseq_sample=RNASEQ_SAMPLES),
        gtf="data/ScerR64-1-1.85.gtf"

    output:
        "results/figure3.png"
    
    shell:
        """
        python scripts/Fig3_analysis.py
        """



rule position_coverage_rnaseq:
    input:
        bam="intermediate/Aligning_v2/{rnaseq_sample}.bam",
        

    output:
        forw="intermediate/Coverage_rnaseq/{rnaseq_sample}_forw.rpm.txt",
        rev="intermediate/Coverage_rnaseq/{rnaseq_sample}_rev.rpm.txt"
    shell:
        """
        # this forum post demonstrates how to calculate the scaling factor for each BAM file
        # https://www.biostars.org/p/306944/
        scaling_factor=$(samtools view -c {input.bam} | awk '{{ print 1000000 / $1 }}')


        # see https://bedtools.readthedocs.io/en/latest/content/tools/genomecov.html for 
        # details of this tool 
        # Since their output files are strand-specific, I did the same to make the next step easier
        bedtools genomecov -scale $scaling_factor -d -strand + -ibam {input.bam} > {output.forw}
        bedtools genomecov -scale $scaling_factor -d -strand - -ibam {input.bam} > {output.rev}
        """




def paired_inputs(wildcard):
    """
    The purpose of this function is to match each ribo-seq sample to it's 
    corresponding RNA-seq sample for when we feed it into the normalised metagenes rule.

    # See https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html (the unpack() section) 
    """
    # the ribo attribute will be called by the next function, when we run it 
    # from the figure4cd rule   
    rna = RIBO_RNA[wildcard.ribo]
    return {
        "riboseq_file": f"intermediate/RiboSeqPy/9-Assigncorr/{wildcard.ribo}.h5",
        "rnaseqfile_for": f"intermediate/Coverage_rnaseq/{rna}_forw.rpm.txt",
        "rnaseqfile_rev":  f"intermediate/Coverage_rnaseq/{rna}_rev.rpm.txt",
        "riboseq_bamfile": f"intermediate/RiboSeqPy/5-Aligned/{wildcard.ribo}.bam",
    }


rule ribo_rna_seq_normalised_metagenetables:
    input:
        unpack(paired_inputs),
        ref_genome="data/genome.gtf.gz"

    output:
        "intermediate/normalised_metagenes/{ribo}_stop_normalisedmetagene.csv",
        "intermediate/normalised_metagenes/{ribo}_start_normalisedmetagene.csv"

    params:
        outfile_dir="intermediate/normalised_metagenes/",
    
    shell:
        """ 
        python scripts/ribo_rna_metagene.py {input.riboseq_file} {input.rnaseqfile_for} {input.rnaseqfile_rev} {input.riboseq_bamfile} {input.ref_genome} {params.outfile_dir} {wildcards.ribo}    
        """


rule Fig4cd:
    input:
        expand(
             "intermediate/normalised_metagenes/{ribo}_stop_normalisedmetagene.csv",
             ribo = RIBOSEQ_SAMPLES
        ),
        expand(
             "intermediate/normalised_metagenes/{ribo}_start_normalisedmetagene.csv",
             ribo = RIBOSEQ_SAMPLES
        )

    output:
        "results/fig4cd.png"

    params:
        # For simplicity, I did not use snakemake to handle the grouping of batched samples
        # which is a limitation of this pipeline.
        inputdir="intermediate/normalised_metagenes/"

    shell:
        """
        python scripts/Fig4cd.py {params.inputdir} {output}
        """



rule counts:
    input:
        bam=expand("intermediate/Aligning_v2/{rnaseq_sample}.bam",rnaseq_sample=RNASEQ_SAMPLES)

    output:
        "intermediate/all_counts.txt"

    shell:
        """
        bash scripts/feature_counts.sh
        """


rule Fig2ab:
    input:
        bam=expand("intermediate/Aligning_v2/{rnaseq_sample}.bam",rnaseq_sample=RNASEQ_SAMPLES)

    output:
        "results/figure2plots/fig2ab_tracks.png"

    shell:
        """
        python scripts/plot_fig2ab.py 

        """


rule Fig2cd:
    input:
        "data/metadata_map.tsv",
        "intermediate/all_counts.txt"
    
    output:
        "results/figure2plots/fig2cd_reproducibility.png"

    shell:
        """
        python scripts/plot_fig2cd.py 
        """





rule Fig5_tables:
    input:
        master_table_1="intermediate/RiboSeqPy/12-MasterTables/Master_table_ERR2660266_ERR2660262_cleaned.txt",
        master_table_2="intermediate/RiboSeqPy/12-MasterTables/Master_table_ERR2660267_ERR2660263_cleaned.txt",


    output:
        out_lowcov = "results/Fig5_tables/low_coverage_peptides.txt",
        out_highcov = "results/Fig5_tables/high_coverage_peptides.txt",
        cov_background = "results/Fig5_tables/background_coverage_peptides.txt"


    shell:
        """
        python scripts/Fig5_tables.py {input.master_table_1} {input.master_table_2} {output.out_highcov} {output.out_lowcov} {output.cov_background}
        """
