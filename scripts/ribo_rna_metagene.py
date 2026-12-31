import sys
import pandas as pd
import pysam
import numpy as np



def normalised_metagene(
        riboseq_file,                  # Ribo-seq files  
        rnaseqfile_for,rnaseqfile_rev, # RNA-seq files
        
        riboseq_bamfile,
        ref_genome,
        outfile_dir,
        outfile_id,
        counts_threshold=30,  # We have to scale this to an RPM threshold value for each sample  
        span = 90,
        chr_list = ['I','II','III','IV','V','VI','VII','VIII','IX','X','XI','XII','XIII','XIV','XV','XVI','Mito'],
        ):
    """
    Takes as input a riboseq file and it's corresponding rna_seq file and normalises 
    the riboseq RPM values to the RNAseq RPM values, then creates metagene tables 
    using these normalised values.

    Also requires a bam file for that sample to scale the cutoff threshold for a gene to be counted.
    """
    # ================================================
    # Parse inputs and set threshold
    # ================================================
    # Parse in the riboseq data 
    store = pd.HDFStore(riboseq_file, "r")

    # Parse in the .gtf file
    ref_genome = pysam.TabixFile(ref_genome, parser=pysam.asGTF())

    # ================================================
    # Calculate the scaled threshold
    # ================================================
    # Unfortunately, the RiboSeqPy programme does not save these values, 
    # which is inefficient and wasteful of computational resources. as it 
    # means we have to parse the entire BAM file again, for a step that shouldnt even require this.  
    
    bam = pysam.AlignmentFile(riboseq_bamfile, "rb")

    nreads = 0
    for read in bam.fetch(): 
        if read.get_tag("NH")==1:
            nreads +=1

    rpm_scale = nreads/1000000

    threshold=counts_threshold/rpm_scale
    print(f"RPM Threshold: {threshold}")
    

    # ================================================
    # Forward strand data
    # ================================================
    forward_start = []
    forward_stop  = []


    # 1. Read in all the forward strand RNA-seq data. 
    for_rpms = pd.read_csv(rnaseqfile_for,
                delimiter="\t",
                names=["Chr","Pos","RPM"]
                )

    # 2. Read in the forward strand Ribo-seq data 
    for chrom in chr_list:
        # Select the ribo-seq reads for that strand for that chromosome
        ribo_rpm = store[f"For_rpm/{chrom}"][["sum"]]
        # Select the RNA-seq reads for that strand for that chromosome
        rna_seq_rpms_curchom = for_rpms[for_rpms["Chr"] == chrom]

        # CRITICAL! the ribo-seq positions were assigned by PySAM which uses base 0 counting
        # (see this note from the docs: https://pysam.readthedocs.io/en/latest/api.html)
        # Meanwhile these current ones start from base 1... 
        # (see from the files themselves) 
        # Therefore we need to correct this like so:
        rna_seq_rpms_curchom["Pos"] -=1
        rna_seq_rpms_curchom.set_index("Pos",inplace=True)

        # Normalise it, and replace infinite values with missings. 
        ribo_rpm["sum_norm"] = ribo_rpm["sum"] / rna_seq_rpms_curchom.loc[ribo_rpm.index].RPM
        ribo_rpm.replace([np.inf, -np.inf],np.nan,inplace=True)


        for gtf in ref_genome.fetch(reference=chrom):
            
            # === Start codons === 
            if (gtf.feature == 'start_codon') & (gtf.strand == '+'):   
                # if the sum of the signal from around this element is greater than/equal 
                # to the threshold, we use this element in our metagene calculation for this sample
                if ribo_rpm.loc[gtf.start - span:gtf.start + span]["sum"].sum() >= threshold:

                    dat = ribo_rpm.loc[gtf.start - span:gtf.start + span, :]

                    # Because some positions will have missing values, we need to
                    # address this by re-indexing the data 
                    index = range(gtf.start - span, gtf.start + span + 1)
                    df = dat["sum_norm"].reindex(index, fill_value=0)
                    df = df.reset_index(drop=True)
                    forward_start.append(df)


            # === Stop codons === 
            if (gtf.feature == 'stop_codon') & (gtf.strand == '+'):   
                # if the sum of the signal from around this element is greater than/equal 
                # to the threshold, we use this element in our metagene calculation for this sample
                if ribo_rpm.loc[gtf.start - span:gtf.start + span]["sum"].sum() >= threshold:

                    dat = ribo_rpm.loc[gtf.start - span:gtf.start + span, :]

                    # Because some positions will have missing values, we need to
                    # address this by re-indexing the data 
                    index = range(gtf.start - span, gtf.start + span + 1)
                    df = dat["sum_norm"].reindex(index, fill_value=0)
                    df = df.reset_index(drop=True)
                    forward_stop.append(df)



    # ================================================
    # Reverse strand data
    # ================================================
    reverse_start = []
    reverse_stop  = []

    # 1. Read in all the reverse strand RNA-seq data. 
    rev_rpms = pd.read_csv(rnaseqfile_rev,
                delimiter="\t",
                names=["Chr","Pos","RPM"]
                )

    # 2. Read in the reverse strand Ribo-seq data 
    for chrom in chr_list:
        # Select the ribo-seq reads for that strand for that chromosome
        ribo_rpm = store[f"Rev_rpm/{chrom}"][["sum"]]
        # Select the RNA-seq reads for that strand for that chromosome
        rna_seq_rpms_curchom = rev_rpms[rev_rpms["Chr"] == chrom]

        # CRITICAL! the ribo-seq positions were assigned by PySAM which uses base 0 counting
        # (see this note from the docs: https://pysam.readthedocs.io/en/latest/api.html)
        # Meanwhile these current ones start from base 1... 
        # (see from the files themselves) 
        # Therefore we need to correct this like so:
        rna_seq_rpms_curchom["Pos"] -=1
        rna_seq_rpms_curchom.set_index("Pos",inplace=True)

        # Normalise it, and replace infinite values with missings. 
        ribo_rpm["sum_norm"] = ribo_rpm["sum"] / rna_seq_rpms_curchom.loc[ribo_rpm.index].RPM
        ribo_rpm.replace([np.inf, -np.inf],np.nan,inplace=True)


        for gtf in ref_genome.fetch(reference=chrom):
            
            # === Start codons === 
            if (gtf.feature == 'start_codon') & (gtf.strand == '-'):   
                # if the sum of the signal from around this element is greater than/equal 
                # to the threshold, we use this element in our metagene calculation for this sample
                if ribo_rpm.loc[gtf.end - span - 1:gtf.end + span - 1]["sum"].sum() >= threshold:

                    dat = ribo_rpm.loc[gtf.end-span - 1: gtf.end+span-1, :]
                    # Because some positions will have missing values, we need to
                    # address this by re-indexing the data 
                    index = range(gtf.end-span - 1, gtf.end+span)
                    df = dat["sum_norm"].reindex(index, fill_value=0)
                    df = df[::-1].reset_index(drop=True)
                    reverse_start.append(df)


            # === Stop codons === 
            if (gtf.feature == 'stop_codon') & (gtf.strand == '-'):   
                # if the sum of the signal from around this element is greater than/equal 
                # to the threshold, we use this element in our metagene calculation for this sample
                if ribo_rpm.loc[gtf.end - span - 1:gtf.end + span - 1]["sum"].sum() >= threshold:

                    dat = ribo_rpm.loc[gtf.end - span - 1: gtf.end + span -1, :]

                    # Because some positions will have missing values, we need to
                    # address this by re-indexing the data 
                    index = range(gtf.end-span - 1,gtf.end + span)
                    df = dat["sum_norm"].reindex(index, fill_value=0)
                    df = df[::-1].reset_index(drop=True)
                    reverse_stop.append(df)

            
    # ==============
    # Prepare output files
    # ==============
    forward_start_df = pd.concat(forward_start, axis=1)
    reverse_start_df = pd.concat(reverse_start, axis=1)
    start_df = pd.concat([forward_start_df,reverse_start_df],axis=1)
    outfile = f"{outfile_dir}{outfile_id}_start_normalisedmetagene.csv"
    start_df.to_csv(outfile)

    forward_stop_df  = pd.concat(forward_stop, axis=1)
    reverse_stop_df  = pd.concat(reverse_stop, axis=1)
    stop_df = pd.concat([forward_stop_df,reverse_stop_df],axis=1)
    outfile = f"{outfile_dir}{outfile_id}_stop_normalisedmetagene.csv"
    stop_df.to_csv(outfile)


    return



def main():
    if len(sys.argv) !=8:
        sys.exit("Invalid number of arguments passed")



    normalised_metagene(
        riboseq_file    = sys.argv[1], # Ribo-seq files  
        
        rnaseqfile_for  = sys.argv[2], # RNA-seq files
        rnaseqfile_rev  = sys.argv[3], 

        riboseq_bamfile = sys.argv[4], # riboseq_bam

        ref_genome      = sys.argv[5],
        outfile_dir     = sys.argv[6],
        outfile_id      = sys.argv[7],

    )




if __name__ == "__main__":
    main()




