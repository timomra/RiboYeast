import sys
import pysam
import pandas as pd



def raw_to_counts_rpm(
        bamfile,
        outfile,
        chr_list = ['I','II','III','IV','V','VI','VII','VIII','IX','X','XI','XII','XIII','XIV','XV','XVI','Mito']):
    """
    === Chr_list ===
    For purposes of this assignment, we are only interested in mapping the reads to 
    sites on Yeast chromosomes, however for to make the code more reusable, I have 
    made chr an input to the function, allowing it potentially be used for ribo-seq 
    analysis of other species (e.g., human) in future.


    === Reads that map to many locations === 
    In their analysis (as per the params file) they decided to only include reads 
    that map to one location in the genome, which this function does. The code will
    need to be extended if allowing multi-mappers is desired.

    
    === 3' or 5' mapping === 
    Similarly, as their analysis used 5' mapping, the function only uses 5' end for the genomic co-ordinates
    """

    # Read the alignment file
    bam = pysam.AlignmentFile(bamfile, "rb")

    # Create a dataframe to store the raw info for each read
    position_read_counts = {}
    for chromosome in chr_list:
        for read in bam.fetch(chromosome):        
            # the NH tag tells you how many times a read mapped.
            # If the read mapped more than once, we ignore it (skip to the next sequence). 
            if (read.get_tag("NH") != 1):
                continue

            # === Calculating Counts === #

            # The hisat2 aligner outputs a SAM file where all sequence reads are
            # presented as if they came from one strand.
            # Thus, when calculating the 5' end of their genomic positions, we need 
            # to account for where actual mRNA sequence started
            mapped_read_info = (
                chromosome,                         # chromosome
                read.query_length,                  # length
                "-" if read.is_reverse else "+",    # strand
                read.reference_end-1 if read.is_reverse else read.reference_start # genomic_position
                )
            
            # Add or update the counts for that genomic position on that chromosome at that read-length on that strand 
            position_read_counts[mapped_read_info] = position_read_counts.get(mapped_read_info, 0)
            position_read_counts[mapped_read_info] +=1

    # Now put all the counts for that sample into one dataframe
    read_counts = pd.DataFrame(
        [(*key, n) for key, n in position_read_counts.items()],
        columns=["chromosome", "length", "strand", "position", "reads"],
    )

    # Calculate the RPM column 
    read_counts["rpm"] = read_counts["reads"] / (read_counts["reads"].sum() / 1000000) 

    # Save it as a .h5 to save memory.
    read_counts.to_hdf(outfile, key="counts", mode="w")

    return 



def main():
    # Handle invalid number of arguments
    if len(sys.argv) != 3:
        sys.exit("Invalid number of inputs for raw_assign, Please enter exactly 2 argements:\n <arg1> input bam file <arg2> output .h5 file")

    raw_to_counts_rpm(
        bamfile=sys.argv[1],
        outfile=sys.argv[2]
    )

    return



if __name__ =="__main__":
    main()

