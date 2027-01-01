import sys

import pandas as pd
import seaborn as sns
import numpy as np
import scipy.stats as stats








def create_coverage_tables(
        master_table_1,
        master_table_2,

        out_highcov,
        out_lowcov,
        cov_background
    ):

    batch1 = pd.read_csv(master_table_1,delimiter="\t",index_col=0)
    batch1["z_scores"] = stats.zscore(np.log2(batch1["codon_relative_fd"]))

    batch2 = pd.read_csv(master_table_2,delimiter="\t",index_col=0)
    batch2["z_scores"] = stats.zscore(np.log2(batch2["codon_relative_fd"]))


    merge_master_filtered = pd.merge(batch1,batch2,
                                    # Merge on chromosome strand and leftmost codon position to 
                                    # ensure we are analysing the same codons within the same gene 
                                    # contexts across different conditions 
                                    on=["Chr","Strand","Position_leftmost_1"],
                                    how="inner",
                                    suffixes=("_batch1", "_batch2"))



    highcov = merge_master_filtered[(merge_master_filtered["z_scores_batch1"] > 2) & (merge_master_filtered["z_scores_batch2"] > 2)] 
    lowcov  = merge_master_filtered[(merge_master_filtered["z_scores_batch1"] < -2) & (merge_master_filtered["z_scores_batch2"] < -2)]
    back    = merge_master_filtered[
                    (merge_master_filtered["z_scores_batch1"] <0.5) & (merge_master_filtered["z_scores_batch1"] > -0.5) &
                    (merge_master_filtered["z_scores_batch2"] <0.5) & (merge_master_filtered["z_scores_batch2"] > -0.5) 
                    ]


    # I now write the peptides into output files so that they be put into the online 
    # plogo tool - see: https://plogo.uconn.edu/  
    # the peptides are the same so it doesnt matter which I choose
    with open(out_highcov,"wt") as out:
        out.writelines([line+"\n" for line in highcov["peptide_batch1"].values])

    with open(out_lowcov,"wt") as out:
        out.writelines([line+"\n" for line in lowcov["peptide_batch1"].values])

    with open(cov_background,"wt") as out:
        out.writelines([line+"\n" for line in back["peptide_batch1"].values])



def main():
    if len(sys.argv) != 6:
        sys.exit("invalid args passed \nExpects:\n" 
                    "<master_table_1>\n" \
                    "<master_table_2>\n" \
                    "<high_coverage_output>\n"
                    "<low_coverage_output>\n"
                    "<background_coverage_output>\n" )

    create_coverage_tables(*sys.argv[1:])

    

if __name__ == "__main__":
    main()

