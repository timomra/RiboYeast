import sys

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy import stats
import numpy as np





def fig2e(bach1_path,batch2_path, outpath):

    batch1   = pd.read_csv(bach1_path  ,delimiter="\t")
    batch2 = pd.read_csv(batch2_path,delimiter="\t")

    treated_untreated = pd.merge(batch1,batch2,
                                 
                                 # Merge on chromosome strand and leftmost codon position to 
                                 # ensure we are analysing the same codons within the same gene 
                                 # contexts across different conditions 
                                 on=["Chr","Strand","Position_leftmost_1"],
                                 suffixes=("_batch1", "_batch2"))

    # The supplementary methods says they filtered by a minimal coverage of 6 raw counts per codon
    # It also says it got a consensus set of ~ 362,469 
    # it seems that filtering by a minimum of 5 actually gives a number of consensus codons closer to 
    # this, I used this as the cutoff. 
    merge_master_filtered = treated_untreated[
                                     (treated_untreated["codon_raw_1_batch1"] >=5) &
                                     (treated_untreated["codon_raw_1_batch2"] >=5) &
                                     (treated_untreated["codon_raw_2_batch1"] >=5) &
                                     (treated_untreated["codon_raw_2_batch2"] >=5)
                                     ]
    

    fig, axs = plt.subplots(ncols=2,
                            figsize=(12,7))


    sns.scatterplot(
        data= merge_master_filtered,
        x="codon_rpm_1_batch1",
        y="codon_rpm_1_batch2",
        ax=axs[1],
        color="black",
        s=30, alpha=0.3,
        linewidth=0
    )

    lr = stats.linregress(merge_master_filtered.codon_rpm_1_batch1,merge_master_filtered.codon_rpm_1_batch2)


    axs[1].set_title("0.5 mM Methionine")
    axs[1].legend(title=f"R² = {round(lr.rvalue**2,3)}",frameon=False,title_fontsize=18)
    axs[1].set_yscale("log",base=10)
    axs[1].set_xscale("log",base=10)
    axs[1].set_ylim(0, 10e2)
    axs[1].set_xlim(0, 10e2)
    axs[1].set_xlabel("1st Replicate")
    axs[1].set_ylabel("2nd Replicate")


    sns.scatterplot(
        data= merge_master_filtered,
        x="codon_rpm_2_batch1",
        y="codon_rpm_2_batch2",
        color="black",
        ax=axs[0],
        s=30, alpha=0.3,
        linewidth=0
    )

    lr = stats.linregress(merge_master_filtered.codon_rpm_2_batch1, merge_master_filtered.codon_rpm_2_batch2)

    axs[0].set_title("0 mM Methionine")
    axs[0].legend(title=f"R² = {round(lr.rvalue**2,3)}",frameon=False,title_fontsize=18)
    axs[0].set_yscale("log",base=10)
    axs[0].set_xscale("log",base=10)
    axs[0].set_ylim(0, 10e2)
    axs[0].set_xlim(0, 10e2)
    axs[0].set_xlabel("1st Replicate")
    axs[0].set_ylabel("2nd Replicate")


    fig.suptitle(f"Codon Coverage: Ribo-Seq \nNo. Codons: {len(merge_master_filtered)}",fontweight="bold")
    fig.tight_layout()
    plt.savefig(outpath,dpi=300)
    fig.show()



def main():

    if len(sys.argv) != 4:
        sys.exit("Please pass in the two dataframes and output path: \n<Batch1 dataframe> <Batch2 dataframe> <output path>")


    fig2e(*sys.argv[1:])


if __name__ =="__main__":
    main()
































