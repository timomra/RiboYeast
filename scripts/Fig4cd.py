import sys
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np

import os  


def prep_plot_data(data,
                   key_pos,
                   behind,
                   ahead
                   ):
    """
    Calculates the average signal for the metagene plot data

    Then re-indexes the dataframe to give us the specific window around the start/stop codon we want
    """
    total_genes = data.shape[1]
    positionwise_total_signal =  data.sum(axis=1)

    metagene = positionwise_total_signal/total_genes

    # For the start codons, select the signal within +/- 
    plot_data = pd.DataFrame(metagene.loc[range(key_pos-behind,key_pos+ahead)])
    plot_data["Position"] = list(range(-behind,ahead))
    plot_data.columns = ["gene_signal","Position"]

    return plot_data

    

def generate_fig4cd(
                    inputdir,output_path,
                    start_codon_pos = 90,
                    batch_pairs = {
                    "1st Replicate" :  {"Treated":"ERR2660267" ,
                            "Untreated":"ERR2660263"},
                    "2nd Replicate" :  {"Treated"  :"ERR2660266",
                            "Untreated":"ERR2660262"}, 
                            }):
    

    infilepaths = os.listdir(inputdir)
    # not the most elegant way to parse the inputs, but it'll do... 
    input_inpath_start = {file.split("_")[0]:file for file in infilepaths if file.split("_")[1]=="start"}
    input_inpath_stop  = {file.split("_")[0]:file for file in infilepaths if file.split("_")[1]=="stop"}



    Fig, axs = plt.subplots(
        figsize=(34,6),
        ncols=4,
        sharey=True
    )

    axs = axs.flatten()
    for i in range(len(axs)):
        if i in [0,2]:
            axs[i].spines[["top", "right"]].set_visible(False)
            axs[i].legend()
        
        else:
            axs[i].spines[["top","left","right"]].set_visible(False)
            axs[i].set_yticks([])
            axs[i].legend().remove()


    curr_ax = 0


    for batch , samples in batch_pairs.items():

            print(f"---- {batch} ----")
            treated   = samples["Treated"]
            untreated = samples["Untreated"]

            # ================
            # Start codon plots 
            # ================

            # Put the nice line around the start codon
            # We put this up here so that the plot goes on top of these...
            axs[curr_ax].axvspan(0, 3, color="limegreen", alpha=0.5, linewidth=0)

            treated_data = pd.read_csv(
                    f"{inputdir}/{input_inpath_start[treated]}",
                    index_col=0)

            treated_data = prep_plot_data(
                                    treated_data,
                                    key_pos=start_codon_pos,
                                    behind = 6,
                                    ahead =  18+1
                                    )

            untreated_data = pd.read_csv(
                    f"{inputdir}/{input_inpath_start[untreated]}",
                    index_col=0)

            untreated_data = prep_plot_data(untreated_data,
                                    key_pos=start_codon_pos,
                                    behind = 6,
                                    ahead =  18+1)

            sns.lineplot(
                    untreated_data,
                    x="Position",
                    y="gene_signal",
                    color="black",
                    linewidth=3,
                    ax=axs[curr_ax],
                    label="0 mM Met"
            )

            sns.lineplot(
                    treated_data,
                    x="Position",
                    y="gene_signal",
                    color="red",
                    linewidth=3,
                    ax=axs[curr_ax],
                    label="0.5 mM Met"
            )

            # Set the x ticks
            axs[curr_ax].set_xticks(untreated_data.Position,)

            # Set title, then move onto the next axis
            axs[curr_ax].set_title(f"Start Codon Metagene Plots: {batch}")
            curr_ax +=1
            # ================
            # Stop codon plots 
            # ================

            # Put the nice line around the stop codon
            # We put this up here so that the plot goes on top of these...
            axs[curr_ax].axvspan(0, 3, color="indianred", alpha=0.5, linewidth=0)

            treated_data = pd.read_csv(
                    f"{inputdir}/{input_inpath_stop[treated]}",
                    index_col=0)

            treated_data = prep_plot_data(
                                    treated_data,
                                    key_pos=start_codon_pos,
                                    behind = 18,
                                    ahead =  6+1
                                    )

            untreated_data = pd.read_csv(
                    f"{inputdir}/{input_inpath_stop[untreated]}",
                    index_col=0)

            untreated_data = prep_plot_data(untreated_data,
                                    key_pos=start_codon_pos,
                                    behind = 18,
                                    ahead =  6+1)


            sns.lineplot(
                    untreated_data,
                    x="Position",
                    y="gene_signal",
                    color="black",
                    linewidth=3,
                    ax=axs[curr_ax],
                    label="0 mM Met"
            )

            sns.lineplot(
                    treated_data,
                    x="Position",
                    y="gene_signal",
                    color="red",
                    linewidth=3,
                    ax=axs[curr_ax],
                    label="0.5 mM Met"
            )


            # Set the x ticks
            axs[curr_ax].set_xticks(untreated_data.Position,)

            # Set title, then move onto the next axis
            axs[curr_ax].set_title(f"Stop Codon Metagene Plots: {batch}")
            curr_ax +=1


    Fig.show()
    Fig.savefig(output_path,dpi=300)





def main():
    if len(sys.argv) != 3:
        sys.exit("Invalid number of args \nExpects: \n  <input_directory> <output_path>")

    generate_fig4cd(sys.argv[1],sys.argv[2])

    

if __name__ =="__main__":
    main()