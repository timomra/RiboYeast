import sys
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np

import os  # delete later...



def generate_fig4cd(input_dir,output_path):
    
    


    with open(output_path,"wt") as file:
        file.write("Fig4cd placeholder")
        file.write(str(os.listdir(input_dir)))






def main():
    if len(sys.argv) != 3:
        sys.exit("Invalid number of args \nExpects: \n  <input_directory> <output_path>")

    generate_fig4cd(sys.argv[1],sys.argv[2])

    


if __name__ =="__main__":
    main()