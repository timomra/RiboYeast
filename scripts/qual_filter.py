import sys
import os
import gzip
import math


# define a dictionary mapping phred scores to 
# their ASCII characters as a constant variable
PHREED_DICT = {
        "!": 9.999999e-01, "\"": 7.943282e-01, "#": 6.309573e-01, "$": 5.011872e-01, "%": 3.981072e-01,
        "&": 3.162278e-01, "\'": 2.511886e-01, "(": 1.995262e-01, ")": 1.584893e-01, "*": 1.258925e-01,
        "+": 1.000000e-01, ",": 7.943282e-02, "-": 6.309573e-02, ".": 5.011872e-02, "/": 3.981072e-02,
        "0": 3.162278e-02, "1": 2.511886e-02, "2": 1.995262e-02, "3": 1.584893e-02, "4": 1.258925e-02,
        "5": 1.000000e-02, "6": 7.943282e-03, "7": 6.309573e-03, "8": 5.011872e-03, "9": 3.981072e-03,
        ":": 3.162278e-03, ";": 2.511886e-03, "<": 1.995262e-03, "=": 1.584893e-03, ">": 1.258925e-03,
        "?": 1.000000e-03, "@": 7.943282e-04, "A": 6.309573e-04, "B": 5.011872e-04, "C": 3.981072e-04,
        "D": 3.162278e-04, "E": 2.511886e-04, "F": 1.995262e-04, "G": 1.584893e-04, "H": 1.258925e-04,
        "I": 1.000000e-04, "J": 7.943282e-05
    }


class fq_read:
    """
    An fq_read object that does it's own quality check. 
    I encapsulated this part of the code to make it more extensible and easier to interpret.
    """
    def __init__(self, identifier,seq,q_scores):
        self.identifier = identifier
        self.seq = seq
        self.q_scores = q_scores


    def read_q_check(self,read_min_len,read_max_len,quality_threshold):
        """
        A method that allows the fq_read object to check itself
        """

        # 1. Check if our read is above the minimum length
        minlen_check_result = len(self.q_scores) >= read_min_len

        maxlen_check_result = len(self.q_scores) <= read_max_len


        # 3. Check if the read is within our quality cutoff
        # translate the phred_score ascii letters into confidence probabilities 
        qscore_probabilities = [1-PHREED_DICT[i] for i in self.q_scores]
        # multiply the probabilities together to get our overall confidence for this trimmed read
        qual_confidence = math.prod(qscore_probabilities)
        # store the result of whether 
        qual_check_result = qual_confidence > quality_threshold

        return  minlen_check_result and maxlen_check_result and qual_check_result

    

def qual_filter(in_file,out_file,quality_threshold,read_min_len,read_max_len):
    """
    Filter trimmed reads by length and quality.

    Keeps reads between ReadLenMiN and ReadLenMaX nt long whose probability
    of being error-free (the product of 1 - error probability over all bases)
    is above Quality.
    """

    readcount = 0
    with gzip.open(in_file,"rt") as in_fq, open(out_file,"w") as out_fq:
        
        while True:
            line = in_fq.readline().rstrip("\n")

            # If we reach the end of the line, break the loop.
            if not line:
                break


            # If the line was not empty, we continue parsing the file 
            identifier = line

            # run a quick check to make sure the file doesnt have a weird structure
            if not identifier.startswith("@"):
                raise ValueError("Expected a read name, got: " + identifier)

            seq = in_fq.readline().rstrip("\n")
            plus = in_fq.readline().rstrip("\n")     # <- skipping this
            q_scores = in_fq.readline().rstrip("\n")

            # Create the read object and make it check itself for quality
            read = fq_read(identifier,seq,q_scores)
            # print("QC_filter_result:", read.read_q_check(25,35,0.80))      

            # If it passed the length and quality checks
            if read.read_q_check(read_min_len,read_max_len,quality_threshold): 
                out_fq.write(identifier + "\n" + seq + "\n" + plus + "\n" + q_scores + "\n")

        


def main():
    # Handle invalid arguments
    if len(sys.argv) != 6:
        sys.exit("Invalid number of inputs for qual_filter, Please enter exactly 5 argements:\n <arg1> input fastq.gz file \n <arg2> output_fastq file\n <arg3> read_quality_threshold\n <arg4> minimum_read_length\n <arg5> maximum_read_length\n")

    # Read in arguments from the command line
    in_file,out_file,quality_threshold,read_min_len,read_max_len = sys.argv[1:]

    # Run the filtering for that input/output file
    print(f"Beginning quality filtering for {in_file}")
    qual_filter(in_file,out_file,float(quality_threshold),int(read_min_len),int(read_max_len))
    print(f"quality filtering for {in_file} complete!")



    # Will eventually take these from the command line
    # quality = float("0.80")
    # read_min_len = int('25')
    # read_max_len = int('35')

if __name__ == "__main__":
    main()