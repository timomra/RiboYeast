#Load the environment
module load anaconda3
# (optional)
eval "$(conda shell.bash hook)"
# activate the environment
conda activate riboseq



# Move into the RiboSeqPy folder
cd intermediate/RiboSeqPy/


# Run the first part of the pipeline
echo "===================="
echo "===================="
echo "Running Pipeline Part 1:"
echo "===================="


# Change the parameters file to make it run the first part of the pipeline
sed -i "s/Start:.*/Start: 6/" Param.in
sed -i "s/Stop:.*/Stop: 7/" Param.in

python Pipeline_part_1.py

# Change the parameters file to make it run the second part of the pipeline
sed -i "s/Start:.*/Start: 9/" Param.in
sed -i "s/Stop:.*/Stop: 13/" Param.in

python Pipeline_part_2.py

echo "===================="
echo "RiboSeqPy Complete!"
echo "===================="
echo "===================="



