# Environment

``riboseq_environment.yml`` reproducible conda environment for the RiboSeqPy (Linux and macOS)

`snakemake_environment.yml` conda environment used to run the Snakemake pipeline

# Install
Anaconda (or Miniconda) must be installed first.
Download: https://docs.conda.io/en/latest/miniconda.html

1. Install conda-lock into the base environment : <br>
``conda install -n base -c conda-forge conda-lock``
2. Create the environment from the lock file: <br>
``conda-lock install -n riboseq env/conda-lock.yml``
# Files
``environment.yml`` flexible one may adjust version depending on your systems (``conda env create --file env/environment.yml``)<br>
``conda-lock.yml`` exact pins and version for linux-64, osx-64, osx-arm64
