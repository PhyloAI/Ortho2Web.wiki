# **Design Single-Copy Genes**
## Install Dependencies

```
conda install bioconda::blast
conda install bioconda::mafft
conda install conda-forge::python=2.7
conda install conda-forge::biopython
pip install mandrill
```

Check if the Software is Installed Successfully
```
python -V  # Check if the Python version is 2.7
python -c "import Bio"  # Check if Biopython is installed successfully
python -c "import mandrill"  # Check if Mandrill is installed successfully
mafft  # Check if MAFFT is installed successfully
blastn -version  # Check if BLAST is installed successfully
```

## Install MarkerMiner
```
wget -c https://bitbucket.org/srikarchamala/markerminer/src/HEAD/INSTALL.md?at=master  # Download the installation guide
pip install -r requirements.txt  # Install MarkerMiner dependencies
conda install conda-forge::pillow  # Install Pillow as a dependency for MarkerMiner
```

## Run MarkerMiner
```
python markerMiner.py \
-transcriptFilesDir input \
-singleCopyReference Athaliana \
-cpus 20 \
-minTranscriptLen 600 \
-outputDirPath output \
-overwrite
```

- `-transcriptFilesDir`: Input directory containing transcript files.
- `-singleCopyReference`: Single-copy reference genome, e.g., Arabidopsis thaliana (Athaliana).
- `-cpus`: Number of CPU cores to use.
- `-minTranscriptLen`: Minimum length of transcripts.
- `-outputDirPath`: Output directory.
- `-overwrite`: Allow overwriting existing output files.


