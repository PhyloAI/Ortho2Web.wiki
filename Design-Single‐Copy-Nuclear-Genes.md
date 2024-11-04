**[MarkerMiner](https://github.com/vivekkrish/markerminer-webapp)** an advanced bioinformatics tool designed to facilitate the identification of single-copy nuclear (SCN) genes for phylogenetic studies, with a particular emphasis on plants. SCN genes are especially valuable in phylogenetic research due to their conservation across species and their presence as a single copy per genome, thereby reducing complications arising from gene duplications and providing reliable markers for reconstructing evolutionary relationships. MarkerMiner provides an efficient pipeline for extracting SCN genes from transcriptomic or genomic data, focusing primarily on angiosperms. The workflow involves aligning sequences against a rigorously curated SCN gene database, which is constructed using high-quality reference genomes and validated datasets to ensure accuracy and reliability. By automating critical aspects of gene selection and alignment generation, MarkerMiner significantly reduces manual labor and facilitates the process of comparative genomics.

The principal **advantages** of MarkerMiner include its efficiency in automating the identification of SCN genes and the reliability of using highly conserved SCN genes as phylogenetic markers. Furthermore, its user-friendly pipeline is accessible to researchers with a range of expertise in bioinformatics, making it suitable for both novice and experienced users. Despite these strengths, MarkerMiner has several **limitations**. The tool currently includes only 15 reference genomes for angiosperms, which may restrict its applicability for some taxa. The accuracy of results is highly dependent on the quality of the input data, and processing large datasets may require substantial computational resources. **To maximize the utility of MarkerMiner, users should ensure that input data are of high quality, secure adequate computational resources for large-scale analyses, and verify that their study species are represented within the SCN gene database**.


## Install dependencies
```
conda install bioconda::blast
conda install bioconda::mafft
conda install conda-forge::python=2.7
conda install conda-forge::biopython
pip install mandrill
```
Check if the software is installed successfully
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
