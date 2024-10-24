# Design Single-Copy nuclear Genes
**[MarkerMiner](https://github.com/vivekkrish/markerminer-webapp)** is a bioinformatics tool designed to facilitate the identification of single-copy nuclear (SCN) genes for phylogenetic studies, especially in plants. It provides a pipeline that allows researchers to extract SCN genes from transcriptomes and genomes, primarily for angiosperms.

The process involves searching the sequences of interest against a curated database of SCN genes. These genes are highly valuable in evolutionary studies because they are conserved across species, making them ideal markers for building robust phylogenetic trees. MarkerMiner helps streamline this process by automating gene selection and providing alignments, simplifying the comparative genomics workflow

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

# Nuclear Genes Assembly from Multi-omics Data
**[HybPiper-nf](https://github.com/chrisjackson-pellicle/hybpiper-nf)** is an advanced pipeline developed as an extension of the original HybPiper tool, designed to streamline and enhance the process of assembling target capture sequencing data, specifically for single- or low-copy genes. This Nextflow-based tool integrates genome assembly with several important features, including the ability to handle multiple samples, generate assembly statistics, and produce visualizations. HybPiper-nf allows users to execute all these steps with a single command, making it more efficient than the original HybPiper, particularly in large-scale studies.

It is particularly suited for phylogenomic studies and works well with target capture sequencing data. The tool has broad applications in assembling and analyzing genes for evolutionary and phylogenetic research.

## Install dependencies
```
conda install bioconda::nextflow
conda install conda-forge::singularity
singularity pull library://chrisjackson-pellicle/collection/hybpiper-paragone:latest

#Clone the Hybpiper repository
git clone https://github.com/chrisjackson-pellicle/hybpiper-nf.git
```
## Run Hybpiper with nextflow
```
nextflow run hybpiper.nf -c hybpiper.config -entry assemble -profile standard_singularity --illumina_reads_directory directory/path/to/raw/data --targetfile_dna target_sequence.fasta --bwa --outdir directory/path/to/results --cov_cutoff 5 -with-trace pipeline_trace.txt
```
- `--targetfile_dna`: Reference sequence file used in the assembly process.
- `--outdir`: Specifies the output directory for storing results.
- `-with-trace`: Logs the details for every steps in this pipeline.
 
# Orthology Inference
**[Paragone-nf](https://github.com/chrisjackson-pellicle/paragone-nf)** is a bioinformatics pipeline designed for paralogy resolution in gene datasets, often used after target capture experiments. It's a Nextflow-based tool that builds on HybPiper, extending its functionality for resolving paralogous genes. Paragone-nf helps differentiate between paralogous copies of genes by implementing algorithms like Monophyletic Outgroup (MO), Maximum Inclusion (MI), and RooTed ingroups (RT) to handle multiple gene copies more efficiently.

This pipeline also supports various high-throughput computing environments, including SLURM and Singularity containerization, making it easier to integrate with bioinformatics workflows. It outputs key results such as aligned gene sequences and provides statistics on paralog resolution, which can be helpful in studies focusing on gene family evolution or phylogenomics.

This makes it a valuable tool for handling complex evolutionary histories, particularly in plants or other organisms with large paralogous gene families.

## Run Paragone with nextflow
```
# Clone the Paragone repository
git clone https://github.com/chrisjackson-pellicle/paragone-nf.git

nextflow run paragone.nf -c paragone.config -profile standard_singularity --gene_fasta_directory directory/path/to/paralogs_no_chimeras --internal_outgroups outgroup_name --mo --mi --rt --threads 30 --pool 10 --minimum_taxa 40 -bg --outdir directory/path/to/result
```
- `--gene_fasta_directory`: Directory containing recovered paralog FASTA files.
- `--internal_outgroups`: Outgroup(s) for analysis (comma-separated if multiple).
- `--threads`: Number of threads used for the task.
- `--pool`: Number of tasks running in parallel.
- `--minimum_taxa`: Specifies the minimum number of taxa.
- `-bg`: Runs the pipeline in the background.
- `--outdir`: Specifies the output directory.

**Advantages and Limitations** of Hybpiper-nf and Paragone-nf:  
Hybpiper-nf and Paragone-nf provide significant advantages by automating many otherwise manual steps through the use of software containers. These containers allow for easy installation of various software, reducing the need for multiple redundant scripts proposed by **[Yang and Smith (2014)](https://bitbucket.org/yangya/phylogenomic_dataset_construction/src/master/)**. However, there are still limitations in both workflows:

**Hybpiper-nf**: If the dataset changes (due to either addition or removal of samples), Hybpiper-nf does not support re-running the assembly for only those specific samples, nor can it seamlessly integrate new sample statistics with existing results.  
**Paragone-nf**: The computational efficiency of large-scale data analysis can still be a challenge. For instance, the speed of phylogenetic tree construction does not necessarily benefit from increased core count. Instead, running multiple smaller tasks concurrently can better reduce overall runtime.

## Classical multi-script workflow for orthology inference
For some tasks, retaining a traditional multi-script workflow still offers necessary flexibility and control, especially for large datasets. Below is the detailed workflow using individual scripts (proposed by **[Yang and Smith (2014)](https://bitbucket.org/yangya/phylogenomic_dataset_construction/src/master/)** and improved by **[Morales-Briones et al. (2022)](https://bitbucket.org/dfmoralesb/target_enrichment_orthology/src/master/)**):

**Step 1: Rename sequences**  
This step modifies sequence headers to include paralog information and standardizes the sequence identifiers by adding unique tags where necessary. This helps in distinguishing paralogs and ensures that downstream tools can process sequences correctly.

```
for i in $(ls *.fasta); do 
    # Replace the sequence identifier to include paralog information
    sed -i -E 's/(>.+)\.(.+)\s(.+)/\1@paralog_\2/' $i && 
    # Keep only the first field of each line (sequence header and sequence)
    awk '{print $1}' < $i > $i.fas && 
    # Add '@unique' to sequence identifiers that do not already have it
    sed -i '/>/ {/@/! s/$/@unique/}' $i.fas;
done

rename "s/_paralogs_no_chimeras.fasta.fas/.fasta/" *.fas
# Rename files to remove redundant suffix and make it consistent
```

**Step 2: Alignment**  
To align the sequences within each dataset to detect homologous regions. Multiple sequence alignment is crucial for comparing sequences across species or individuals to infer evolutionary relationships.  
**[MAFFT](https://mafft.cbrc.jp/alignment/software/)** is a fast and accurate alignment tool. It aligns sequences in parallel using multi-threading, which is key to reducing runtime for large datasets. The wrapper script automates the alignment for all input files and uses the appropriate number of threads for efficiency.

```
python2 paralog_scripts/mafft_wrapper.py 1_rename fasta 50 dna
# Run MAFFT for multiple sequence alignment on DNA sequences in the input directory.
# Arguments: input directory, file suffix, number of threads, sequence type (dna/aa)
```

**Step 3: Filtering**  
To clean the alignments by removing poorly aligned or ambiguous regions, ensuring the quality of the data before phylogenetic analysis.  
The pxclsq_wrapper.py script runs a filtering tool from the **[Phyx](https://github.com/FePhyFoFum/phyx)** toolkit. It removes low-quality sequences or regions based on a defined threshold.
This step helps to avoid introducing errors into the phylogenetic trees due to poor-quality data.

```
python paralog_scripts/pxclsq_wrapper.py 2_mafft 0.1 dna
# Filter aligned sequences using the Phyx toolkit, with a threshold of 0.1.
# Arguments: input directory (aligned sequences), filtering threshold, sequence type
```

**Step 4: Gene tree construction**  
To infer phylogenetic trees for each gene dataset, which represent evolutionary relationships between the taxa.  
To shorten the runtime when constructing phylogenetic trees for many genes, we employed the parallelization strategies. Splitting the genes into smaller batches and running multiple **[RAxML](https://github.com/FePhyFoFum/phyx)** in parallel. This can maximize CPU utilization, especially if you have access to a high-performance computing (HPC) cluster. We suggest execute with 4-8 threads per run, so that more parallel tasks can be submitted.

```
python paralog_scripts/raxml_bs_wrapper.py 3_aln-cln 4 dna
# Construct phylogenetic trees using RAxML with bootstrapping.
# Arguments: input directory (aligned cleaned files), number of threads, sequence type
```

**Step 5: Masking Tips**  
```
# Rename tree file extensions from .tre to .tt to meet the next tool's input requirements
rename 's/.tre/.tt/' *
# Mask tips in phylogenetic trees based on taxon ID to remove undesired tips
python paralog_scripts/mask_tips_by_taxonID_transcripts.py 4_raxml 3_aln-cln y
# Arguments: directory of tree files, directory of aligned cleaned files, whether to mask paraphyletic tips (y/n)
```

**Step 6: Removing long branches**  
To prune phylogenetic trees by removing long branches (sequences with significant divergence), which can distort tree interpretation.  
**[TreeShrink](https://github.com/uym2/TreeShrink)** identifies and removes outlier taxa with disproportionately long branches, potentially caused by sequencing errors or rapid evolution.
This step improves the accuracy of the trees by reducing noise and focusing on more typical evolutionary patterns.

```
python paralog_scripts/tree_shrink_wrapper.py 5_mask tt 0.01 6_treeshrink
# Prune the phylogenetic trees to remove long branches using TreeShrink with a specified threshold.
# Arguments: input directory, file suffix, threshold, output directory
```

**Step 7-1: MO pruning**  
To prune paralogs and retain monophyletic orthologs based on MO strategy, ensuring that the trees accurately represent the evolutionary relationships of single-copy genes.

```
python paralog_scripts/prune_paralogs_MO.py 6_treeshrink tt 4 7_mo
# Prune paralogs to obtain monophyletic orthologs.
# Arguments: input homologs directory, tree file suffix, minimum taxon number, output directory
```

**Step 7-2: MO orthologs generation**  
```
python paralog_scripts/write_ortholog_fasta_from_multiple_aln.py 1_rename 7_mo fasta tre 7_mo_fasta
# Extract FASTA sequences for monophyletic orthologs based on input alignment and tree files.
# Arguments: renamed directory (@), tree file directory, fasta file suffix, tree file suffix, output directory
```

**Step 8-1: RT pruning**  
To prune paralogs and retain monophyletic orthologs based on RT strategy, ensuring that the trees accurately represent the evolutionary relationships of single-copy genes.

```
python paralog_scripts/prune_paralogs_RT.py 6_treeshrink tt 8_rt 4 RT_taxonIDs_table.txt
# Prune paralogs to RT orthologs, using internal and external group information.
# Arguments: input homologs directory, tree file suffix, output directory, minimum taxon number, taxon ID table
```
**Step 8-2: RT orthologs generation**  
```
python paralog_scripts/write_ortholog_fasta_from_multiple_aln_RT.py 1_rename 8_rt fasta tre 8_rt_fasta
# Generate FASTA files for retained orthologs.
# Arguments: renamed directory (@), tree file directory, fasta file suffix, tree file suffix, output directory
```

**Step 9-1: Filter 1-to-1 orthologs**  
To prune paralogs and retain monophyletic orthologs based on 1to1 strategy, ensuring that the trees accurately represent the evolutionary relationships of single-copy genes.
```
python paralog_scripts/filter_1to1_orthologs.py 6_treeshrink tt 4 9_1to1
# Filter orthologs to obtain 1-to-1 relationships.
# Arguments: input homologs directory, tree file suffix, minimum taxon number, output directory
```

**Step 9-2: 1-to-1  orthologs Generation**  
```
python paralog_scripts/write_ortholog_fasta_from_multiple_aln.py 1_rename 9_1to1 fasta tre 9_1to1_fasta
# Generate FASTA sequences for filtered 1-to-1 orthologs.
# Arguments: renamed directory (@), tree file directory, fasta file suffix, tree file suffix, output directory
```
This approach maintains flexibility and allows for adjusting individual steps based on specific needs, which can be more adaptable in handling large-scale datasets or custom requirements.
