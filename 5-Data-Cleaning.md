## 5.1 Multi-steps
**Step 1: Sequence alignment using MAFFT**  
[MAFFT](https://mafft.cbrc.jp/alignment/software/): A widely used tool for multiple sequence alignment of nucleotides or proteins. It employs fast and accurate algorithms to align homologous sequences, crucial for comparative analyses and phylogenetic studies. The local pairwise alignment and iterative refinement in MAFFT improve alignment quality by considering sequence similarities and potential evolutionary events, such as insertions and deletions (indels).  
Align sequences using MAFFT with --localpair (local pairwise alignment) and --maxiterate 1000 for high accuracy. This ensures that homologous sequences are correctly aligned, which is critical for downstream analysis like phylogeny reconstruction or variant identification.
```
for i in *.fa; do 
  mafft --localpair --maxiterate 1000 --thread 4 "$i" > "$i.fas";
done
# Perform sequence alignment with MAFFT, using local pairwise alignment and max iterations for high accuracy
```
- `--localpair`: Use local pairwise alignment for better accuracy
- `--maxiterate`: Maximum number of iterations for improved alignment
- `--thread`: Number of threads to use for parallel processing

**Step 2: Deleting characters 'N' from sequences**  
This step prepares a list of files (stored in genelist.txt) and then uses a Python script to replace characters 'N' (which denotes gaps or missing bases) in the sequences. Removing or replacing ambiguous nucleotides improves the quality of alignments and avoids misleading phylogenetic results.
```
for i in *.fas; do 
  echo "$i" >> genelist.txt;
done
# Add each sequence file to the genelist.txt
python n_replacing_v2.py -g genelist.txt
# Use a script to replace characters 'N' in sequences with appropriate bases
```
- `-g`: Specify the gene list file containing the sequence filenames

**Step 3: TrimAl for sequence trimming**  
[TrimAl](https://vicfero.github.io/trimal/): A tool designed for automated alignment trimming, which removes unreliable regions from sequence alignments (e.g., gaps and low-quality regions). This is essential for avoiding biases and errors in downstream phylogenetic analyses, as misaligned or low-quality regions can lead to incorrect inferences.
```
for i in *.fas; do 
  trimal -in "$i" -out "$i.fasta" -gt 0.8 -st 0.001;
done
# Trim sequences to remove gaps and low-quality regions
```
- `-gt`: Gap threshold; sequences with more than this value gaps are removed
- `-st`: Similarity threshold; sequences with an average similarity score below this value are removed

**Step 4: Spruceup processing**  
**[AMAS](https://github.com/marekborowiec/AMAS)**: Stands for Alignment Manipulation And Summary, a versatile tool for managing sequence alignments. It allows concatenating multiple alignments and partitioning them into different loci or regions based on predefined parameters, making it suitable for large datasets and multilocus phylogenetic studies.  
**[Spruceup](https://github.com/marekborowiec/spruceup)**: A phylogenetic analysis tool that identifies and prunes erroneous or poor-quality sequences from alignments. It helps clean datasets before further analysis, ensuring that only high-quality sequences are retained for accurate tree-building and downstream processes.  
Concatenate multiple aligned sequences using AMAS to combine them into a single dataset for analysis. After concatenation, process the resulting alignments with Spruceup to clean the dataset by removing low-quality sequences. This allows multiple loci to be analyzed together. Finally, split the concatenated sequences based on partition information to prepare them for further locus-specific analysis.

**Step 4-1: Concatenating sequences using AMAS**  
```
AMAS.py concat -i *.fasta -f fasta -d dna
```
- `-i`: Input files
- `-f`: Input file format
- `-d`: Data type (DNA or amino acids)

**Step 4-2: Running spruceup using the configuration file**  
```
python -m spruceup my-configuration-file.conf
```

**Step 4-3: Splitting concatenated sequences based on partition information**  
```
AMAS.py split -f fasta -d dna -i 0.95_lognorms-cutoff-mo_trimmed.fasta -l partitions.txt -u fasta -j
```
- `-f`: Input file format
- `-d`: Data type (DNA or amino acids)
- `-i`: Input concatenated file
- `-l`: Partition file
- `-u`: Output file format
- `-j`: Remove files with only uncertain characters


**Step 5: TrimAl again**  
Perform a second round of sequence trimming to further ensure alignment quality, eliminating any remaining gaps or low-quality regions. This additional quality control step ensures robustness in phylogenetic analyses, as poorly aligned regions can introduce errors.
```
for i in *.fas; do 
  trimal -in "$i" -out "$i.fasta" -gt 0.8 -st 0.001;
done
# Perform trimming again to ensure sequence quality
```

**Step 6: Excluding short sequences**  
exclude_short_sequences.py is used to remove sequences that are too short, which may not provide enough data for accurate analysis. Short sequences often introduce noise into phylogenetic analyses. By excluding them, this step ensures that only sequences of sufficient length are considered, improving the accuracy of the results.
```
for i in *.fasta; do 
  pxs2fa -s "$i" -o "$i.fas";
done
# Convert sequence format to sequential for further processing
```
- `-s`: Input file
- `-o`: Output file
```
for x in *.fas; do 
  echo "$x" >> genelist.txt;
done
# Create a list of sequence files for exclusion processing
```
```
python exclude_short_sequences.py -g genelist.txt -len 150
# Use a script to exclude sequences shorter than 150 base pairs
```
- `-g`: Genelist file containing the sequence filenames
- `-len`: Minimum length threshold

**Step 7: Phylogenetic analysis using RAxML**  
[RAxML](https://github.com/stamatak/standard-RAxML) infers Maximum Likelihood phylogenetic trees from the cleaned and aligned sequences. It assesses the relationships among species or genes by estimating the most likely tree given the data and model of sequence evolution. Building phylogenetic trees allows researchers to understand evolutionary relationships. RAxML’s rapid bootstrapping ensures that the inferred relationships are statistically robust and reliable.
```
for x in *.fasta; do 
  echo "$x" >> namelist.txt;
done
# Create a list of sequence files for RAxML analysis

for name in $(cat namelist.txt); do
  raxmlHPC-PTHREADS-SSE3 -T 4 -f a -N 200 -p 12345 -x 12345 -s "${name}" -n "${name}.tre" -m GTRGAMMA;
done
# Perform phylogenetic analysis using RAxML for each sequence file
```

- `-T`: Number of threads
- `-f`: Algorithm ('a' for rapid bootstrap analysis and best-scoring ML tree search)
- `-N`: Number of bootstrap replicates
- `-p`: Random seed for parsimony inferences
- `-x`: Random seed for rapid bootstrap
- `-s`: Input file (FASTA/PHYLIP)
- `-n`: Output file suffix
- `-m`: Substitution model

**Step 8: Removing long branches using TreeShrink**  
[TreeShrink](https://github.com/uym2/TreeShrink) identifies and removes long branches in the phylogenetic trees, which are often indicative of errors or outliers. Long branches can distort tree topology and evolutionary interpretations. Removing them ensures that the final phylogenies accurately reflect the true relationships among the sequences, improving the overall reliability of the analysis. 

```
for x in *.fasta; do 
  echo "$x" >> namelist.txt;
done
# Create a list of sequence files for TreeShrink processing
sed -i 's/.fasta//' namelist.txt
# Remove the '.fasta' extension from filenames in the list
```

```
cat namelist.txt | while read name; do 
  mkdir "$name";
done
cat namelist.txt | while read name; do 
  mv -v "$name.fasta" "$name";
done
cat namelist.txt | while read name; do 
  mv -v *"$name"*.tre "$name";
done
# Create directories for each gene and move corresponding files into them


cat namelist.txt | while read name; do 
  cd "$name"; mv "$name.fasta" input.fasta; cd ../;
done
cat namelist.txt | while read name; do 
  cd "$name"; mv *"$name"*.tre input.tre; cd ../;
done
# Rename files within each directory to standardized names for TreeShrink
```
```
run_treeshrink.py -i 11_treeshrink -t input.tre -a input.fasta -o mo_out -O mo_out
# Run TreeShrink to remove long branches in the phylogenetic trees
# -i: Input directory
# -t: Input tree file
# -a: Input sequence file
# -o: Output directory
```

```
cat namelist.txt | while read name; do 
  cd "$name"; mv mo_out.fasta "$name.fasta"; cd ../;
done
cat namelist.txt | while read name; do 
  cd "$name"; mv mo_out.tre "$name.tre"; cd ../;
done
# Rename output files to match the original gene names

cp $(find ./mo_out/ -type f -name "*.fasta") ./sequence
cp $(find ./mo_out/ -type f -name "*.tre") ./trees
# Copy all processed sequence and tree files from subdirectories to target directories
```
## 5.2 Pipeline
We developed a pipeline to streamline data cleaning for phylogenetic analysis by automating a previously manual, multi-step process. This pipeline integrates all essential steps into a single script, significantly enhancing efficiency and usability. It simplifies complex workflows, ensuring consistency and reproducibility while reducing the time and effort required for data preparation. 
```
python data_cleaning.py input_dir
# input_dir should be replaced with the path to your input directory containing the .fa files to be processed.
```
**NOTE:** When using the pipeline, you need to update the paths of the 'n_replacing_v2.py' and 'exclude_short_sequences.py' scripts to the location where you have stored them after downloading. Additionally, ensure that Spruceup is installed in a conda environment named spruceup, and all other required software should be installed in the same Conda environment.