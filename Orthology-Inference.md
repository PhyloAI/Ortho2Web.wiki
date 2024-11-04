**[Paragone-nf](https://github.com/chrisjackson-pellicle/paragone-nf)** is an advanced bioinformatics pipeline developed to address paralogy resolution in nuclear gene datasets derived from target enrichment data (Hyb-Seq) and Deep Genome Skimming (DGS) data. This Nextflow-based tool extends the capabilities of HybPiper, providing enhanced functionality for effectively managing multiple gene copies. Paragone-nf employs algorithms such as Monophyletic Outgroup (MO), Maximum Inclusion (MI), and Rooted Ingroups (RT) to accurately differentiate between paralogous gene copies, thereby facilitating more precise downstream analyses.

The pipeline is compatible with various high-throughput computing environments, including SLURM for efficient resource management and job scheduling, and Singularity for containerization, enabling seamless integration into diverse bioinformatics workflows. Paragone-nf produces essential outputs, such as aligned gene sequences and detailed statistics on paralog resolution, which are invaluable for research into gene family evolution and phylogenomics.

Paragone-nf is especially valuable for investigating complex evolutionary histories, particularly in plants and other organisms characterized by extensive paralogous gene families.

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
