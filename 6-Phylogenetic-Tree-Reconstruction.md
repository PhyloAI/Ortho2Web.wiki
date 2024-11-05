Constructing phylogenetic trees involves different methods based on how evolutionary relationships are inferred from genetic data. Two widely used approaches are **concatenation** and **coalescent** methods. 
## 6.1 **Concatenation-based Method** 
The **concatenation method**, also known as the "supermatrix" approach, involves merging multiple gene alignments into a single large dataset, assuming that all genes share the same evolutionary history. This combined dataset is then used to construct a single phylogenetic tree, often with Maximum Likelihood (ML) or Bayesian methods.

Key steps:
- Concatenate sequences: Alignments from multiple loci are concatenated (joined end-to-end), producing a single sequence for each species that represents multiple genes.
- Partitioning: Partitioning schemes are often applied to allow for different evolutionary models across different genes or gene regions within the supermatrix.
- Tree estimation: A phylogenetic tree is estimated from this supermatrix using standard tree-building methods (e.g., IQ-TREE, RAxML, or MrBayes).

**Dependencies**:
- [AMAS](https://github.com/marekborowiec/AMAS): Concatenating multiple sequence alignments.
- [phyx](https://github.com/FePhyFoFum/phyx): Designed for phylogenetic and evolutionary biology tasks, phyx includes utilities for file conversions, tree manipulation, and annotation.
- [PartitionFinder 2](https://github.com/brettc/partitionfinder): Identifies the best-fit partitioning schemes and evolutionary models for sequence data, optimizing input for phylogenetic analysis.
- [RAxML](https://github.com/stamatak/standard-RAxML): Maximum Likelihood-based phylogenetic tree construction.
- [IQTREE2](https://github.com/iqtree/iqtree2): Maximum Likelihood-based phylogenetic tree construction.
- [MrBayes](https://github.com/NBISweden/MrBayes): Bayesian inference tool for phylogenetic analysis.

**Step 1: Concatenating sequences**
```
AMAS.py concat -i *.fasta -f fasta -d dna
# Concatenate gene sequences into a single file for phylogenetic analysis.

pxs2phy -s concatenated.fasta -o concatenated.phy
# Convert the concatenated sequence file from FASTA format to PHYLIP format, which is required for certain downstream analyses.
```

**Step 2: Partitioning**
```
python PartitionFinder.py --raxml 2_partitionfinder -p 50
# Run PartitionFinder to determine the best partitioning scheme for RAxML analysis
```

**Step 3: Tree estimation**  
**Step 3-A: IQTREE2**
```
iqtree -s mo.phy -p mo.nex -B 1000 -alrt 1000 -czb -nt AUTO
# -s: Input alignment file (in PHYLIP format).
# -p: Partition file to specify different models for different parts of the alignment.
# -B: Number of bootstrap replicates.
# -alrt: SH-aLRT support analysis.
# -czb: Collapse branches with near-zero length to avoid overfitting.
# -nt: Number of threads to use for parallel processing.
```

**Step 3-B: RAxML**
```
raxmlHPC-PTHREADS-SSE3 -T 10 -f a -N 200 -q partition.txt -p 12345 -x 12345 -s concatenated.phy -n mo.tre -m GTRGAMMA
# -T: Number of threads for parallel execution.
# -f: Algorithm ('a' for rapid bootstrap analysis followed by a best-scoring maximum likelihood tree search).
# -N: Number of bootstrap replicates.
# -q: Partition file specifying the partitioning scheme.
# -p: Random seed for parsimony inferences.
# -x: Random seed for the rapid bootstrap analysis.
# -s: Input sequence alignment file (PHYLIP format).
# -n: Output file suffix for the resulting tree.
# -m: Substitution model.
```

**Step 3-C: MrBayes**
```
mpirun -np 4 mb concatenated.nex
# Run MrBayes using multiple processes to infer the phylogenetic tree with Bayesian methods, using the concatenated alignment file in Nexus format.
```

## 6.2 **Coalescent-based Method**
The **coalescent method** (also known as the "species tree" method) is based on population genetics models and explicitly accounts for differences between gene trees due to processes like incomplete lineage sorting (ILS). A common tool for this approach is ASTRAL.

Key concepts:
- Gene trees vs. species trees: This method infers individual gene trees from different loci and then uses these gene trees to infer a species tree. The species tree represents the overarching evolutionary relationships between species, while gene trees may differ due to ILS or other factors.  
- Coalescent model: The coalescent process models how gene variants trace back to a common ancestor and accounts for the stochastic nature of lineage sorting over time. 
 
Key steps:
- Estimate individual gene trees: Each gene is analyzed separately, and gene trees are built using methods like Maximum Likelihood (ML).  
- Species tree inference: The species tree is then inferred from the collection of gene trees using coalescent-based algorithms (e.g., ASTRAL, MP-EST, or BEST). These methods look for the tree that best reconciles the differences across gene trees while accounting for ILS.

**Dependencies**:
- [RAxML](https://github.com/stamatak/standard-RAxML): Maximum Likelihood-based phylogenetic tree construction.
- [phyx](https://github.com/FePhyFoFum/phyx): Designed for phylogenetic and evolutionary biology tasks, phyx includes utilities for file conversions, tree manipulation, and annotation.
- [ASTRAL](https://github.com/smirarab/ASTRAL):Estimating species trees.

**Step 1: Estimate individual gene trees**
```
for x in *.fasta; do echo "$x" >> namelist.txt; done
# Create a list of gene alignment files (in FASTA format) to use for gene tree construction.

for name in $(cat namelist.txt); do 
  raxmlHPC-PTHREADS-SSE3 -T 8 -f a -N 200 -p 12345 -x 12345 -s "$name" -n "$name" -m GTRGAMMA
done
# Run RAxML for each gene alignment to generate individual gene trees.
# -T: Number of threads.
# -f: Algorithm ('a' for rapid bootstrap analysis followed by a best-scoring ML tree search).
# -N: Number of bootstrap replicates.
# -p: Random seed for parsimony inferences.
# -x: Random seed for the rapid bootstrap analysis.
# -s: Input file.
# -n: Output file suffix for the resulting tree.
# -m: Substitution model.
# Construct gene trees for species tree analysis

for x in *.tre; do 
  pxcolt -t "$x" -l 0.1 -o "$x.nw"
done
# Collapse branches with support values below 10% to simplify the gene trees before species tree analysis.
# -t: Input tree file.
# -l: Support threshold for collapsing branches (0.1 = 10%).
# -o: Output tree file with collapsed branches.

cat *.nw > mo.trees
# Concatenate all collapsed gene trees into a single file for species tree inference.
```
**Step 2: Species tree inference**
```
java -jar astral.5.7.8.jar -i mo.trees -o astral.tre 2>mo_scn.log
# Run ASTRAL to infer the species tree from the concatenated gene trees.
# -i: Input gene trees file.
# -o: Output species tree file.
# 2>mo_scn.log: Redirect log output to a file.
