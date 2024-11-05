[SNaQ (Species Network Analysis with Quartets)](https://github.com/JuliaPhylo/PhyloNetworks.jl/wiki/SNaQ) is a method used in phylogenetics to infer reticulate evolutionary relationships, which include not only tree-like divergence but also hybridization events among lineages. Unlike traditional phylogenetic trees, which assume a branching-only process, SNaQ generates phylogenetic networks by adding hybridization edges to tree structures, capturing non-treelike evolutionary signals.

**Step 1: Install Julia**
```
conda install -c conda-forge julia
```
**Step 2: Run Hybrid Network Analysis**
```
using PhyloNetworks
using PhyloPlots

# Load RAxML gene trees
raxmlCF = readTrees2CF("raxml/besttrees.tre", writeTab=false, writeSummary=false)
# Load ASTRAL species tree (using a specific topology)
astraltree = readMultiTopology("astral/astral.tre")[102]

using Distributed
addprocs(10) # Add processors for parallel computing

@everywhere using PhyloNetworks

# Estimate networks with increasing numbers of hybridization events
net0 = snaq!(astraltree, raxmlCF, hmax=0, filename="snaq/net0_raxml", seed=123, runs=50)
net1 = snaq!(net0, raxmlCF, hmax=1, filename="snaq/net1_raxml", seed=456, runs=50)
net2 = snaq!(net1, raxmlCF, hmax=2, filename="snaq/net2_raxml", seed=789, runs=50)
net3 = snaq!(net2, raxmlCF, hmax=3, filename="snaq/net3_raxml", seed=456, runs=50)
net4 = snaq!(net3, raxmlCF, hmax=4, filename="snaq/net4_raxml", seed=789, runs=50)
```

**Step 3: Plotting Results**

```
using PhyloNetworks 
using PhyloPlots 
using RCall

# Root each estimated network at the specified outgroup
net0 = readSnaqNetwork("snaq/net0_raxml.out")
rootatnode!(net0, "Outgroup")
net1 = readSnaqNetwork("snaq/net1_raxml.out")
rootatnode!(net1, "Outgroup")
net2 = readSnaqNetwork("snaq/net2_raxml.out")
rootatnode!(net2, "Outgroup")
net3 = readSnaqNetwork("snaq/net3_raxml.out")
rootatnode!(net3, "Outgroup")
net4 = readSnaqNetwork("snaq/net4_raxml.out")
rootatnode!(net3, "Outgroup")
```

