**Step1: hybpiper_assemble**
```
for name in $(cat namelist.txt); 
do 
hybpiper assemble -r ${name}_1.fq.gz ${name}_2.fq.gz -t_dna reference.fasta --cpu 50 --prefix ${name} --bwa;
done
# -r: readfiles
# -t_data: FASTA file containing DNA target sequences for each gene
# --cpu: number of CPUs
# --prefix: directory name for pipeline output
# --bwa: use BWA to search reads for hits to target
```

**Step2: hybpiper_summary**
```
hybpiper stats -t_dna reference.fasta gene namelist.txt
# -t_data: FASTA file containing DNA target sequences for each gene
```

**Step3: hybpiper_heatmap**
```
hybpiper recovery_heatmap seq_lengths.tsv --heatmap_filetype pdf
# seq_lengths.tsv: output from Step2
# --heatmap_filetype: file type to save the output heatmap image
```

**Step4: paralog_retriever**
```
hybpiper paralog_retriever namelist.txt -t_dna reference.fasta --heatmap_filetype pdf
# -t_data: FASTA file containing DNA target sequences for each gene
# --heatmap_filetype: file type to save the output heatmap image
