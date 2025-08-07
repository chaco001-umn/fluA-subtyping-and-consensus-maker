This repo is used to detect the subtype of a set of Influenza A reads, then generate a consensus using that subtype. 

How it works:

1) All subtyped Influenza A complete assemblies in NCBI Virus, and in Refseq, were downloaded and concatenated
2) The reads are mapped to this concatenated reference
3) The reads mapping to each fasta in the combined reference are counted
4) The above counts are summed per HA, and per NA segment. In test cases, a single HA and a single NA hit was found.

IMPORTANT NOTE: If there input reads were a mix of subtypes, this will assume there is just one

5) The reads will now be mapped to the specific, mapped subtype's 8-segment genome.
6) A consensus genome will be created in fasta format. 

### USAGE:

After cloning, run 

```
./scripts/initialize_pipeline.sh 
```

This will install the needed conda envs (bwa, samtools, entrez-direct) and will download / parse / combine / index the needed fastas.

Then to run, do

```
./scripts/determine_subtype_and_create_consensus.sh path/to/R1.fastq.gz path/to/R2.fastq.gz path/to/output/directory
```

### OUTPUT: 

[samplename]_coverage_with_reads.txt - a tab-separated file showing the fasta, n bases mapped, average depth, n bases covered, length of the fasta, coverage of the fasta (percent), and reads mapped to the contig
[samplename]_subtypes_with_HA_reads.tsv - a tab-separated file showing the HA subtype which received any reads and how many reads mapped to them. These are sorted in descending order
[samplename]_subtypes_with_NA_reads.tsv - like above but with NA reads

The HANA subtype is chosen from the top hit in the two files above

[samplename]_[subtype].bam - a bam file from mapping the reads to a specific subtype 8-segment genome
[samplename]_[subtype]_consensus.fasta - a fasta of the consensus from mapping in the above bam


### TODO:

1. make it possible to map to all hit HA NA in the cases there > 1 is found. likely should have a min reads threshodl
2. make it take single end, and long reads, as well. implement minimap for this case. 
3. calculate some coverage statistics for the final mapping
4. make a small html report with the consensus fasta, and the HANA read count hits, embedded
5. let uses adjust some internal parameters such as the consensus, which right now is a simple majority (0.51)
6. there are probably some MSI-specific path things in there (I think I module load miniforge). Might want to change or at least note.