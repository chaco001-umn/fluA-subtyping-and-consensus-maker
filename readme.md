This repo attempts to use a subset of Influenza A references to determine the subtype of a set of flu paired reads, then maps to that subset, and creates a consensus.

It focuses on the most common and deadly subtypes.

It first maps to a concatenated reference of all of the subtypes eight segments (NOT de-duplicated).

Then, it counts the reads which mapped to each subtype's H and N segments (segments 4 and 6). 

Any subtype which had mappings to these subtypes, it re-maps the reads (yes, all of them) to each of the specific subtypes, and uses samtools to create a consensus.


After cloning, run ./scripts/initialize_pipeline.sh 

This will install the needed conda envs (bwa, samtools, entrez-direct) and will download / parse / combine / index the needed fastas

Then to run, do

./scripts/determine_subtype_and_create_consensus.sh path/to/R1.fastq.gz path/to/R2.fastq.gz path/to/output/directory
