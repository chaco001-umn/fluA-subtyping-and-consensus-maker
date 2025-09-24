#!/bin/bash

module load miniforge

if [ "$3" == "" ]; then
echo "must supply 3 arguments. R1 fastq, R2 fastq, outputdir, e.g.
./determine_subtype_and_create_consensus.sh /scratch.global/chaco001/02202025_results/kraken2_standard/taxon_reads/MK_01222025_2_S44_L001_Influenza_A_11320_R1_001.fastq.gz /scratch.global/chaco001/02202025_results/kraken2_standard/taxon_reads/MK_01222025_2_S44_L001_Influenza_A_11320_R2_001.fastq.gz /scratch.global/chaco001/02202025_results/influenza_a
"
exit 1
fi

R1=$(realpath $1)
R2=$(realpath $2)
output_path=$(realpath $3)
sample=$(basename $R1)
sample=${sample/_R1_001.fastq.gz/}
sample=${sample/1.fastq.gz/}
echo "sample name is $sample"
echo "output path is $output_path"

mkdir -p $output_path
script_path=/home/osbor026/shared/RI_analysis/wastewater_genome_pipeline/influenza_a_subtyping_and_consensus/scripts
top_dir=/home/osbor026/shared/RI_analysis/wastewater_genome_pipeline/influenza_a_subtyping_and_consensus

cd ${top_dir}

# combined_oneper.fasta has only one accession per Hx and per Nx, to avoid cross-mapping to,e.g., multiple H1s
flu_ref=$top_dir/reference_fastas/combined/combined_oneper.fasta
subtype_dir=$top_dir/reference_fastas/subtypes
# these simple files shows which accessions are HA or NA; its these we count to guess the subtype, not the other segments
HA_segments=$top_dir/inputs/Ha_accession_table.tsv
NA_segments=$top_dir/inputs/Na_accession_table.tsv

source activate $top_dir/envs/bwa
bwa index $flu_ref

#### map from viral reads
cd $output_path
bwa mem -t 1 -M ${flu_ref} $R1 $R2 -o ${output_path}/${sample}_Influenza_A.sam

source activate $top_dir/envs/samtools
# get depth statistics
echo "get coverage statistics"
samtools view -bS -F 0x900 -q 30 ${output_path}/${sample}_Influenza_A.sam | \
    samtools sort | \
    samtools depth -a - | \
    awk '{
            sum[$1]+=$3;
            full[$1]++;                  # Counts all positions (because -a includes zeros)
        if ($3 > 0) covered[$1]++;   # Counts only positions with coverage
        } END {
        for (ref in sum)
            print ref, sum[ref], sum[ref]/full[ref], covered[ref], full[ref], (covered[ref]/full[ref])*100
        }' > ${sample}_coverage_stats.txt

# also get reads per ref, only primary with MQ >= 30
echo "get read counts per contig"
samtools view -bS -F 0x900 -q 30 ${output_path}/${sample}_Influenza_A.sam | \
    samtools sort > ${output_path}/${sample}_Influenza_A.bam
samtools index ${output_path}/${sample}_Influenza_A.bam
samtools idxstats ${output_path}/${sample}_Influenza_A.bam | awk '{print $1, $3}' > ${sample}_read_counts.txt



# Join both tables on reference name
echo "join tables"
awk 'NR==FNR {reads[$1]=$2; next} {print $0, reads[$1]}' ${sample}_read_counts.txt ${sample}_coverage_stats.txt > ${sample}_coverage_with_reads.txt

# count just the Ha read mappings
echo "subset and count the Ha segments per subtype"
awk 'NR==FNR {subtype[$1]=$2; next} ($1 in subtype) {reads[subtype[$1]] += $7} END {for (s in reads) print s, reads[s]}' $HA_segments ${sample}_coverage_with_reads.txt | \
    sort -k2,2nr > ${sample}_subtypes_with_HA_reads.txt
awk 'NR==FNR {subtype[$1]=$2; next} ($1 in subtype) {reads[subtype[$1]] += $7} END {for (s in reads) print s, reads[s]}' $NA_segments ${sample}_coverage_with_reads.txt | \
    sort -k2,2nr > ${sample}_subtypes_with_NA_reads.txt

# ideally we map more than the top if there was > 1 hit, but for now, just do the top hit
HA_tophit=($(head -1 ${sample}_subtypes_with_HA_reads.txt | \
        cut -f1 -d" "))
NA_tophit=($(head -1 ${sample}_subtypes_with_NA_reads.txt | \
        cut -f1 -d" "))
        
subtypes_to_map=${HA_tophit}${NA_tophit}

echo "top HA hit: ${HA_tophit}"
echo "top NA hit: ${NA_tophit}"

if [ "$HA_tophit" == "" ]; then
    echo "no reads mapped to HA, skipping consensus generation and exiting..."
    exit 0
fi
if [ "$NA_tophit" == "" ]; then
    echo "no reads mapped to NA, skipping consensus generation and exiting..."
    exit 0
fi

echo "mapping to following subtype: ${subtypes_to_map[@]}"

## Map them
source activate $top_dir/envs/bwa
for subtype in ${subtypes_to_map[@]};do
    echo "mapping reads to $subtype"
    subtype_fasta=${subtype_dir}/${subtype}.fasta
    bwa mem -t 1 -M ${subtype_fasta} $R1 $R2 -o ${output_path}/${sample}_${subtype}.sam
done

## make consensus
source activate $top_dir/envs/samtools
for subtype in ${subtypes_to_map[@]};do
    samtools view -bS -F 0x900 -q 30 ${output_path}/${sample}_${subtype}.sam | \
        samtools sort > ${output_path}/${sample}_${subtype}.bam
    samtools index ${output_path}/${sample}_${subtype}.bam
    samtools consensus -m simple -q -c 0.51 -o ${output_path}/${sample}_${subtype}_consensus.fasta ${output_path}/${sample}_${subtype}.bam
done

## remove intermediate files
rm ${output_path}/${sample}_Influenza_A.sam
rm ${output_path}/${sample}_Influenza_A.bam
rm ${output_path}/${sample}_Influenza_A.bam.bai

echo "done making fluA consensus!"

