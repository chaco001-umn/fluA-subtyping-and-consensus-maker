#!/bin/bash



if [ "$3" == "" ]; then
echo "must supply 3 arguments. R1 fastq, R2 fastq, outputdir, e.g.
./determine_subtype_and_create_consensus.sh /scratch.global/chaco001/02202025_results/kraken2_standard/taxon_reads/MK_01222025_2_S44_L001_Influenza_A_11320_R1_001.fastq.gz /scratch.global/chaco001/02202025_results/kraken2_standard/taxon_reads/MK_01222025_2_S44_L001_Influenza_A_11320_R2_001.fastq.gz /scratch.global/chaco001/02202025_results/influenza_a
"
fi

R1=$1
R2=$2
output_path=$3
sample=$(basename $R1)
sample=${sample/_R1_001.fastq.gz/}
echo "sample name is $sample"

mkdir -p $output_path
scriptfile="$0"
script_path=$(dirname "$(realpath "$scriptfile")")
cd "$script_path/.."
top_dir=$PWD

flu_ref=$top_dir/reference_fastas/combined/combined.fasta
subtype_dir=$top_dir/reference_fastas/subtypes
# this simple file shows which accessions are HANA; its these we count to guess the subtype, not the other segments
HANA_segments=$top_dir/inputs/HaNa_accession_table.tsv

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

# count just the HaNa read mappings
echo "subset and count the HaNa segments per subtype"
awk 'NR==FNR {subtype[$1]=$2; next} ($1 in subtype) {reads[subtype[$1]] += $7} END {for (s in reads) print s, reads[s]}' $HANA_segments ${sample}_coverage_with_reads.txt > ${sample}_subtypes_with_HANA_reads.txt

subtypes_to_map=($(cut -f1 -d" " ${sample}_subtypes_with_HANA_reads.txt))
echo "got hits to HaNa in following subtype(s): ${subtypes_to_map[@]}"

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



