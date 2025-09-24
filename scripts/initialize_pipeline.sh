#!/bin/bash
set -euo pipefail

module load miniforge || { echo "Failed to load miniforge module"; exit 1; }

# Get script directory
scriptfile="$0"
script_path=$(dirname "$(realpath "$scriptfile")")

echo "Scripts are here: $script_path"
echo "Moving up one level, and making envs"

cd "$script_path/.."
top_dir=$PWD
mkdir -p envs
envs_dir=$top_dir/envs

# Create bwa environment
if [ ! -d "$envs_dir/bwa" ]; then
    echo "Creating bwa environment..."
    conda create -p "$envs_dir/bwa" -y bwa || { echo "Failed to create bwa env"; exit 1; }
fi

# Create edirect environment
if [ ! -d "$envs_dir/edirect" ]; then
    echo "Creating edirect environment..."
    conda create -p "$envs_dir/edirect" -y entrez-direct || { echo "Failed to create edirect env"; exit 1; }
fi

if [ ! -d "$envs_dir/samtools" ]; then
    echo "Creating samtools environment..."
    conda create -p "$envs_dir/samtools" -y samtools || { echo "Failed to create samtools env"; exit 1; }
fi

# Create R environment
if [ ! -d "$envs_dir/R" ]; then
    echo "Creating R environment..."
    conda create -p "$envs_dir/R" -y r-base r-readr r-tidyr r-dplyr r-stringr || { echo "Failed to create R env"; exit 1; }
fi



### now grab the reference accessions
echo "if not downloaded yet, downloading accessions"
source activate "$envs_dir/edirect"
cd $top_dir
mkdir -p reference_fastas
cd reference_fastas

n_accessions=$(cat ../inputs/Influenza_A_accessions.tsv | wc -l)
n_fastas=$(find "$top_dir/reference_fastas/" -maxdepth 1 -type f -name "*.fasta" | wc -l)
if [ ! "$n_accessions" == "$n_fastas" ]; then
    echo "downloading Influenza A reference fastas..."
    
    while IFS=$'\t' read -r accession subtype segment name; do
        if [ ! -f "${accession}_${subtype}_${segment}.fasta" ]; then
            echo "Accession: $accession, Subtype: $subtype, Segment: $segment, Name: $name"
            efetch -db nuccore -id "$accession" -format fasta > "${accession}_${subtype}_${segment}.fasta"
        fi
    done < ../inputs/Influenza_A_accessions.tsv
fi

echo "if not combined yet, making combined fasta"
if [ ! -f $top_dir/reference_fastas/combined/combined.fasta ]; then
    mkdir -p $top_dir/reference_fastas/combined/
    cat $top_dir/reference_fastas/*.fasta | grep -v '^$' > $top_dir/reference_fastas/combined/combined.fasta
fi

echo "if not done yet, making each subtype's fasta"
subtypes=($(cut -f2 $top_dir/inputs/Influenza_A_accessions.tsv | sort | uniq))
subtype_ref_to_use=$top_dir/inputs/Influenza_A_single_subtype_accessions.tsv
n_subtypes=${#subtypes[@]}
mkdir -p $top_dir/reference_fastas/subtypes/
n_subtype_fastas=$(find "$top_dir/reference_fastas/subtypes/" -maxdepth 1 -type f -name "*.fasta" | wc -l)
if [ ! "$n_subtype_fastas" == "$n_subtypes" ]; then
    for subtype in ${subtypes[@]}; do
        echo "concatenating acccession for subtype $subtype"
        awk -v subtype="$subtype" '$2 == subtype {print $1 "_" $2 "_" $3 ".fasta"}' "$subtype_ref_to_use" > "${subtype}_file_list.txt"
        cat $(<"${subtype}_file_list.txt") | grep -v '^$' > $top_dir/reference_fastas/subtypes/${subtype}.fasta
        rm ""${subtype}_file_list.txt""
    done
fi

# bwa index them
conda deactivate
source activate $envs_dir/bwa
cd $top_dir/reference_fastas/subtypes/
fastas=($(find "$top_dir/reference_fastas/subtypes/" -maxdepth 1 -type f -name "*.fasta"))
for fasta in ${fastas[@]}; do
    bwa index $fasta
done

# make the table with just the HA, then just the NA segments
awk '$3 == 4 {gsub(/N[0-9]+/, "", $2); print $1 "\t" $2 "\t" $3 "\t" $4}' $top_dir/inputs/Influenza_A_accessions.tsv | \
    cut -f1-2 > $top_dir/inputs/Ha_accession_table.tsv
    
awk '$3 == 6 {gsub(/H[0-9]+/, "", $2); print $1 "\t" $2 "\t" $3 "\t" $4}' $top_dir/inputs/Influenza_A_accessions.tsv | \
    cut -f1-2 > $top_dir/inputs/Na_accession_table.tsv
    
### Now parse down to a reduced combined reference

cd ${top_dir}

source activate ${envs_dir}/R

Rscript ./scripts/parse_NCBI_Virus_accession_table_and_get_single_HANA_combined_ref.R
