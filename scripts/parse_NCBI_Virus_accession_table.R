rm(list = ls())
library(readr)
library(dplyr)
library(stringr)
library(tidyr)

metadata = read_tsv("./influenza_a_subtyping_and_consensus/inputs/NCBI_Virus_influenza_A_complete.tsv")
refseq = read_tsv("./influenza_a_subtyping_and_consensus/inputs/initial_Influenza_A_accessions.tsv",
                  col_names = c("Accession","Genotype","Segment","Organism_Name"))
metadata = metadata %>%
  select(Accession, Genotype, Organism_Name, Segment) %>%
  mutate(source = "Genbank") %>%
  rbind(refseq %>% 
          mutate(source = "refseq")) %>%
  filter(!is.na(Segment)) %>%
  filter(str_detect(Genotype, "H") &
           str_detect(Genotype, "N")) %>%
  group_by(Organism_Name) %>%
  filter(n() == 8) %>%
  ungroup()

metadata %>%
  select(Accession, Genotype, Segment, Organism_Name) %>%
  write_tsv("./influenza_a_subtyping_and_consensus/inputs/Influenza_A_accessions.tsv",
            col_names = FALSE)

## also get a list of one Name per Genotype for final mapping.
## prioritize refseq genomes, otherwise arbitrarily grab the "first"
subtype_organisms = metadata %>%
  select(Genotype, Organism_Name, source) %>%
  group_by(Genotype) %>%
  summarize(Genotype = first(Genotype),
            Organism_Name = {
              refseqs = sum(source == "refseq")
              ifelse(refseqs > 0, 
                     first(Organism_Name[source == "refseq"]),
                     first(Organism_Name))
            },
            source = ifelse(sum(source=="refseq") > 0, 
                     "refseq",
                     "Genbank")
            ) %>%
  ungroup() %>%
  pull(Organism_Name)

#### make just an HANA list, with just one H and one N per subtype

metadata %>%
  filter(Segment %in% c(4,6)) %>% 
  extract(Genotype, into = c("H", "N"), regex = "H([0-9]+)N([0-9]+)",remove = FALSE) %>%
  mutate(seg_number = as.numeric(ifelse(Segment == 4, H, N))) %>% 
  arrange(desc(source)) %>%
  group_by(Segment, seg_number) %>%
  summarize(Accession = first(Accession),
            Genotype = first(Genotype),
            Organism_Name = first(Organism_Name),
            source = first(source)) %>%
  ungroup() %>%
  arrange(Segment, seg_number) %>% print(n = Inf)

metadata %>%
  select(Accession, Genotype, Segment, Organism_Name) %>%
  filter(Organism_Name %in% subtype_organisms) %>%
  write_tsv("./influenza_a_subtyping_and_consensus/inputs/Influenza_A_single_subtype_accessions.tsv",
            col_names = FALSE)
