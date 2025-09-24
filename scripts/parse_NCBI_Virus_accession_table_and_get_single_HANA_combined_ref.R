rm(list = ls())
library(readr)
library(dplyr)
library(stringr)
library(tidyr)

####
# After testing, I decided to have a single H and N per subtype, because
# I was getting fragments in which one read mapped to one H1 and the other 
# read mapped better to a different H1, which led those fragments to be 
# tossed and no classifications to be had. 
###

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

#### make just an HANA list, with just one H and one N per subtype

single_acc = metadata %>%
  filter(Segment %in% c(4,6)) %>% 
  extract(Genotype, into = c("H", "N"), regex = "H([0-9]+)N([0-9]+)",remove = FALSE) %>%
  mutate(seg_number = as.numeric(ifelse(Segment == 4, H, N))) %>% 
  mutate(seg_name = ifelse(Segment == 4, paste0("H", seg_number),
                           paste0("N", seg_number))) %>%
  arrange(desc(source)) %>%
  group_by(Segment, seg_name, seg_number) %>%
  summarize(Accession = first(Accession),
            Genotype = first(Genotype),
            Organism_Name = first(Organism_Name),
            source = first(source)) %>%
  ungroup() %>%
  mutate(filename = paste0(Accession, "_", Genotype, "_", Segment, ".fasta")) %>%
  arrange(Segment, seg_number) 

Hx = single_acc %>% filter(Segment == 4)
Nx = single_acc %>% filter(Segment == 6)

#### this step has to be done AFTER initialize_pipeline.sh has been run,
#### because it relies on downloaded fastas. 

output_file= "./influenza_a_subtyping_and_consensus/reference_fastas/combined/combined_oneper.fasta"
files = paste0("./influenza_a_subtyping_and_consensus/reference_fastas/", single_acc$filename)
all_lines <- unlist(lapply(files, readLines))
writeLines(all_lines, output_file)
