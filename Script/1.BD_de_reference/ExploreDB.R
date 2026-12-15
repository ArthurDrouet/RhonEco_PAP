#!/usr/bin/env Rscript

#### Reference Database Exploration ####
# Date    : 12/2026
# Project : RHONECO - PAP
# Author  : Arthur DROUET
# Marker  : FISH - 12S Teleo
#
# Objective:
# Characterize the taxonomic and genetic diversity
# of the INBO Valentini Teleo reference database.


### 1. Environment ####

library(Biostrings)
library(dplyr)
library(tidyr)
library(ggplot2)

theme_set(theme_bw(base_size = 12))


### 2. Parameters ####

ROOT <- "c:/Users/adrouet/Documents/RhonEco/MB_PAP_LTS_MultiTaxa"
setwd(ROOT)

TAXON <- "Fish" # Fish, Inse, Diat
BD <- "INBO_Valentini_teleo"
BDName <- "all_seqs_INBO_Valentini_teleo_amplified.fasta"

INPUT <- file.path("Data", "TaxoRef_Data", TAXON, BD, BDName)
OUT <- file.path("Results", "1.BD_de_reference", TAXON, BD)

FIG <- file.path(OUT, "Figures")
TAB <- file.path(OUT, "Tables")

dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(plot, filename, width = 8, height = 5) {
  ggsave(
    filename = file.path(FIG, filename),
    plot = plot,
    width = width,
    height = height
  )
}


### 3. Import reference database ####

cat("\n3. Import reference database\n")

fasta <- readDNAStringSet(INPUT)

headers <- names(fasta)

# Extract annotations from OBITools FASTA headers
get_annotation <- function(field) {

  pattern <- paste0(
    "(?:^|[;[:space:]])",
    field,
    "=([^;]*)"
  )

  matches <- regmatches(
    headers,
    regexec(pattern, headers, perl = TRUE)
  )

  vapply(matches, function(x) {
    if (length(x) > 1) {
      value <- trimws(x[2])
      if (nzchar(value)) value else NA_character_
    } else {
      NA_character_
    }
  }, character(1))
}

# Build metadata table
DB <- data.frame(
  Accession = sub(" .*", "", headers),
  Sequence = toupper(as.character(fasta)),
  TaxID = get_annotation("taxid"),
  Rank = get_annotation("rank"),
  Species = get_annotation("species_name"),
  Genus = get_annotation("genus_name"),
  Family = get_annotation("family_name"),
  Forward_error = as.integer(get_annotation("forward_error")),
  Reverse_error = as.integer(get_annotation("reverse_error")),
  Forward_match = get_annotation("forward_match"),
  Reverse_match = get_annotation("reverse_match"),
  Original_length = as.integer(get_annotation("seq_length_ori")),
  stringsAsFactors = FALSE
)

DB$Length <- width(fasta)

# Nucleotide composition
composition <- letterFrequency(
  fasta,
  letters = c("A", "C", "G", "T")
)

DB$Ambiguous <- DB$Length - rowSums(composition)

DB$GC <- ifelse(
  rowSums(composition) > 0,
  100 * (composition[, "G"] + composition[, "C"]) /
    rowSums(composition),
  NA_real_
)

DB$Total_error <- DB$Forward_error + DB$Reverse_error

write.csv(
  DB,
  file.path(TAB, "01_Reference_metadata.csv"),
  row.names = FALSE
)

cat("Reference sequences:", nrow(DB), "\n")


### 4. General statistics ####

cat("\n4. General statistics\n")

Summary <- data.frame(
  Metric = c(
    "Reference sequences",
    "Unique sequences",
    "Unique accessions",
    "Species names",
    "Genera",
    "Families",
    "Mean length",
    "Median length",
    "Minimum length",
    "Maximum length",
    "Mean GC (%)",
    "Sequences with ambiguous bases",
    "References without species name",
    "References without taxid"
  ),

  Value = c(
    nrow(DB),
    n_distinct(DB$Sequence),
    n_distinct(DB$Accession),
    n_distinct(DB$Species, na.rm = TRUE),
    n_distinct(DB$Genus, na.rm = TRUE),
    n_distinct(DB$Family, na.rm = TRUE),
    mean(DB$Length),
    median(DB$Length),
    min(DB$Length),
    max(DB$Length),
    mean(DB$GC, na.rm = TRUE),
    sum(DB$Ambiguous > 0),
    sum(is.na(DB$Species)),
    sum(is.na(DB$TaxID))
  )
)

Summary$Value <- round(Summary$Value, 2)

print(Summary, row.names = FALSE)

write.csv(
  Summary,
  file.path(TAB, "02_General_statistics.csv"),
  row.names = FALSE
)


### 5. Sequence characteristics ####

cat("\n5. Sequence characteristics\n")

#### 5.1 Sequence length ####

p_length <- ggplot(DB, aes(x = Length)) +
  geom_histogram(
    binwidth = 1,
    fill = "steelblue",
    colour = "white"
  ) +
  geom_vline(
    xintercept = median(DB$Length),
    linetype = "dashed"
  ) +
  labs(
    title = "Teleo reference sequence length",
    x = "Sequence length (bp)",
    y = "Number of references"
  )

save_plot(p_length, "01_Sequence_length.pdf")


#### 5.2 GC content ####

p_gc <- ggplot(DB, aes(x = GC)) +
  geom_histogram(
    binwidth = 1,
    fill = "steelblue",
    colour = "white"
  ) +
  labs(
    title = "GC content of reference sequences",
    x = "GC content (%)",
    y = "Number of references"
  )

save_plot(p_gc, "02_GC_content.pdf")


### 6. Taxonomic diversity ####

cat("\n6. Taxonomic diversity\n")

#### 6.1 Family composition ####

Family_summary <- DB %>%
  filter(!is.na(Family)) %>%
  group_by(Family) %>%
  summarise(
    References = n(),
    Species = n_distinct(Species, na.rm = TRUE),
    Genera = n_distinct(Genus, na.rm = TRUE),
    Unique_sequences = n_distinct(Sequence),
    .groups = "drop"
  ) %>%
  arrange(desc(Species))

write.csv(
  Family_summary,
  file.path(TAB, "03_Family_summary.csv"),
  row.names = FALSE
)

p_family <- Family_summary %>%
  slice_max(Species, n = 25, with_ties = FALSE) %>%
  ggplot(aes(
    x = reorder(Family, Species),
    y = Species
  )) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    title = "Taxonomic richness by family",
    subtitle = "25 most species-rich families",
    x = NULL,
    y = "Number of species names"
  )

save_plot(p_family, "03_Family_richness.pdf", 9, 8)


#### 6.2 References per species ####

Species_summary <- DB %>%
  filter(!is.na(Species)) %>%
  group_by(Species, Genus, Family) %>%
  summarise(
    References = n(),
    Haplotypes = n_distinct(Sequence),
    Mean_length = mean(Length),
    Min_length = min(Length),
    Max_length = max(Length),
    .groups = "drop"
  ) %>%
  arrange(desc(References))

write.csv(
  Species_summary,
  file.path(TAB, "04_Species_summary.csv"),
  row.names = FALSE
)

p_ref <- ggplot(Species_summary, aes(x = References)) +
  geom_histogram(
    binwidth = 1,
    fill = "steelblue",
    colour = "white"
  ) +
  labs(
    title = "Reference coverage per species",
    x = "Number of reference sequences",
    y = "Number of species"
  )

save_plot(p_ref, "04_References_per_species.pdf")


### 7. Genetic diversity ####

cat("\n7. Genetic diversity\n")

#### 7.1 Haplotypes per species ####

p_hap <- ggplot(Species_summary, aes(x = Haplotypes)) +
  geom_histogram(
    binwidth = 1,
    fill = "steelblue",
    colour = "white"
  ) +
  labs(
    title = "Intraspecific sequence diversity",
    x = "Number of distinct sequences per species",
    y = "Number of species"
  )

save_plot(p_hap, "05_Haplotypes_per_species.pdf")


#### 7.2 References vs haplotypes ####

p_div <- ggplot(
  Species_summary,
  aes(x = References, y = Haplotypes)
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  geom_point(alpha = 0.4, colour = "steelblue") +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    title = "Reference redundancy",
    x = "Number of references (log scale)",
    y = "Number of distinct sequences (log scale)"
  )

save_plot(p_div, "06_Reference_redundancy.pdf")


### 8. Primer mismatches ####

cat("\n8. Primer mismatches\n")

Primer_summary <- DB %>%
  count(Forward_error, Reverse_error, name = "References") %>%
  mutate(
    Frequency = 100 * References / sum(References)
  )

write.csv(
  Primer_summary,
  file.path(TAB, "05_Primer_mismatches.csv"),
  row.names = FALSE
)

p_primer <- DB %>%
  select(Forward_error, Reverse_error) %>%
  pivot_longer(
    everything(),
    names_to = "Primer",
    values_to = "Mismatch"
  ) %>%
  ggplot(aes(x = factor(Mismatch), fill = Primer)) +
  geom_bar(position = "dodge") +
  labs(
    title = "In silico primer mismatches",
    x = "Number of mismatches",
    y = "Number of references",
    fill = "Primer"
  )

save_plot(p_primer, "07_Primer_mismatches.pdf")


### 9. Taxonomic resolution ####

cat("\n9. Taxonomic resolution\n")

#### 9.1 Identical sequences across taxa ####

collapse_taxa <- function(x) {
  paste(sort(unique(na.omit(x))), collapse = "; ")
}

Sequence_summary <- DB %>%
  group_by(Sequence) %>%
  summarise(
    References = n(),

    N_species = n_distinct(Species, na.rm = TRUE),
    N_genera = n_distinct(Genus, na.rm = TRUE),
    N_families = n_distinct(Family, na.rm = TRUE),

    Missing_species = any(is.na(Species)),
    Missing_genus = any(is.na(Genus)),
    Missing_family = any(is.na(Family)),

    Species = collapse_taxa(Species),
    Genera = collapse_taxa(Genus),
    Families = collapse_taxa(Family),

    .groups = "drop"
  ) %>%
  mutate(
    Resolution = case_when(
      N_species == 1 & !Missing_species &
        N_genera == 1 & !Missing_genus &
        N_families == 1 & !Missing_family ~ "Species",

      N_genera == 1 & !Missing_genus &
        N_families == 1 & !Missing_family ~ "Genus",

      N_families == 1 & !Missing_family ~ "Family",

      TRUE ~ "Higher rank / unresolved"
    )
  )

write.csv(
  Sequence_summary,
  file.path(TAB, "06_Unique_sequences.csv"),
  row.names = FALSE
)


#### 9.2 Ambiguous species identification ####

Shared_sequences <- Sequence_summary %>%
  filter(N_species > 1) %>%
  arrange(desc(N_species))

write.csv(
  Shared_sequences,
  file.path(TAB, "07_Shared_sequences.csv"),
  row.names = FALSE
)


#### 9.3 Taxonomic resolution summary ####

Resolution_summary <- Sequence_summary %>%
  count(Resolution, name = "Sequences") %>%
  mutate(
    Percentage = 100 * Sequences / sum(Sequences),
    Resolution = factor(
      Resolution,
      levels = c(
        "Species",
        "Genus",
        "Family",
        "Higher rank / unresolved"
      )
    )
  )

print(Resolution_summary)

write.csv(
  Resolution_summary,
  file.path(TAB, "08_Taxonomic_resolution.csv"),
  row.names = FALSE
)

p_resolution <- ggplot(
  Resolution_summary,
  aes(x = Resolution, y = Percentage)
) +
  geom_col(fill = "steelblue") +
  geom_text(
    aes(label = paste0(round(Percentage, 1), "%")),
    vjust = -0.5
  ) +
  scale_y_continuous(limits = c(0, 110)) +
  labs(
    title = "Potential taxonomic resolution of Teleo",
    x = "Lowest unambiguous rank within the database",
    y = "Percentage of unique sequences"
  ) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

save_plot(p_resolution, "08_Taxonomic_resolution.pdf")


### 10. Save results ####

cat("\n10. Save results\n")

saveRDS(
  list(
    Database = DB,
    Summary = Summary,
    Family_summary = Family_summary,
    Species_summary = Species_summary,
    Sequence_summary = Sequence_summary,
    Resolution_summary = Resolution_summary
  ),
  file.path(OUT, "ExploreDB.rds")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT, "SessionInfo.txt")
)

cat("\nExploration completed successfully.\n")
cat("Results directory:", OUT, "\n")
