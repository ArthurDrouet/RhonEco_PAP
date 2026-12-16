#!/bin/bash

#### Taxonomic assignment - Top 5 Best Hits ####
# Project: RHONECO - PAP
# Marker: FISH - Teleo (12S)
# Database: INBO Valentini Teleo
# Author: Arthur Drouet

set -euo pipefail

### 1. Paths ####
# Project root
WORKDIR="/mnt/c/Users/adrouet/Documents/RhonEco/MB_PAP_LTS_MultiTaxa"
cd "$WORKDIR"

# ASV sequences
ASV="$WORKDIR/Results/2.Traitement_de_données/Raw_Data/2_ProcessingASV/A_E1Tags_E2Primers/Output/ASV_NoChim_RH_FISH.fasta"

# Reference database
DB="$WORKDIR/Data/TaxoRef_Data/Fish/INBO_Valentini_teleo/all_seqs_INBO_Valentini_teleo_amplified.fasta"

# Output directory
OUT="$WORKDIR/Results/2.Traitement_de_données/Raw_Data/3_TaxonomicAssignment/A_E1Tags_E2Primers/FISH/INBO_Valentini_teleo"

mkdir -p "$OUT"

### 2. VSEARCH alignment ####

vsearch \
    --usearch_global "$ASV" \
    --db "$DB" \
    --id 0.80 \
    --iddef 1 \
    --query_cov 1.0 \
    --target_cov 1.0 \
    --strand both \
    --maxaccepts 0 \
    --maxrejects 0 \
    --minwordmatches 0 \
    --minseqlength 1 \
    --qmask none \
    --dbmask none \
    --notrunclabels \
    --threads 8 \
    --userout "$OUT/AllHits.tsv" \
    --userfields query+target+id+qcov+tcov+alnlen+mism+gaps \
    --log "$OUT/Vsearch.log"

### 3. Extract the five best hits per ASV ####

{
    printf "ASV\tHit_rank\tReference\tIdentity_pct\tQuery_cov\tTarget_cov\tAlignment_length\tMismatches\tGaps\n"

    sort -t $'\t' -k1,1 -k3,3nr -k7,7n -k8,8n -k2,2 \
        "$OUT/AllHits.tsv" |
    awk -F '\t' 'BEGIN {OFS="\t"} {
        if (++count[$1] <= 5)
            print $1,count[$1],$2,$3,$4,$5,$6,$7,$8
    }'

} > "$OUT/Top5_Hits.tsv"

echo "Taxonomic search completed."
