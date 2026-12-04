#!/bin/bash
#SBATCH --job-name=Preprocessing_cutadapt_PAP
#SBATCH --mem=8G
#SBATCH --cpus-per-task=8
#SBATCH --time=08:00:00
#SBATCH --partition=normal
#SBATCH --output=/beegfs/home/adrouet/RHONECO/MB_PAP_LTS_MultiTaxa/Script/2.Traitement_de_données/1_Preprocessing/Log_Preprocessing_E1Tags_E2Primers.out
#SBATCH --error=/beegfs/home/adrouet/RHONECO/MB_PAP_LTS_MultiTaxa/Script/2.Traitement_de_données/1_Preprocessing/Log_Preprocessing_E1Tags_E2Primers.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=arthur.drouet@inrae.fr

# Arrêt sur erreur ; les motifs de fichiers sans correspondance donnent un tableau vide.
set -euo pipefail
shopt -s nullglob

#### PRETRAITEMENT PIPELINE ####
# Date :   11/2026
# Lieu :   Lyon, France
# Projet : Pièges à sédiments — métabarcoding
# Caractérisation de la diversité multitaxonomique (diatomées, insectes, poissons)
# dans les sédiments capturés par des pièges à sédiments dans le Rhône.

# Auteur : Arthur DROUET
# Équipe : Johan PANSU (LEHNA, CNRS), Arthur DROUET (RIVERLY, INRAE), David EME (RIVERLY, INRAE), Maxime LOGEZ (RIVERLY, INRAE), Mathieu TOCABEN (LEHNA, CNRS)
# Titre :  Preprocess Script

# Objectif :
# Démultiplexer les taxons RH par amorces, puis les réplicats par tags.
# Retirer tags et amorces, compter les reads, puis contrôler la qualité.
# Paramètres fixés après le diagnostic : E2 amorces, E1 tags, sans indels.
# Entrées : FASTQ Illumina paired-end 2 × 175 nt, tags 5' de 8 nt.
# Sorties : FASTQ par échantillon/taxon/réplicat, bilans TSV et rapports QC.
# Limites : les motifs de longueur atypique ne sont pas explicitement mesurés ;
# le retrait des amorces ancrées valide leur position après retrait du tag.
# NoTag regroupe les couples non autorisés, avec tags éventuellement déjà retirés.

# Steps of Preprocessing :
# 1. Paths and working directory
# 2. Select Primer & Tag
# 3. Demultiplexing
# 4. RemovePrimer
# 5. Number of reads
# 6. FastQC
# 7. MultiQC

#####################################
###### CutAdapt version : 3.5  ######
###### FastQC version : 0.11.9 ######
###### MultiQC version : 1.33  ######
#####################################

### 1. Paths and working directory ####
echo "- [STEP 1] : Paths and working directory -"

WORKDIR="/beegfs/home/adrouet/RHONECO/MB_PAP_LTS_MultiTaxa"
DATA="Raw_Data" # Raw_Data ou Raw_miniData

PRIMER_ERRORS=2
TAG_ERRORS=1

THREADS=8
DEMUX_THREADS=1

RUN_QUALITY_CHECK="YES" # YES ou NO

INDIR="$WORKDIR/Data/$DATA"
OUTDIR="$WORKDIR/Results/2.Traitement_de_données/$DATA/1_Preprocessing_E1Tags_E2Primers_A"
TAXDIR="$OUTDIR/TaxaDemultiplexing"
DEMULTDIR="$OUTDIR/Demultiplexing"
RMPRIMERDIR="$OUTDIR/RemovePrimer"
COUNTDIR="$OUTDIR/NumberReads"
LOGDIR="$OUTDIR/logs"

ENVDIR="/beegfs/home/adrouet/Env"
CUTADAPT_SIF="$ENVDIR/cutadapt_3.5.sif"
FASTQC_SIF="$ENVDIR/fastqc_0.11.9.sif"
MULTIQC_SIF="$ENVDIR/multiqc_v1.33.sif"

R1_FILES=("$INDIR"/*_R1_001.fastq.gz)
(( ${#R1_FILES[@]} > 0 )) || { echo "Aucun FASTQ : $INDIR" >&2; exit 1; }
[[ ! -e "$OUTDIR" ]] || { echo "Dossier deja existant : $OUTDIR" >&2; exit 1; }
# Vérifier les logiciels avant de créer le dossier de résultats.
command -v apptainer >/dev/null || { echo "Apptainer introuvable" >&2; exit 1; }
[[ -f "$CUTADAPT_SIF" ]] || { echo "Conteneur absent : $CUTADAPT_SIF" >&2; exit 1; }
if [[ "$RUN_QUALITY_CHECK" == YES ]]; then
    [[ -f "$FASTQC_SIF" && -f "$MULTIQC_SIF" ]] || { echo "Conteneur QC absent" >&2; exit 1; }
elif [[ "$RUN_QUALITY_CHECK" != NO ]]; then
    echo "RUN_QUALITY_CHECK doit être YES ou NO" >&2; exit 1
fi
mkdir -p "$TAXDIR" "$DEMULTDIR" "$RMPRIMERDIR" "$COUNTDIR" "$LOGDIR"

# Exécution de Cutadapt dans le conteneur versionné, avec montage du projet.
cutadapt() {
    apptainer exec --bind "$WORKDIR:$WORKDIR" "$CUTADAPT_SIF" cutadapt "$@"
}

# Compter les reads dans un FASTQ gzip (4 lignes par read).
# Un gzip valide sans reads contient tout de même un en-tête gzip.
count_pairs_gz () {
    if [[ ! -s "$1" ]]; then
        echo "FASTQ absent ou vide physiquement : $1" >&2
        return 1
    fi
    zcat "$1" | awk 'END {if (NR % 4 != 0) exit 1; print NR/4}'
}


### Function : sample_name_from_r1 ####
sample_name_from_r1() {
    local R1="$1"
    local BN
    BN="$(basename "$R1")"
    if [[ "$BN" =~ ^(.+)_S[0-9]+_L[0-9]+_R1_001\.fastq\.gz$ ]]; then
        echo "${BASH_REMATCH[1]}"
    else
        echo "ERROR : format de fichier R1 non reconnu : $BN" >&2
        return 1
    fi
}


### 2. Primer & Tags ####
echo "- [STEP 2] : Select Primer & Tag -"

# Les tags sont les séquences observées dans les reads, pas leurs reverse complements.
# Numéros 1/2/3 = réplicats PCR A/B/C. Les lettres IUPAC des amorces
# dégénérées sont interprétées par Cutadapt (R, Y, K...).
# Diatomees
FORWARD_PRIMER_DIA="ATTCCAGCTCCAATAGCGTA"
REVERSE_PRIMER_DIA="CTTTRAACRCKCTRATTTYTTCAC"
TAG_DIA_1_R1="GTCTCGTC"
TAG_DIA_1_R2="GTCTCGTC"
TAG_DIA_2_R1="GAACGACC"
TAG_DIA_2_R2="GAACGACC"
TAG_DIA_3_R1="CTACTTAC"
TAG_DIA_3_R2="CTACTTAC"

# Insectes
FORWARD_PRIMER_INSE="RGACGAGAAGACCCTATARA"
REVERSE_PRIMER_INSE="ACGCTGTTATCCCTAARGTA"
TAG_INSE_1_R1="AAGGACAC"
TAG_INSE_1_R2="AAGGACAC"
TAG_INSE_2_R1="GATCGCAT"
TAG_INSE_2_R2="GATCGCAT"
TAG_INSE_3_R1="CCAGTAGC"
TAG_INSE_3_R2="CCAGTAGC"

# Poissons : A asymetrique, B et C symetriques
FORWARD_PRIMER_FISH="ACACCGCCCGTCACTCT"
REVERSE_PRIMER_FISH="CTTCCGGTACACTTACCATG"
TAG_FISH_1_R1="TCGTTCAC"
TAG_FISH_1_R2="TTCGTGCT"
TAG_FISH_2_R1="TCGTTCAC"
TAG_FISH_2_R2="TCGTTCAC"
TAG_FISH_3_R1="TTCGTGCT"
TAG_FISH_3_R2="TTCGTGCT"

### 3. Demultiplexing ####
echo "- [STEP 3] : Demultiplexing -"

# Traitement par échantillon Illumina paired-end.
for R1 in "${R1_FILES[@]}"; do
    SAMPLE="$(sample_name_from_r1 "$R1")"
    R2="${R1%_R1_001.fastq.gz}_R2_001.fastq.gz"
    [[ -f "$R2" ]] || { echo "R2 absent : $R2" >&2; exit 1; }
    # Refuser les doublons de noms (p. ex. plusieurs lanes non fusionnées).
    mkdir "$TAXDIR/$SAMPLE"
    echo "Demultiplexing : $SAMPLE"

    # 3.1. Demultiplexage taxonomique : uniquement RH
    # -a/-A : recherche des amorces dans R1/R2 comme adaptateurs 3'.
    # --action=none : ne retirer aucune base, garder tags et amorces intacts.
    # E2 : au plus deux substitutions par amorce, sans indels.
    # min_overlap = longueur complète de chaque amorce (pas de match partiel).
    # {name1}/{name2} : noms des adaptateurs détectés dans R1/R2.
    # Les couples discordants et unknown sont conservés pour le comptage.
    if [[ "$SAMPLE" == RH* ]]; then
        cutadapt -j "$DEMUX_THREADS" -e "$PRIMER_ERRORS" --no-indels --action=none \
            -a "DIA=${FORWARD_PRIMER_DIA};min_overlap=${#FORWARD_PRIMER_DIA}" \
            -A "DIA=${REVERSE_PRIMER_DIA};min_overlap=${#REVERSE_PRIMER_DIA}" \
            -a "INSE=${FORWARD_PRIMER_INSE};min_overlap=${#FORWARD_PRIMER_INSE}" \
            -A "INSE=${REVERSE_PRIMER_INSE};min_overlap=${#REVERSE_PRIMER_INSE}" \
            -a "FISH=${FORWARD_PRIMER_FISH};min_overlap=${#FORWARD_PRIMER_FISH}" \
            -A "FISH=${REVERSE_PRIMER_FISH};min_overlap=${#REVERSE_PRIMER_FISH}" \
            -o "$TAXDIR/$SAMPLE/{name1}_{name2}_R1.fastq.gz" \
            -p "$TAXDIR/$SAMPLE/{name1}_{name2}_R2.fastq.gz" \
            "$R1" "$R2" > "$LOGDIR/${SAMPLE}_Taxa.log" 2>&1
        ListeTaxon=(DIA INSE FISH)
    else
        # Hors RH : seules les diatomées sont attendues ; tri taxonomique non nécessaire.
        ListeTaxon=(DIA)
    fi

    # 3.2. Demultiplexage des replicats et retrait des tags
    # Traiter chaque taxon attendu indépendamment.
    for TAX in "${ListeTaxon[@]}"; do
        if [[ "$SAMPLE" == RH* ]]; then
            INPUT_R1="$TAXDIR/$SAMPLE/${TAX}_${TAX}_R1.fastq.gz"
            INPUT_R2="$TAXDIR/$SAMPLE/${TAX}_${TAX}_R2.fastq.gz"
            PREFIX="${SAMPLE}_${TAX}"
            REPS=(A B C)
        else
            INPUT_R1="$R1"
            INPUT_R2="$R2"
            PREFIX="$SAMPLE"
            REPS=(A B C) # C conservé pour les Dia non-RH ; présence à confirmer - more information in Diag
        fi

        # FISH : deux tags distincts sur chaque read.
        # X = TCGTTCAC ; Y = TTCGTGCT. Le couple X_Y est A,
        # X_X est B, Y_Y est C. Y_X est interdit.
        # TAG_ARGS : adaptateurs 5' ancrés ; COMBOS : couples autorisés dans l'ordre A/B/C.
        if [[ "$TAX" == FISH ]]; then
            TAG_ARGS=(-g "X=^${TAG_FISH_2_R1}" -G "X=^${TAG_FISH_2_R2}"
                      -g "Y=^${TAG_FISH_3_R1}" -G "Y=^${TAG_FISH_3_R2}")
            COMBOS=(X_Y X_X Y_Y) # A, B, C
        else
            TAG_ARGS=()
            COMBOS=()
            # Construire les options Cutadapt à partir des références du taxon.
            # Les indices de REPS (0–2) correspondent aux tags numérotés 1–3.
            for i in "${!REPS[@]}"; do
                REP="${REPS[$i]}"
                F="TAG_${TAX}_$((i+1))_R1"
                R="TAG_${TAX}_$((i+1))_R2"
                TAG_ARGS+=(-g "$REP=^${!F}" -G "$REP=^${!R}")
                COMBOS+=("${REP}_${REP}")
            done
        fi

        TAGTMP="$DEMULTDIR/${PREFIX}_TagCombinations"
        mkdir "$TAGTMP"
        # Créer des FASTQ vides si aucun read ne correspond au taxon.
        if [[ "$SAMPLE" == RH* && ! -e "$INPUT_R1" && ! -e "$INPUT_R2" ]]; then
            printf '' | gzip > "$INPUT_R1"
            printf '' | gzip > "$INPUT_R2"
        fi

        # Vérifier que les deux entrées existent (une seule absente = erreur).
        [[ -f "$INPUT_R1" && -f "$INPUT_R2" ]] || { echo "Paire manquante : $PREFIX" >&2; exit 1; }
        # Une substitution par tag, sans indels : les tags ancrés ont 8 nt.
        # Cutadapt choisit indépendamment les tags de R1 et R2 ; seuls les
        # couples autorisés sont conservés dans la boucle suivante.
        cutadapt -j "$DEMUX_THREADS" -e "$TAG_ERRORS" --no-indels \
            "${TAG_ARGS[@]}" \
            -o "$TAGTMP/{name1}_{name2}_R1.fastq.gz" \
            -p "$TAGTMP/{name1}_{name2}_R2.fastq.gz" \
            "$INPUT_R1" "$INPUT_R2" > "$LOGDIR/${PREFIX}_Demultiplexing.log" 2>&1

        # Renommer les couples autorisés selon la nomenclature des réplicats PCR.
        # Créer un gzip valide de zéro read pour les réplicats sans assignation.
        for i in "${!REPS[@]}"; do
            P1="$TAGTMP/${COMBOS[$i]}_R1.fastq.gz"
            P2="$TAGTMP/${COMBOS[$i]}_R2.fastq.gz"
            if [[ -f "$P1" && ! -f "$P2" || ! -f "$P1" && -f "$P2" ]]; then
                echo "Paire de sorties incomplète : $PREFIX/${COMBOS[$i]}" >&2
                exit 1
            fi
            for READ in R1 R2; do
                SRC="$TAGTMP/${COMBOS[$i]}_${READ}.fastq.gz"
                DST="$DEMULTDIR/${PREFIX}_${REPS[$i]}_${READ}_Demultiplexed.fastq.gz"
                if [[ -f "$SRC" ]]; then
                    mv "$SRC" "$DST"
                else
                    printf '' | gzip > "$DST"
                fi
            done
        done

        # NoTag : couples non autorisés ou non reconnus (tags parfois déjà retirés).
        # Concaténation des gzip dans le même ordre pour R1 et R2.
        for READ in R1 R2; do
            REST=("$TAGTMP"/*_"$READ".fastq.gz)
            if [[ "$SAMPLE" == RH* ]]; then
                DST="$DEMULTDIR/${PREFIX}_${READ}_NoTag.fastq.gz"
            else
                DST="$DEMULTDIR/${PREFIX}_NoTag_${READ}.fastq.gz"
            fi
            if (( ${#REST[@]} )); then
                cat "${REST[@]}" > "$DST"
            else
                printf '' | gzip > "$DST"
            fi
        done
        # Supprimer les combinaisons temporaires après regroupement.
        rm -f "$TAGTMP"/*.fastq.gz
        rmdir "$TAGTMP"
    done
done

### 4. RemovePrimer ####
echo "- [STEP 4] : Remove Primer -"

# Reverse complement des amorces FISH (read-through 2 x 175 nt).
# R1 contient potentiellement RC de l'amorce reverse en 3', et inversement pour R2.
FISH_RC_F="$(printf '%s' "$FORWARD_PRIMER_FISH" | tr ACGT TGCA | rev)"
FISH_RC_R="$(printf '%s' "$REVERSE_PRIMER_FISH" | tr ACGT TGCA | rev)"

for R1 in "$DEMULTDIR"/*_R1_Demultiplexed.fastq.gz; do
    BN="$(basename "$R1")"
    PREFIX="${BN%_R1_Demultiplexed.fastq.gz}"
    R2="${R1%_R1_Demultiplexed.fastq.gz}_R2_Demultiplexed.fastq.gz"

    # Identifier le taxon dans le suffixe du nom : _DIA_A, _INSE_B, etc.
    if [[ "$BN" == RH* ]]; then
        [[ "$PREFIX" =~ _(DIA|INSE|FISH)_[ABC]$ ]] || exit 1
        TAX="${BASH_REMATCH[1]}"
    else
        TAX=DIA
    fi

    # Sélection des amorces spécifiques au taxon par référence indirecte (${!F}).
    F="FORWARD_PRIMER_${TAX}"
    R="REVERSE_PRIMER_${TAX}"
    FORWARD_PRIMER="${!F}"
    REVERSE_PRIMER="${!R}"

    if [[ "$TAX" == FISH ]]; then
        # Linked adapter : les trois points relient deux amorces.
        # Amorce 5' ancrée obligatoire ; amorce opposée 3' facultative.
        # Le chevauchement complet est exigé pour la reconnaissance en 3'.
        PRIMER_ARGS=(-a "^${FORWARD_PRIMER}...${FISH_RC_R};optional;min_overlap=${#FISH_RC_R}"
                     -A "^${REVERSE_PRIMER}...${FISH_RC_F};optional;min_overlap=${#FISH_RC_F}")
    else
        PRIMER_ARGS=(-g "^${FORWARD_PRIMER}" -G "^${REVERSE_PRIMER}")
    fi

    # --discard-untrimmed + --pair-filter=any : rejeter la paire si une
    # des lectures n'a pas l'amorce obligatoire. Le tag a déjà été retiré.
    # Pas de filtre de longueur ici : contrôle des longueurs et de la qualité avant DADA2.
    cutadapt -j "$DEMUX_THREADS" -e "$PRIMER_ERRORS" --no-indels \
        "${PRIMER_ARGS[@]}" --discard-untrimmed --pair-filter=any \
        -o "$RMPRIMERDIR/${PREFIX}_R1_RemovePrimer.fastq.gz" \
        -p "$RMPRIMERDIR/${PREFIX}_R2_RemovePrimer.fastq.gz" \
        "$R1" "$R2" > "$LOGDIR/${PREFIX}_RemovePrimer.log" 2>&1
done

### 5. Number of reads ####
echo "- [STEP 5] : Number of reads -"

COUNTFILE="$COUNTDIR/NumberReads.tsv"
SUMMARYFILE="$COUNTDIR/Reads_Summary.tsv"

RAW_R1_FILES=("$INDIR"/*_R1_001.fastq.gz)

# Écrire une ligne TSV par étape, échantillon, taxon et réplicat.
write_read_counts() {
    local stage="$1" sample="$2" taxon="$3" replicate="$4"
    local r1="$5" r2="$6"
    local file reads_r1 reads_r2

    for file in "$r1" "$r2"; do
        if [[ ! -s "$file" ]]; then
            echo "FASTQ gzip manquant ou de taille nulle : $file" >&2
            return 1
        fi
    done

    reads_r1="$(count_pairs_gz "$r1")" || return 1
    reads_r2="$(count_pairs_gz "$r2")" || return 1

    # Vérifier que les comptages sont entiers et que R1 et R2 ont le même effectif.
    if [[ ! "$reads_r1" =~ ^[0-9]+$ || ! "$reads_r2" =~ ^[0-9]+$ ||
          "$reads_r1" != "$reads_r2" ]]; then
        printf 'Comptage invalide ou incohérent : %s (%s), %s (%s)\n' \
            "$r1" "$reads_r1" "$r2" "$reads_r2" >&2
        return 1
    fi

    printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$stage" "$sample" "$taxon" "$replicate" "$reads_r1" "$reads_r2" \
        >> "$COUNTFILE"
}

printf 'Stage\tSample\tTaxon\tReplicate\tR1_reads\tR2_reads\n' > "$COUNTFILE"

for RAW_R1 in "${RAW_R1_FILES[@]}"; do
    SAMPLE="$(sample_name_from_r1 "$RAW_R1")"
    RAW_R2="${RAW_R1%_R1_001.fastq.gz}_R2_001.fastq.gz"

    echo "Counting reads for sample : $SAMPLE"
    write_read_counts Raw "$SAMPLE" NA NA "$RAW_R1" "$RAW_R2"

    if [[ "$SAMPLE" == RH* ]]; then
        TAXA=(DIA INSE FISH)
        REPS=(A B C)
        for FILE in "$TAXDIR/$SAMPLE"/*_R1.fastq.gz; do
            COMBO="$(basename "$FILE" _R1.fastq.gz)"
            # Les couples concordants ne sont pas des rejets taxonomiques.
            case "$COMBO" in DIA_DIA|INSE_INSE|FISH_FISH) continue ;; esac
            write_read_counts TaxonRejected "$SAMPLE" "$COMBO" NA "$FILE" "${FILE%_R1.fastq.gz}_R2.fastq.gz"
        done
    else
        TAXA=(DIA)
        REPS=(A B C)
    fi

    for TAX in "${TAXA[@]}"; do
        if [[ "$SAMPLE" == RH* ]]; then
            TAX_PREFIX="${SAMPLE}_${TAX}"
            NOTAG_R1="$DEMULTDIR/${TAX_PREFIX}_R1_NoTag.fastq.gz"
            NOTAG_R2="$DEMULTDIR/${TAX_PREFIX}_R2_NoTag.fastq.gz"
        else
            TAX_PREFIX="$SAMPLE"
            NOTAG_R1="$DEMULTDIR/${SAMPLE}_NoTag_R1.fastq.gz"
            NOTAG_R2="$DEMULTDIR/${SAMPLE}_NoTag_R2.fastq.gz"
        fi

        for REP in "${REPS[@]}"; do
            PREFIX="${TAX_PREFIX}_${REP}"

            write_read_counts Demultiplexed "$SAMPLE" "$TAX" "$REP" \
                "$DEMULTDIR/${PREFIX}_R1_Demultiplexed.fastq.gz" \
                "$DEMULTDIR/${PREFIX}_R2_Demultiplexed.fastq.gz"

            write_read_counts RemovePrimer "$SAMPLE" "$TAX" "$REP" \
                "$RMPRIMERDIR/${PREFIX}_R1_RemovePrimer.fastq.gz" \
                "$RMPRIMERDIR/${PREFIX}_R2_RemovePrimer.fastq.gz"
        done

        write_read_counts NoTag "$SAMPLE" "$TAX" NA "$NOTAG_R1" "$NOTAG_R2"
    done
done

# Agrégation des effectifs R1/R2 par étape à partir du tableau NumberReads.
# PrimerRejected = différence entre Demultiplexed et RemovePrimer.
# Raw = RemovePrimer + NoTag + TaxonRejected + PrimerRejected si tout est compté.
awk -F '\t' '
    BEGIN {
        OFS = "\t"
        print "Stage", "Total_R1", "Total_R2"
    }
    NR > 1 {
        r1[$1] += $5
        r2[$1] += $6
    }
    END {
        print "Raw", r1["Raw"] + 0, r2["Raw"] + 0
        print "Demultiplexed", r1["Demultiplexed"] + 0, r2["Demultiplexed"] + 0
        print "RemovePrimer", r1["RemovePrimer"] + 0, r2["RemovePrimer"] + 0
        print "NoTag", r1["NoTag"] + 0, r2["NoTag"] + 0
        print "TaxonRejected", r1["TaxonRejected"] + 0, r2["TaxonRejected"] + 0
        print "PrimerRejected", r1["Demultiplexed"]-r1["RemovePrimer"], r2["Demultiplexed"]-r2["RemovePrimer"]
    }
' "$COUNTFILE" > "$SUMMARYFILE"

# Vérifier le bilan global des effectifs (ne contrôle pas les identifiants).
awk -F '\t' '
    NR > 1 {n[$1]=$2; m[$1]=$3}
    END {
        if (n["PrimerRejected"] < 0 || m["PrimerRejected"] < 0 ||
            n["Raw"] != n["RemovePrimer"]+n["NoTag"]+n["TaxonRejected"]+n["PrimerRejected"] ||
            m["Raw"] != m["RemovePrimer"]+m["NoTag"]+m["TaxonRejected"]+m["PrimerRejected"]) {
            print "ERREUR : bilan des reads incohérent" > "/dev/stderr"; exit 1
        }
    }
' "$SUMMARYFILE"

# Vérifier également le bilan par échantillon, pour éviter de masquer une perte locale.
awk -F '\t' '
    NR > 1 {n[$2,$1]+=$5; samples[$2]=1}
    END {
        for (s in samples) {
            if (n[s,"Raw"] != n[s,"Demultiplexed"]+n[s,"NoTag"]+n[s,"TaxonRejected"] ||
                n[s,"RemovePrimer"] > n[s,"Demultiplexed"]) {
                print "ERREUR : bilan incohérent pour " s > "/dev/stderr"; bad=1
            }
        }
        exit bad
    }
' "$COUNTFILE"

echo "Nombre de reads par échantillon : $COUNTFILE"
cat "$COUNTFILE"

echo "Totaux par étape : $SUMMARYFILE"
cat "$SUMMARYFILE"

### 6. FastQC ####
if [[ "$RUN_QUALITY_CHECK" == YES ]]; then
    echo "- [STEP 6] : FastQC -"
    mkdir -p "$OUTDIR/FastQC" "$OUTDIR/MultiQC"
    # Un rapport par FASTQ final, R1 et R2 séparément.
    for FILE in "$RMPRIMERDIR"/*.fastq.gz; do
        # FastQC ne peut pas analyser un fichier contenant zéro read.
        READ_COUNT="$(count_pairs_gz "$FILE")"
        [[ "$READ_COUNT" != 0 ]] || continue
        # Le bind /work évite les problèmes de chemins accentués dans le conteneur.
        apptainer exec --bind "$OUTDIR:/work" "$FASTQC_SIF" \
            fastqc -t "$THREADS" -o /work/FastQC "/work/RemovePrimer/$(basename "$FILE")" \
            >> "$LOGDIR/FastQC.log" 2>&1
    done

    ### 7. MultiQC ####
    echo "- [STEP 7] : MultiQC -"
    # MultiQC rassemble les rapports FastQC dans un seul rapport HTML.
    # Ne lancer MultiQC que si au moins un rapport existe.
    REPORTS=("$OUTDIR/FastQC"/*_fastqc.zip)
    if (( ${#REPORTS[@]} )); then
        apptainer exec --bind "$OUTDIR:/work" "$MULTIQC_SIF" \
            multiqc /work/FastQC -o /work/MultiQC > "$LOGDIR/MultiQC.log" 2>&1
    fi
fi

echo "Preprocessing termine : $OUTDIR"
