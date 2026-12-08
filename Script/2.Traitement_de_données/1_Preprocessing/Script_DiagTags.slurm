#!/bin/bash
#SBATCH --job-name=DiagTags_PAP
#SBATCH --partition=normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=/beegfs/home/adrouet/RHONECO/MB_PAP_LTS_MultiTaxa/Script/2.Traitement_de_données/1_Preprocessing/Log_DiagTags.out
#SBATCH --error=/beegfs/home/adrouet/RHONECO/MB_PAP_LTS_MultiTaxa/Script/2.Traitement_de_données/1_Preprocessing/Log_DiagTags.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=arthur.drouet@inrae.fr

set -euo pipefail
shopt -s nullglob

##########################################################
#### DIAGNOSTIC DES TAGS ET MOTIFS EN AMONT DES AMORCES ####
##########################################################

# Date : 11/2026
# Lieu : Lyon, France
# Projet : RhonEco - MB_PAP_LTS_MultiTaxa
# Auteur : Arthur DROUET

# Objectifs :
# - Demultiplexer les reads par couple d'amorces.
# - Extraire les motifs presents en amont des amorces.
# - Identifier les motifs uniques et leurs frequences.
# - Identifier les couples de tags dominants par taxon.
# - Evaluer la distribution des longueurs des tags.

# Steps :
# 1. SLURM configuration
# 2. Paths and working directory
# 3. Environment, primers and parameters
# 4. Taxonomic demultiplexing
# 5. Tag extraction
# 6. Tag frequencies

####################################
###### Cutadapt version : 3.5 ######
####################################

### 2. Paths and working directory ####

echo "- [STEP 2] : Paths and working directory -"

WORKDIR="/beegfs/home/adrouet/RHONECO/MB_PAP_LTS_MultiTaxa"

# Choix du jeu de donnees
DATA="${DATA:-Raw_Data}"
# Options : Raw_Data, Raw_miniData

# Input directory
INDIR="$WORKDIR/Data/$DATA"

# Output directory
OUTDIR="$WORKDIR/Results/2.Traitement_de_données/$DATA/1_Preprocessing/DiagTags_E2"

# Results directories
DEMULTDIR="$OUTDIR/1_TaxaDemultiplexing"
TAGDIR="$OUTDIR/2_TagExtraction"
STATDIR="$OUTDIR/3_TagFrequencies"
LOGDIR="$OUTDIR/Logs"

# Environment directory
ENVDIR="/beegfs/home/adrouet/Env"

echo "Data selectionnee : $INDIR"
echo "Chemin d'ecriture : $OUTDIR"

# Verification du dossier d'entree
[[ -d "$INDIR" ]] || {
    echo "ERREUR : dossier absent : $INDIR" >&2
    exit 1
}

mkdir -p "$OUTDIR"

# Protection contre l'ecrasement des resultats
[[ -z "$(ls -A "$OUTDIR")" ]] || {
    echo "ERREUR : dossier de sortie non vide : $OUTDIR" >&2
    exit 1
}

# Creation des dossiers
mkdir -p \
    "$DEMULTDIR" \
    "$TAGDIR" \
    "$STATDIR" \
    "$LOGDIR"

### 3. Environment, primers and parameters ####

echo "- [STEP 3] : Environment, primers and parameters -"

# Software environment
CUTADAPT_SIF="$ENVDIR/cutadapt_3.5.sif"

PYTHON="${PYTHON:-python3}"

# Cutadapt parameters
THREADS="${SLURM_CPUS_PER_TASK:-8}"
ERRORS=2

# Verification des logiciels
command -v apptainer >/dev/null || {
    echo "ERREUR : Apptainer introuvable" >&2
    exit 1
}

command -v "$PYTHON" >/dev/null || {
    echo "ERREUR : Python introuvable" >&2
    exit 1
}

[[ -f "$CUTADAPT_SIF" ]] || {
    echo "ERREUR : Conteneur absent : $CUTADAPT_SIF" >&2
    exit 1
}

# Fonction Cutadapt
cutadapt() {
    apptainer exec \
        --bind /beegfs:/beegfs \
        "$CUTADAPT_SIF" cutadapt "$@"
}

cutadapt --version > "$LOGDIR/Cutadapt_version.txt"

### Primers ####

# Diatomees
DIAT_F="ATTCCAGCTCCAATAGCGTA"
DIAT_R="CTTTRAACRCKCTRATTTYTTCAC"

# Insectes
INSE_F="RGACGAGAAGACCCTATARA"
INSE_R="ACGCTGTTATCCCTAARGTA"

# Poissons
FISH_F="ACACCGCCCGTCACTCT"
FISH_R="CTTCCGGTACACTTACCATG"

# Taxons
TAXA=(DIAT INSE FISH)

# Parametres communs Cutadapt
COMMON=(
    -j "$THREADS"
    -e "$ERRORS"
    --no-indels
    -Z
)

echo "Threads : $THREADS"
echo "Maximum primer errors : $ERRORS"
echo "Taxa : ${TAXA[*]}"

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

### Detection des fichiers FASTQ ####

mapfile -d '' -t R1_FILES < <(
    find "$INDIR" -type f -name '*_R1_001.fastq.gz' -print0
)

if (( ${#R1_FILES[@]} == 0 )); then

    echo "ERREUR : aucun fichier FASTQ R1 trouve" >&2
    exit 1

fi

echo "Nombre de fichiers R1 : ${#R1_FILES[@]}"

### 4. Taxonomic demultiplexing ####

echo "- [STEP 4] : Taxonomic demultiplexing -"

# Manifest des echantillons monotaxonomiques
MONOTAXA="$OUTDIR/Monotaxa_samples.tsv"

printf "Sample\tR1\tR2\n" > "$MONOTAXA"

for R1 in "${R1_FILES[@]}"; do

    SAMPLE="$(sample_name_from_r1 "$R1")"
    R2="${R1%_R1_001.fastq.gz}_R2_001.fastq.gz"

    [[ -f "$R2" ]] || {
        echo "ERREUR : R2 absent : $R2" >&2
        exit 1
    }

    echo "------------------------------------------"
    echo "Sample : $SAMPLE"

    [[ ! -e "$DEMULTDIR/$SAMPLE" ]] || {
        echo "ERREUR : echantillon duplique : $SAMPLE" >&2
        exit 1
    }

    mkdir -p "$DEMULTDIR/$SAMPLE" "$LOGDIR/$SAMPLE"

    if [[ "$SAMPLE" == RH* ]]; then

        ##################################################
        # RH : ECHANTILLONS MULTITAXONOMIQUES
        ##################################################

        echo "Type : MultiTaxa"
        echo "Demultiplexing DIAT / INSE / FISH"

        cutadapt "${COMMON[@]}" \
            --action=none \
            -a "DIAT=${DIAT_F};min_overlap=${#DIAT_F}" \
            -A "DIAT=${DIAT_R};min_overlap=${#DIAT_R}" \
            -a "INSE=${INSE_F};min_overlap=${#INSE_F}" \
            -A "INSE=${INSE_R};min_overlap=${#INSE_R}" \
            -a "FISH=${FISH_F};min_overlap=${#FISH_F}" \
            -A "FISH=${FISH_R};min_overlap=${#FISH_R}" \
            -o "$DEMULTDIR/$SAMPLE/{name1}_{name2}_R1.fastq.gz" \
            -p "$DEMULTDIR/$SAMPLE/{name1}_{name2}_R2.fastq.gz" \
            "$R1" "$R2" \
            > "$LOGDIR/$SAMPLE/Demultiplexing.log" 2>&1

    else

        ##################################################
        # AUTRES : ECHANTILLONS MONOTAXONOMIQUES
        ##################################################

        echo "Type : MonoTaxa - DIAT"
        echo "Demultiplexing non necessaire"

        printf "%s\t%s\t%s\n" \
            "$SAMPLE" "$R1" "$R2" >> "$MONOTAXA"

        # Liens symboliques vers les FASTQ bruts
        ln -s "$R1" "$DEMULTDIR/$SAMPLE/DIAT_Input_R1.fastq.gz"
        ln -s "$R2" "$DEMULTDIR/$SAMPLE/DIAT_Input_R2.fastq.gz"

    fi

done

### 5. Tag extraction ####

echo "- [STEP 5] : Tag extraction -"

for SAMPLE_DIR in "$DEMULTDIR"/*/; do

    SAMPLE="$(basename "$SAMPLE_DIR")"

    mkdir -p "$TAGDIR/$SAMPLE"

    echo "------------------------------------------"
    echo "Tag extraction : $SAMPLE"

    # Selection des taxons selon le type d'echantillon
    if [[ "$SAMPLE" == RH* ]]; then

        SAMPLE_TAXA=(DIAT INSE FISH)

    else

        SAMPLE_TAXA=(DIAT)

    fi

    for TAXON in "${SAMPLE_TAXA[@]}"; do

        # Selection dynamique des amorces
        FVAR="${TAXON}_F"
        RVAR="${TAXON}_R"

        PRIMER_F="${!FVAR}"
        PRIMER_R="${!RVAR}"

        # Selection des fichiers FASTQ
        if [[ "$SAMPLE" == RH* ]]; then

            R1="$DEMULTDIR/$SAMPLE/${TAXON}_${TAXON}_R1.fastq.gz"
            R2="$DEMULTDIR/$SAMPLE/${TAXON}_${TAXON}_R2.fastq.gz"

        else

            R1="$DEMULTDIR/$SAMPLE/DIAT_Input_R1.fastq.gz"
            R2="$DEMULTDIR/$SAMPLE/DIAT_Input_R2.fastq.gz"

        fi

        # Ignorer les taxons absents
        if [[ ! -f "$R1" && ! -f "$R2" ]]; then

            echo "$SAMPLE - $TAXON : aucun read"
            continue

        fi

        [[ -f "$R1" && -f "$R2" ]] || {
            echo "ERREUR : paire incomplete : $SAMPLE/$TAXON" >&2
            exit 1
        }

        echo "Extraction : $SAMPLE - $TAXON"

        cutadapt "${COMMON[@]}" \
            --action=trim \
            -a "${PRIMER_F};min_overlap=${#PRIMER_F}" \
            -A "${PRIMER_R};min_overlap=${#PRIMER_R}" \
            --discard-untrimmed \
            --pair-filter=any \
            -o "$TAGDIR/$SAMPLE/${TAXON}_R1.fastq.gz" \
            -p "$TAGDIR/$SAMPLE/${TAXON}_R2.fastq.gz" \
            "$R1" "$R2" \
            > "$LOGDIR/$SAMPLE/${TAXON}_TagExtraction.log" 2>&1

    done

done

### 6. Tag frequencies ####

echo "- [STEP 6] : Tag frequencies -"

"$PYTHON" - "$DEMULTDIR" "$TAGDIR" "$STATDIR" <<'PY'

import csv
import gzip
import sys

from pathlib import Path
from collections import Counter, defaultdict
from itertools import zip_longest

# ========================================================
# 1. Parameters
# ========================================================

DEMUX, TAGS, STATS = map(Path, sys.argv[1:])

TAXA = ("DIAT", "INSE", "FISH")

CATEGORIES = (*TAXA, "unknown")

# ========================================================
# 2. Functions
# ========================================================

def fastq(path):

    with gzip.open(path, "rt", encoding="ascii") as f:

        while True:

            header = f.readline()

            if not header:
                break

            sequence = f.readline()
            separator = f.readline()
            quality = f.readline()

            if (
                not header.startswith("@")
                or not separator.startswith("+")
                or not sequence
                or not quality
            ):
                raise ValueError(f"FASTQ invalide : {path}")

            sequence = sequence.rstrip("\r\n").upper()
            quality = quality.rstrip("\r\n")

            if len(sequence) != len(quality):
                raise ValueError(f"Qualite invalide : {path}")

            identifier = header.split()[0]

            if identifier.endswith(("/1", "/2")):
                identifier = identifier[:-2]

            yield identifier, sequence


def pairs(p1, p2):

    if not p1.exists() and not p2.exists():
        return

    if not p1.exists() or not p2.exists():
        raise ValueError(f"Paire incomplete : {p1}, {p2}")

    for r1, r2 in zip_longest(fastq(p1), fastq(p2)):

        if r1 is None or r2 is None:
            raise ValueError(f"Paires incompletes : {p1}, {p2}")

        if r1[0] != r2[0]:
            raise ValueError(f"Paires desynchronisees : {p1}, {p2}")

        yield r1[1], r2[1]


def frequency(count, total):

    if total == 0:
        return 0

    return round(100 * count / total, 6)


def display(sequence):

    return sequence if sequence else "<EMPTY>"


def create_tsv(filename, header):

    handle = (STATS / filename).open(
        "w",
        newline="",
        encoding="utf-8"
    )

    writer = csv.writer(
        handle,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow(header)

    return handle, writer


# ========================================================
# 3. Output files
# ========================================================

headers = {

    "TagFrequencies_R1.tsv": [
        "Scope",
        "Sample",
        "Sample_type",
        "Taxon",
        "Tag",
        "Length",
        "Count",
        "Frequency_pct"
    ],

    "TagFrequencies_R2.tsv": [
        "Scope",
        "Sample",
        "Sample_type",
        "Taxon",
        "Tag",
        "Length",
        "Count",
        "Frequency_pct"
    ],

    "TagPairFrequencies.tsv": [
        "Scope",
        "Sample",
        "Sample_type",
        "Taxon",
        "Tag_R1",
        "Tag_R2",
        "Length_R1",
        "Length_R2",
        "Count",
        "Frequency_pct"
    ],

    "TagLengthDistribution.tsv": [
        "Scope",
        "Sample",
        "Sample_type",
        "Taxon",
        "Length_R1",
        "Length_R2",
        "Count",
        "Frequency_pct"
    ],

    "Summary.tsv": [
        "Scope",
        "Sample",
        "Sample_type",
        "Taxon",
        "Input_pairs",
        "Extracted_pairs",
        "Lost_pairs",
        "Extraction_pct",
        "Unique_R1",
        "Unique_R2",
        "Unique_pairs",
        "Both_8nt_pairs",
        "Both_8nt_pct"
    ],

    "TaxaAssignments.tsv": [
        "Sample",
        "Sample_type",
        "Taxon_R1",
        "Taxon_R2",
        "Pairs",
        "Frequency_pct"
    ]
}

files = {

    filename: create_tsv(filename, header)

    for filename, header in headers.items()
}

writers = {

    filename: value[1]

    for filename, value in files.items()
}

# Global counters by taxon
pooled = defaultdict(Counter)
pooled_input = Counter()

# Global counters by sample type and taxon
pooled_type = defaultdict(Counter)
pooled_type_input = Counter()


# ========================================================
# 4. Frequency calculation
# ========================================================

def report(scope, sample, sample_type, taxon, counts, input_n):

    total = sum(counts.values())

    if total > input_n:
        raise ValueError(
            f"Nombre de tags incoherent : {sample}/{taxon}"
        )

    tags_r1 = Counter()
    tags_r2 = Counter()

    lengths = Counter()

    # Individual tags and lengths
    for (tag1, tag2), n in counts.items():

        tags_r1[tag1] += n
        tags_r2[tag2] += n

        lengths[len(tag1), len(tag2)] += n

    # Individual tag frequencies
    for filename, counter in [

        ("TagFrequencies_R1.tsv", tags_r1),
        ("TagFrequencies_R2.tsv", tags_r2)

    ]:

        for tag, n in sorted(
            counter.items(),
            key=lambda item: (-item[1], item[0])
        ):

            writers[filename].writerow([

                scope,
                sample,
                sample_type,
                taxon,
                display(tag),
                len(tag),
                n,
                frequency(n, total)

            ])

    # Paired tag frequencies
    for (tag1, tag2), n in sorted(
        counts.items(),
        key=lambda item: (-item[1], item[0])
    ):

        writers["TagPairFrequencies.tsv"].writerow([

            scope,
            sample,
            sample_type,
            taxon,
            display(tag1),
            display(tag2),
            len(tag1),
            len(tag2),
            n,
            frequency(n, total)

        ])

    # Tag length distribution
    for (l1, l2), n in sorted(lengths.items()):

        writers["TagLengthDistribution.tsv"].writerow([

            scope,
            sample,
            sample_type,
            taxon,
            l1,
            l2,
            n,
            frequency(n, total)

        ])

    # Summary
    writers["Summary.tsv"].writerow([

        scope,
        sample,
        sample_type,
        taxon,
        input_n,
        total,
        input_n - total,
        frequency(total, input_n),
        len(tags_r1),
        len(tags_r2),
        len(counts),
        lengths[8, 8],
        frequency(lengths[8, 8], total)

    ])


# ========================================================
# 5. Processing by sample
# ========================================================

try:

    for sample_dir in sorted(DEMUX.iterdir()):

        if not sample_dir.is_dir():
            continue

        sample = sample_dir.name

        print(
            f"Counting tags : {sample}",
            flush=True
        )

        # =================================================
        # 5.1. RH samples : MultiTaxa
        # =================================================

        if sample.startswith("RH"):

            sample_type = "MultiTaxa"

            assignment = Counter()

            # Taxonomic assignment matrix
            for taxon1 in CATEGORIES:

                for taxon2 in CATEGORIES:

                    stem = f"{taxon1}_{taxon2}"

                    r1 = sample_dir / f"{stem}_R1.fastq.gz"
                    r2 = sample_dir / f"{stem}_R2.fastq.gz"

                    assignment[taxon1, taxon2] = sum(
                        1 for _ in pairs(r1, r2)
                    )

            total_sample = sum(assignment.values())

            # Write taxonomic assignments
            for (taxon1, taxon2), n in assignment.items():

                writers["TaxaAssignments.tsv"].writerow([

                    sample,
                    sample_type,
                    taxon1,
                    taxon2,
                    n,
                    frequency(n, total_sample)

                ])

            # Tag frequencies for DIAT, INSE and FISH
            for taxon in TAXA:

                r1 = TAGS / sample / f"{taxon}_R1.fastq.gz"
                r2 = TAGS / sample / f"{taxon}_R2.fastq.gz"

                counts = Counter(pairs(r1, r2))

                input_n = assignment[taxon, taxon]

                report(
                    "Sample",
                    sample,
                    sample_type,
                    taxon,
                    counts,
                    input_n
                )

                # Global counters by taxon
                pooled[taxon].update(counts)
                pooled_input[taxon] += input_n

                # Global counters by sample type
                pooled_type[sample_type, taxon].update(counts)
                pooled_type_input[sample_type, taxon] += input_n

        # =================================================
        # 5.2. Other samples : MonoTaxa (DIAT only)
        # =================================================

        else:

            sample_type = "MonoTaxa"

            taxon = "DIAT"

            # Raw FASTQ (symbolic links)
            raw_r1 = sample_dir / "DIAT_Input_R1.fastq.gz"
            raw_r2 = sample_dir / "DIAT_Input_R2.fastq.gz"

            if not raw_r1.exists() or not raw_r2.exists():

                raise ValueError(
                    f"FASTQ bruts absents : {sample}"
                )

            # Number of raw read pairs
            input_n = sum(
                1 for _ in pairs(raw_r1, raw_r2)
            )

            # Extracted tags
            r1 = TAGS / sample / "DIAT_R1.fastq.gz"
            r2 = TAGS / sample / "DIAT_R2.fastq.gz"

            if not r1.exists() or not r2.exists():

                raise ValueError(
                    f"FASTQ tags absents : {sample}/DIAT"
                )

            counts = Counter(pairs(r1, r2))

            report(
                "Sample",
                sample,
                sample_type,
                taxon,
                counts,
                input_n
            )

            # Global counters by taxon
            pooled[taxon].update(counts)
            pooled_input[taxon] += input_n

            # Global counters by sample type
            pooled_type[sample_type, taxon].update(counts)
            pooled_type_input[sample_type, taxon] += input_n

            # No taxonomic assignment matrix:
            # MonoTaxa samples are not demultiplexed.

    # ====================================================
    # 6. Global frequencies by taxon
    # ====================================================

    for taxon in TAXA:

        report(
            "Global",
            "ALL",
            "ALL",
            taxon,
            pooled[taxon],
            pooled_input[taxon]
        )

    # ====================================================
    # 7. Global frequencies by sample type and taxon
    # ====================================================

    for sample_type, taxon in sorted(pooled_type):

        report(
            "Global_by_type",
            "ALL",
            sample_type,
            taxon,
            pooled_type[sample_type, taxon],
            pooled_type_input[sample_type, taxon]
        )

finally:

    for handle, _ in files.values():

        handle.close()

PY

### 7. Top 5 Tag Motifs ####

echo "- [STEP 7] : Top 5 Tag Motifs -"

TOPDIR="$STATDIR/Top5"

mkdir -p "$TOPDIR"

# Groupes a analyser
GROUPS_TAGS=(
    "MultiTaxa:DIAT"
    "MultiTaxa:INSE"
    "MultiTaxa:FISH"
    "MonoTaxa:DIAT"
)

# ========================================================
# 7.1. Top 5 couples de tags par groupe
# ========================================================

{
    head -n 1 "$STATDIR/TagPairFrequencies.tsv"

    for GROUP in "${GROUPS_TAGS[@]}"; do

        TYPE="${GROUP%:*}"
        TAXON="${GROUP#*:}"

        awk -F '\t' \
            -v type="$TYPE" \
            -v taxon="$TAXON" \
            '$1=="Global_by_type" && $3==type && $4==taxon' \
            "$STATDIR/TagPairFrequencies.tsv" \
            | sort -t $'\t' -k9,9nr \
            | sed -n '1,5p'

    done

} > "$TOPDIR/Top5_TagPairs.tsv"


# ========================================================
# 7.2. Top 5 motifs individuels R1 et R2 par groupe
# ========================================================

for READ in R1 R2; do

    {
        head -n 1 "$STATDIR/TagFrequencies_${READ}.tsv"

        for GROUP in "${GROUPS_TAGS[@]}"; do

            TYPE="${GROUP%:*}"
            TAXON="${GROUP#*:}"

            awk -F '\t' \
                -v type="$TYPE" \
                -v taxon="$TAXON" \
                '$1=="Global_by_type" && $3==type && $4==taxon' \
                "$STATDIR/TagFrequencies_${READ}.tsv" \
                | sort -t $'\t' -k7,7nr \
                | sed -n '1,5p'

        done

    } > "$TOPDIR/Top5_Tags_${READ}.tsv"

done

echo "Top 5 motifs : $TOPDIR"

### 8. Tag demultiplexing simulation ####

echo "- [STEP 8] : Tag demultiplexing simulation -"

SIMDIR="$STATDIR/TagSimulation"

mkdir -p "$SIMDIR"

"$PYTHON" - "$STATDIR" "$SIMDIR" <<'PY'

import csv
import sys

from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations

# ========================================================
# 1. Parameters
# ========================================================

STATDIR, SIMDIR = map(Path, sys.argv[1:])

INPUT = STATDIR / "TagPairFrequencies.tsv"

ERROR_LEVELS = (0, 1, 2)

TAG_LENGTH = 8

# ========================================================
# 2. Reference tags
# ========================================================

REFERENCES = {

    ("MultiTaxa", "DIAT"): {

        "A": ("GTCTCGTC", "GTCTCGTC"),
        "B": ("GAACGACC", "GAACGACC"),
        "C": ("CTACTTAC", "CTACTTAC")

    },

    ("MultiTaxa", "INSE"): {

        "A": ("AAGGACAC", "AAGGACAC"),
        "B": ("GATCGCAT", "GATCGCAT"),
        "C": ("CCAGTAGC", "CCAGTAGC")

    },

    ("MultiTaxa", "FISH"): {

        "A": ("TCGTTCAC", "TTCGTGCT"),
        "B": ("TCGTTCAC", "TCGTTCAC"),
        "C": ("TTCGTGCT", "TTCGTGCT")

    },

    ("MonoTaxa", "DIAT"): {

        "A": ("GTCTCGTC", "GTCTCGTC"),
        "B": ("GAACGACC", "GAACGACC")

    }

}

STATUSES = (

    "Exact",
    "Corrected",
    "Ambiguous",
    "Crossed_tags",
    "Unassigned",
    "Invalid_length",
    "Invalid_base"

)

# ========================================================
# 3. Functions
# ========================================================

def hamming(seq1, seq2):

    if len(seq1) != len(seq2):
        raise ValueError("Sequences de longueurs differentes")

    return sum(a != b for a, b in zip(seq1, seq2))


def pct(count, total):

    return round(100 * count / total, 6) if total else 0


def create_tsv(filename, header):

    handle = (SIMDIR / filename).open(
        "w",
        newline="",
        encoding="utf-8"
    )

    writer = csv.writer(
        handle,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow(header)

    return handle, writer


# ========================================================
# 4. Tag assignment
# ========================================================

def classify(tag1, tag2, references, max_errors):

    # Verification des longueurs
    if len(tag1) != TAG_LENGTH or len(tag2) != TAG_LENGTH:

        return "Invalid_length", "NA", []

    # Verification des nucleotides
    if any(base not in "ACGT" for base in tag1 + tag2):

        return "Invalid_base", "NA", []

    # Tags connus individuellement
    known_r1 = {pair[0] for pair in references.values()}
    known_r2 = {pair[1] for pair in references.values()}

    # Correspondance exacte prioritaire
    for replicate, (ref1, ref2) in references.items():

        if tag1 == ref1 and tag2 == ref2:

            return "Exact", replicate, [replicate]

    # Association interdite entre deux tags connus
    if tag1 in known_r1 and tag2 in known_r2:

        return "Crossed_tags", "NA", []

    # Recherche des couples compatibles
    candidates = []

    for replicate, (ref1, ref2) in references.items():

        d1 = hamming(tag1, ref1)
        d2 = hamming(tag2, ref2)

        if d1 <= max_errors and d2 <= max_errors:

            candidates.append(replicate)

    # Aucun candidat
    if len(candidates) == 0:

        return "Unassigned", "NA", []

    # Plusieurs candidats : rejet
    if len(candidates) > 1:

        return "Ambiguous", "NA", candidates

    # Un seul candidat
    return "Corrected", candidates[0], candidates


# ========================================================
# 5. Distance de Hamming entre les references
# ========================================================

with (SIMDIR / "Reference_HammingDistances.tsv").open(
    "w", newline="", encoding="utf-8"
) as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([

        "Sample_type",
        "Taxon",
        "Replicate_1",
        "Replicate_2",
        "Distance_R1",
        "Distance_R2",
        "Distance_total",
        "Overlap_E1",
        "Overlap_E2"

    ])

    for (sample_type, taxon), references in REFERENCES.items():

        for rep1, rep2 in combinations(references, 2):

            a1, a2 = references[rep1]
            b1, b2 = references[rep2]

            d1 = hamming(a1, b1)
            d2 = hamming(a2, b2)

            writer.writerow([

                sample_type,
                taxon,
                rep1,
                rep2,
                d1,
                d2,
                d1 + d2,
                "YES" if d1 <= 2 and d2 <= 2 else "NO",
                "YES" if d1 <= 4 and d2 <= 4 else "NO"

            ])


# ========================================================
# 6. Output files
# ========================================================

headers = {

    "Simulation_Summary.tsv": [

        "Sample_type",
        "Taxon",
        "Max_errors_per_tag",
        "Total_pairs",
        "Exact_pairs",
        "Corrected_pairs",
        "Assigned_pairs",
        "Ambiguous_pairs",
        "Crossed_tags_pairs",
        "Unassigned_pairs",
        "Invalid_length_pairs",
        "Invalid_base_pairs",
        "Assigned_pct",
        "Corrected_pct",
        "Ambiguous_pct",
        "Rejected_pct"

    ],

    "Simulation_Status.tsv": [

        "Sample_type",
        "Taxon",
        "Max_errors_per_tag",
        "Status",
        "Count",
        "Frequency_pct"

    ],

    "Simulation_Replicates.tsv": [

        "Sample_type",
        "Taxon",
        "Max_errors_per_tag",
        "Replicate",
        "Tag_R1_reference",
        "Tag_R2_reference",
        "Exact_pairs",
        "Corrected_pairs",
        "Total_assigned",
        "Frequency_pct"

    ],

    "Simulation_Details.tsv": [

        "Sample_type",
        "Taxon",
        "Max_errors_per_tag",
        "Tag_R1",
        "Tag_R2",
        "Count",
        "Status",
        "Assigned_replicate",
        "Candidates"

    ]

}

files = {

    name: create_tsv(name, header)

    for name, header in headers.items()

}

writers = {

    name: value[1]

    for name, value in files.items()

}

# Counters
totals = Counter()

status_counts = defaultdict(Counter)

replicate_counts = defaultdict(Counter)


# ========================================================
# 7. Simulation of tag demultiplexing
# ========================================================

try:

    with INPUT.open(encoding="utf-8") as handle:

        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:

            # Utiliser uniquement les frequences globales
            # par type d'echantillon et par taxon

            if row["Scope"] != "Global_by_type":
                continue

            sample_type = row["Sample_type"]
            taxon = row["Taxon"]

            group = (sample_type, taxon)

            if group not in REFERENCES:
                continue

            tag1 = row["Tag_R1"].upper()
            tag2 = row["Tag_R2"].upper()

            if tag1 == "<EMPTY>":
                tag1 = ""

            if tag2 == "<EMPTY>":
                tag2 = ""

            count = int(row["Count"])

            totals[group] += count

            references = REFERENCES[group]

            # Simulation E0, E1 et E2
            for errors in ERROR_LEVELS:

                key = (sample_type, taxon, errors)

                status, replicate, candidates = classify(
                    tag1,
                    tag2,
                    references,
                    errors
                )

                status_counts[key][status] += count

                if status in ("Exact", "Corrected"):

                    replicate_counts[key][
                        replicate, status
                    ] += count

                writers["Simulation_Details.tsv"].writerow([

                    sample_type,
                    taxon,
                    errors,
                    tag1 or "<EMPTY>",
                    tag2 or "<EMPTY>",
                    count,
                    status,
                    replicate,
                    ",".join(candidates) or "NA"

                ])


    # ====================================================
    # 8. Summary by group and error level
    # ====================================================

    for group, references in REFERENCES.items():

        sample_type, taxon = group

        total = totals[group]

        print(
            f"Simulation : {sample_type} - {taxon}",
            flush=True
        )

        for errors in ERROR_LEVELS:

            key = (sample_type, taxon, errors)

            counts = status_counts[key]

            exact = counts["Exact"]
            corrected = counts["Corrected"]

            assigned = exact + corrected

            rejected = total - assigned

            if sum(counts.values()) != total:

                raise ValueError(
                    f"Comptage incoherent : {key}"
                )

            writers["Simulation_Summary.tsv"].writerow([

                sample_type,
                taxon,
                errors,
                total,
                exact,
                corrected,
                assigned,
                counts["Ambiguous"],
                counts["Crossed_tags"],
                counts["Unassigned"],
                counts["Invalid_length"],
                counts["Invalid_base"],
                pct(assigned, total),
                pct(corrected, total),
                pct(counts["Ambiguous"], total),
                pct(rejected, total)

            ])

            # Detail par statut
            for status in STATUSES:

                n = counts[status]

                writers["Simulation_Status.tsv"].writerow([

                    sample_type,
                    taxon,
                    errors,
                    status,
                    n,
                    pct(n, total)

                ])

            # Detail par replicat
            for replicate, (ref1, ref2) in references.items():

                n_exact = replicate_counts[key][
                    replicate, "Exact"
                ]

                n_corrected = replicate_counts[key][
                    replicate, "Corrected"
                ]

                n_assigned = n_exact + n_corrected

                writers["Simulation_Replicates.tsv"].writerow([

                    sample_type,
                    taxon,
                    errors,
                    replicate,
                    ref1,
                    ref2,
                    n_exact,
                    n_corrected,
                    n_assigned,
                    pct(n_assigned, total)

                ])

finally:

    for handle, _ in files.values():

        handle.close()

PY

echo "Tag simulation : $SIMDIR"

echo "=========================================="
echo "Diagnostic termine avec succes"
echo "Results : $OUTDIR"
echo "=========================================="