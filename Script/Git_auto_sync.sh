#!/bin/bash

# Vérifier que nous sommes dans un dépôt Git
git rev-parse --show-toplevel >/dev/null 2>&1 || exit 1

echo "Git Auto-Sync activé"

while true; do

    # Ajouter les modifications non ignorées
    git add -A

    # Vérifier si des changements sont présents
    if ! git diff --cached --quiet; then

        # Créer un commit
        git commit -m "Auto-sync: $(date '+%Y-%m-%d %H:%M:%S')"

        # Envoyer sur GitHub
        git push

        echo "Synchronisation effectuée : $(date)"

    fi

    # Attendre 120 secondes
    sleep 120

done