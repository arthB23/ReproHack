#!/bin/bash
# Reproduit l'analyse de l'article 1 (Peyrusson et al. 2020).
# Prerequis : apptainer et snakemake installes.
set -e
cd "$(dirname "$0")"

# 1. Construire les conteneurs qui n'existent pas encore
for recette in containers/Singularity.*; do
    nom=$(basename "$recette" | sed 's/^Singularity\.//')
    image="containers/$nom.img"
    if [ ! -f "$image" ]; then
        echo "Construction de $image"
        apptainer build "$image" "$recette"
    fi
done

# 2. Lancer tout le pipeline
snakemake --cores 4 --use-apptainer "$@"
