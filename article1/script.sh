#!/bin/bash
# Installation des outils sur une VM IFB vierge (Ubuntu). A lancer une seule fois, avant run.sh.
set -e

# Apptainer (conteneurs) depuis son depot officiel
sudo add-apt-repository -y ppa:apptainer/ppa
sudo apt update
sudo apt install -y apptainer pipx graphviz

# Snakemake, version utilisee dans le rapport
pipx ensurepath
pipx install snakemake==9.27.2

# Rendre snakemake utilisable tout de suite, sans se reconnecter
export PATH="$HOME/.local/bin:$PATH"

# Verification
apptainer --version
snakemake --version
