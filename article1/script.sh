#!/bin/bash
# Installation unique de la VM (Ubuntu 22.04/24.04) : Apptainer + Snakemake.
# A lancer une seule fois, puis se reconnecter en SSH avant ./run.sh
set -e

sudo add-apt-repository -y ppa:apptainer/ppa
sudo apt update
sudo apt install -y apptainer pipx graphviz

pipx ensurepath
pipx install snakemake==8.27.1

echo "Installation terminee. Reconnectez-vous en SSH puis lancez ./run.sh"
