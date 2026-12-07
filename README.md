# ReproHack - Groupe <X>

Reproduction de deux analyses RNA-seq avec Snakemake et Apptainer :
- Article 1 : Peyrusson et al. (2020), Nat Commun - https://doi.org/10.1038/s41467-020-15966-7
- Article 2 : Hu et al. (2020), Front Microbiol - https://doi.org/10.3389/fmicb.2020.570903

## Article 1 (Supplementary Fig. 3 et Fig. 3c)
Sur une VM IFB Ubuntu vierge :
    git clone https://github.com/arthB23/ReproHack.git
    cd ReproHack/article1
    bash script.sh        # installe Apptainer et Snakemake 9.27.2 (une seule fois)
    ./run.sh              # construit les conteneurs puis lance tout le workflow
Les figures sont ecrites dans article1/results/.

## Article 2 (Fig. 2B, diagramme de Venn)
    cd ReproHack/article2
    bash script.sh
    snakemake --cores 4 --use-apptainer --use-conda
