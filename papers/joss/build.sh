#!/bin/sh
# Compile the JOSS paper with the JOSS template of the R package rticles
# (same layout as the smmR and gdrimmR papers: sidebar, logo, citation box).
# The figure ecoli.pdf is produced by: Rscript check_outputs.R /path/to/ecoli.fa
# (or copied from the JSS paper, fig/ecoli.pdf: same computation)
cd "$(dirname "$0")"
Rscript -e 'rmarkdown::render("paper.md", output_file = "paper.pdf", quiet = TRUE)'
rm -f paper.tex paper.log
