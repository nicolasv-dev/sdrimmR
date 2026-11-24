#!/bin/sh
# Compile the methodological article (figures and tables produced by simulations.R)
set -e
cd "$(dirname "$0")"
pdflatex -interaction=nonstopmode SplineDMM.tex
bibtex SplineDMM
pdflatex -interaction=nonstopmode SplineDMM.tex
pdflatex -interaction=nonstopmode SplineDMM.tex
