#!/bin/sh
# Rebuild outputs/figures from the installed sdrimmR, then compile the paper
set -e
cd "$(dirname "$0")"
Rscript replication.R
pdflatex -interaction=nonstopmode sdrimmR.tex
bibtex sdrimmR
pdflatex -interaction=nonstopmode sdrimmR.tex
pdflatex -interaction=nonstopmode sdrimmR.tex
