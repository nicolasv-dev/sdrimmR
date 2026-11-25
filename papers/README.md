# Papers on sdrimmR (not included in the package build: see ../.Rbuildignore)

* `SplineDMM/` — methodological article "Drifting Markov models with matrix splines" (models SpM,
  SpH, Spl, estimators, simulations, applications to the phage lambda and to E. coli K-12):
  `SplineDMM.tex`, `SplineDMM.bib`. `Rscript simulations.R` runs the simulation study (about
  25 minutes on 6 cores, cached in `out/simulation_article.rds`), then `Rscript article.R` produces
  all the tables, figures and numbers of the article (heavy fits cached in `out/*.rds`; the E. coli
  genome is in `SplineDMM/data/ecoli.fa`; computing times include the C++ program DRIMM if the
  environment variable `DRIMM_BIN` gives its executable, e.g.
  `DRIMM_BIN=/path/to/DRIMM/src/DRIMM Rscript article.R`). Build with `./SplineDMM/build.sh`.
  The previous version of this article (diagnosis of the thesis and DRIMM 2.5 estimators, pitfalls
  and remedies) is kept for internal use only in `../../rapport_interne/`.
* `joss/` — Journal of Open Source Software paper (JOSS template of the R package rticles, same
  layout as the smmR and gdrimmR papers): `paper.md`, `paper.bib`, `paper.pdf`. Build with
  `./joss/build.sh`; the outputs shown in `paper.md` are reproduced by `Rscript joss/check_outputs.R`.
* `JSS/` — Journal of Statistical Software paper (jss.cls): `sdrimmR.tex`, `sdrimmR.bib`,
  `replication.R`. `./JSS/build.sh` reruns `replication.R` (which writes `out/*.txt` and
  `fig/*.pdf`, all included in the paper) and compiles `sdrimmR.pdf`.

Synchronization rule: every change of the package must be reflected in the vignette, in the JOSS
and JSS papers and in the methodological article. After a change:

1. `R CMD build sdrimmR && R CMD INSTALL sdrimmR_<version>.tar.gz`
2. `./JSS/build.sh` (outputs and figures are regenerated automatically; update the text if needed)
3. `Rscript joss/check_outputs.R`, update `joss/paper.md`, then `./joss/build.sh`
4. `cd SplineDMM && rm out/*.rds && Rscript simulations.R && Rscript article.R && ./build.sh` if the
   estimators changed
5. update the vignette and regenerate its PDF (`Rscript vignettes/make_pdf.R` from the package
   root, giving `vignettes/sdrimmR-vignette.pdf` and the reference manual
   `vignettes/sdrimmR-manual.pdf`, not included in the archive).
