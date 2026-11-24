## Renders the vignette as a PDF (vignettes/sdrimmR-vignette.pdf) and the reference manual
## (vignettes/sdrimmR-manual.pdf), both excluded from the package archive by .Rbuildignore.
## Run from the package root: Rscript vignettes/make_pdf.R
rmarkdown::render("vignettes/sdrimmR.Rmd",
                  output_format = rmarkdown::pdf_document(number_sections = TRUE,
                                                          toc = TRUE,
                                                          extra_dependencies = "xurl"),
                  output_file = "sdrimmR-vignette.pdf", output_dir = "vignettes",
                  intermediates_dir = tempdir(), quiet = TRUE)

## Reference manual (help pages of all the functions): vignettes/sdrimmR-manual.pdf,
## also excluded from the package archive by .Rbuildignore.
system2(file.path(R.home("bin"), "R"),
        c("CMD", "Rd2pdf", "--force", "--no-preview",
          "--output=vignettes/sdrimmR-manual.pdf", "."))
