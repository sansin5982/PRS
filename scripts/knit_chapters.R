# Knit chapter .Rmd files (in Rmd/) to Markdown pages (in chapters/), with figures in chapters/figures/.
# Usage from the Rmd/ folder:  source("../scripts/knit_chapters.R"); knit_chapter("Chapter_01_What_Is_a_PRS.Rmd")
library(knitr)
knit_chapter <- function(f) {
  num <- sub("^Chapter_(\\d+)_.*", "\\1", f)
  out <- file.path("../chapters", sub("\\.Rmd$", ".md", f))
  opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE, fig.width = 9, fig.height = 5.5,
                 dpi = 110, fig.path = paste0("../chapters/figures/ch", num, "-"), comment = "##")
  knit(f, output = out, envir = new.env(), quiet = TRUE)
  md <- readLines(out)
  md <- gsub("../chapters/figures/", "figures/", md, fixed = TRUE)
  writeLines(md, out)
  invisible(out)
}
