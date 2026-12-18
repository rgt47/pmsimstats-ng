## Render a Word copy of paper 01 for a co-author's Track Changes review.
##
## Run from anywhere inside the repository:
##   Rscript analysis/report/01-dgp-mean-moderation-vs-mvn/render-word.R
##
## tools/render.sh produces only PDF, so this calls rmarkdown::render
## directly. The Word copy therefore carries no provenance stamp and no
## MANIFEST.md row. A Claude Code hook blocks Claude from running this
## render, so run it yourself.
##
## latex-tables.lua keeps the raw LaTeX tables and \ref{tab:...}
## references, which a Word render otherwise drops. number_sections is
## FALSE because the headings already carry their numbers. Left TRUE,
## Word numbers each heading twice and bookdown numbers figures by
## section.
##
## The render is also copied to the voice-review workspace as the sent
## copy, which 'vr word --base' needs if the reviewer edits without
## Track Changes. The script refuses to overwrite an existing sent copy.

root <- here::here()
setwd(root)

source_rmd <- 'analysis/report/01-dgp-mean-moderation-vs-mvn/draft.Rmd'
filter <- file.path(root, 'analysis/report/latex-tables.lua')
unit <- Sys.getenv('VR_UNIT', 'pmsimstats-ng__01-draft')
review_dir <- Sys.getenv('VOICE_REVIEW_DIR', '~/prj/admin/review')
stopifnot(file.exists(source_rmd), file.exists(filter))

out <- rmarkdown::render(
  source_rmd,
  output_format = bookdown::word_document2(
    number_sections = FALSE,
    pandoc_args = c('--lua-filter', filter)
  ),
  output_dir = file.path(root, 'analysis/report/share'),
  output_file = paste0('01-draft-', Sys.Date(), '.docx'),
  envir = new.env()
)
stopifnot(file.exists(out))

sent <- path.expand(file.path(review_dir, '_marks',
                              paste0(unit, '-sent.docx')))
dir.create(dirname(sent), showWarnings = FALSE, recursive = TRUE)
if (file.exists(sent)) {
  stop('A sent copy already exists at ', sent,
       '; move it aside before staging a new one.')
}
stopifnot(file.copy(out, sent))
message('Word copy:  ', out)
message('Sent copy:  ', sent)
