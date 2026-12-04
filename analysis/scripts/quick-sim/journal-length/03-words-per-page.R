## Words per printed page for items with a stored PDF. Inputs: sim-pages.csv
## and att.tsv (00-extract-attachments.sql, tab-separated, no header).
## Output: wpp.csv.

suppressMessages(library(data.table))
x <- fread('sim-pages.csv'); att <- fread('att.tsv', header = FALSE, col.names = c('key', 'akey', 'path'))
d <- merge(x[kind == 'page range'], att, by = 'key')
d[, file := sapply(seq_len(.N), function(i) { fs <- list.files(file.path(path.expand('~/Zotero/storage'), akey[i]), pattern = '[.]pdf$', full.names = TRUE); if (length(fs)) fs[1] else if (file.exists(path[i])) path[i] else NA_character_ })]
d <- d[!is.na(file)]
d <- d[file.exists(file)]
cat('Recent (2018+) items with a stored PDF:', nrow(d), '\n')
wc <- function(f) { t <- system2('pdftotext', c(shQuote(f), '-'), stdout = TRUE, stderr = FALSE); sum(lengths(strsplit(t, '\\s+')) - 0) }
np <- function(f) { o <- system2('pdfinfo', shQuote(f), stdout = TRUE, stderr = FALSE); as.integer(sub('Pages:\\s+', '', grep('^Pages:', o, value = TRUE))) }
d[, `:=`(words = sapply(file, wc), pdf_pages = sapply(file, np))]
d[, wpp := words / pdf_pages]
print(d[, .(n = .N, median_wpp = median(wpp)), by = .(era = cut(year, c(1981, 1999, 2009, 2019, 2030)), same = pdf_pages == len)])
fwrite(d[, .(key, year, len, pdf_pages, words, wpp, title)], 'wpp.csv')
