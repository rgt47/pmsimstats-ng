## Page-length distribution of Statistics in Medicine items in the Zotero
## library. Input: sim.tsv (00-extract-sim-items.sql run with sqlite3 on a
## copy of zotero.sqlite). Output: sim-pages.csv. Run from the directory
## holding the inputs.

suppressMessages(library(data.table))
x <- fread('sim.tsv', sep = '\t', quote = '', fill = TRUE, na.strings = '')
cat('Items with publicationTitle matching Statistics in Medicine:', nrow(x), '\n')
x[, year := as.integer(substr(date, 1, 4))]
x[, pages := trimws(pages)]
rng <- regmatches(x$pages, regexec('^([0-9]+)\\s*[-–—]+\\s*([0-9]+)$', x$pages))
x[, `:=`(p1 = as.integer(sapply(rng, function(m) if (length(m) == 3) m[2] else NA)),
         p2 = as.integer(sapply(rng, function(m) if (length(m) == 3) m[3] else NA)))]
x[, len := p2 - p1 + 1L]
x[, kind := fifelse(is.na(pages), 'no pages field',
            fifelse(!is.na(len) & len > 0, 'page range',
            fifelse(grepl('^e', pages, ignore.case = TRUE), 'article number', 'other')))]
print(x[, .N, by = kind])
cat('\nOther / odd page fields (first 15):\n'); print(head(x[kind == 'other', .(pages, year, title)], 15))
x[, tut := grepl('tutorial|in biostatistics|primer|guide|review|overview|introduction to|tutoria', title, ignore.case = TRUE)]
pr <- x[kind == 'page range' & len <= 60]
cat('\nPage-range items:', nrow(pr), '(dropped', sum(x$kind == 'page range') - nrow(pr), 'with len > 60 as suspect)\n')
q <- function(v) round(quantile(v, c(0, .1, .25, .5, .75, .9, 1)), 1)
cat('\nLength in journal pages, all page-range items:\n'); print(q(pr$len)); cat('mean', round(mean(pr$len), 1), '\n')
cat('\nBy flag (title suggests tutorial/review/overview):\n')
print(pr[, .(n = .N, median = as.double(median(len)), p75 = as.double(quantile(len, .75)), p90 = as.double(quantile(len, .9)), max = as.double(max(len))), by = tut])
pr[, era := cut(year, c(1981, 1999, 2009, 2019, 2030), labels = c('<=1999', '2000-09', '2010-19', '2020+'))]
cat('\nBy era:\n'); print(pr[, .(n = .N, median = as.double(median(len)), p75 = as.double(quantile(len, .75)), p90 = as.double(quantile(len, .9)), max = as.double(max(len))), by = era][order(era)])
cat('\nHistogram of lengths (non-flagged):\n'); print(table(cut(pr[tut == FALSE]$len, c(0, 5, 10, 15, 20, 25, 30, 40, 60))))
cat('\nLongest 12 flagged-tutorial items:\n'); print(head(pr[tut == TRUE][order(-len)][, .(len, year, title = substr(title, 1, 90))], 12))
cat('\nLongest 8 non-flagged items:\n'); print(head(pr[tut == FALSE][order(-len)][, .(len, year, title = substr(title, 1, 90))], 8))
fwrite(x, 'sim-pages.csv')
