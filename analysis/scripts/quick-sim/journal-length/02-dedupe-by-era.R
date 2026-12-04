## Same distribution after removing duplicate titles, by era. Input:
## sim-pages.csv.

suppressMessages(library(data.table))
x <- fread('sim-pages.csv')
x[, tk := tolower(gsub('[^a-z0-9]', '', substr(title, 1, 60)))]
u <- x[order(tk, -is.na(len))][, .SD[1], by = tk]
cat('Unique by title:', nrow(u), 'of', nrow(x), '\n')
pr <- u[kind == 'page range']
q <- function(v) round(quantile(v, c(0, .1, .25, .5, .75, .9, 1)), 1)
cat('Page-range items after dedupe:', nrow(pr), '\n'); print(q(pr$len)); cat('mean', round(mean(pr$len), 1), '\n')
cat('share <= 15 pages:', round(mean(pr$len <= 15), 2), '; <= 20:', round(mean(pr$len <= 20), 2), '; <= 25:', round(mean(pr$len <= 25), 2), '\n')
pr[, era := cut(year, c(1981, 1999, 2009, 2019, 2030), labels = c('<=1999', '2000-09', '2010-19', '2020+'))]
print(pr[, .(n = .N, median = as.double(median(len)), p75 = as.double(quantile(len, .75)), p90 = as.double(quantile(len, .9)), max = as.double(max(len))), by = era][order(era)])
cat('\nItems from 2018 on (page ranges):\n'); print(pr[year >= 2018][order(-len)][, .(len, year, vol, title = substr(title, 1, 80))])
cat('\nNo page range, 2015 on:\n'); print(u[kind != 'page range' & year >= 2015, .(year, pages, doi, title = substr(title, 1, 80))])
