A <- matrix(c(3.725,-0.400,-0.400,0, -0.400,3.797,-0.633,0,
              -0.400,-0.633,3.797,0, 0,0,0,1), 4, 4)
cat('c_bm alone', round(A[1,1]^-0.5, 3), '\n')
root <- function(a, b, c) (-b + sqrt(b^2 - 4*a*c)) / (2*a)
for (cb in c(0.30, 0.45)) {
  r <- root(A[2,2], 2*A[1,2]*cb, A[1,1]*cb^2 - 1)
  cat('c_pb given c_bm', cb, round(r, 3), '  c_bl', round(sqrt(1 - cb^2*A[1,1]), 3), '\n')
}
for (cp in c(0.3, 0.6)) {
  disc <- (2*A[1,2]*cp)^2 - 4*A[1,1]*(A[2,2]*cp^2 - 1)
  cat('c_bm given c_pb', cp, if (A[2,2]*cp^2 >= 1) 'infeasible' else round(root(A[1,1], 2*A[1,2]*cp, A[2,2]*cp^2 - 1), 3), '\n')
}
cat('R2 factor term', round(2*c(.1,.2,.3)^2/(1+c(.1,.2,.3)), 4), '\n')
cat('covar spacing thresholds', round(log(c(.8, 7/9, .9))/log(.7), 3), '\n')
