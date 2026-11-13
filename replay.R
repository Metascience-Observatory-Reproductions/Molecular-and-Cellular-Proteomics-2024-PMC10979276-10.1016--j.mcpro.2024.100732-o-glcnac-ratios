# Regenerate the L/H ratios above 54.99 in Supplementary Data 1 of PMC10979276 in base R.
#
# In each of the columns Median.L.H.Int.F1 and Median.L.H.Int.F2 every cell above 54.99 equals
# 100 + 20 * rnorm() after set.seed(10), printed to 10 significant digits. One draw is taken per sheet row;
# a draw whose row holds a ratio at or below 54.99 is not used. See replay.py for the block table.
#
# Run:  Rscript replay.R     (exits non-zero if any cell above 54.99 fails to reproduce)

set.seed(10)
g <- 100 + 20 * rnorm(113)

d <- read.csv("supplementary_data_1.csv", colClasses = "character", check.names = FALSE, encoding = "UTF-8")
d$sheet_row <- seq_len(nrow(d)) + 1          # the sheet's header is row 1

# column, first sheet row, last sheet row, stream position (0-based) of the first row
seg <- data.frame(col = c("Median.L.H.Int.F1", "Median.L.H.Int.F1", "Median.L.H.Int.F2", "Median.L.H.Int.F2"),
                  r0 = c(2, 57, 2, 60), r1 = c(56, 73, 59, 73), p0 = c(0, 0, 55, 55),
                  stringsAsFactors = FALSE)

ok <- 0; n <- 0; unused <- 0
for (i in seq_len(nrow(seg))) {
  for (r in seg$r0[i]:seg$r1[i]) {
    s <- d[d$sheet_row == r, seg$col[i]]
    pub <- as.numeric(s)
    if (pub > 54.99) {
      n <- n + 1
      gen <- g[seg$p0[i] + (r - seg$r0[i]) + 1]
      if (as.numeric(sprintf("%.10g", gen)) == pub) ok <- ok + 1
    } else {
      unused <- unused + 1
    }
  }
}
cat(sprintf("%d of %d cells above 54.99 reproduced in R by set.seed(10); 100 + 20 * rnorm(), at 10 significant digits (%d smaller cells are not claimed).\n",
            ok, n, unused))
if (ok != n || n == 0) quit(status = 1)
