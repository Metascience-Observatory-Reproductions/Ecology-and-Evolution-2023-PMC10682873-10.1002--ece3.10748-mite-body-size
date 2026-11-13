# Regenerate 58 FemaleSize values of PMC10682873 in base R (same recipe as replay.py).
#   set.seed(123); a <- rnorm(20, 1030, 30); b <- rnorm(38, 1000, 30)
# Run:  Rscript replay.R     (exits non-zero on any mismatch; compare.csv is written by replay.py)

d <- read.csv("PMC10682873-mite-body-size.csv", check.names = FALSE, stringsAsFactors = FALSE)
tol <- 0.5e-4

set.seed(123)
a <- rnorm(20, 1030, 30)
b <- rnorm(38, 1000, 30)

# block b: the draw (1-38) held by each row, replicates 1-38 (0-based list in replay.py, plus 1)
idx_b <- c(0, 1, 2, 9, 3, 6, 5, 7, 10, 4, 8, 11, 12, 13, 14, 17, 19, 15, 18, 16, 20, 23, 22,
           21, 24, 25, 26, 27, 28, 29, 30, 31, 33, 32, 34, 36, 35, 37) + 1

sa <- d[d$Species == 1 & d$ParentalTreatment == 38 & d$OffspringTreatment == 38 &
        d$Replicate >= 21 & d$Replicate <= 40, ]
sb <- d[d$Species == 1 & d$ParentalTreatment == 32 & d$OffspringTreatment == 38, ]
stopifnot(nrow(sa) == 20, nrow(sb) == 38)

ok_a <- sum(abs(sa$FemaleSize - a) <= tol)
ok_b <- sum(abs(sb$FemaleSize - b[idx_b]) <= tol)
cat(sprintf("block a (rnorm(20, 1030, 30), draws 0-19): %d of 20 reproduced\n", ok_a))
cat(sprintf("block b (rnorm(38, 1000, 30), draws 20-57): %d of 38 reproduced\n", ok_b))
cat(sprintf("\n%d of 58 claimed values reproduced in R.\n", ok_a + ok_b))
quit(status = if (ok_a + ok_b == 58) 0 else 1)
