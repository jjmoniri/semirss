# Provenance of bonedata1.txt: can it be rebuilt from nhanes1.csv?
# Reads the thesis folders, writes nothing there.
# Run from the phase2/evidence/ folder:  Rscript --vanilla bmd_provenance.R
# The two data files read below are not distributed with this repository (see the top-level
# README.md); the saved output of this script is kept next to it.
root <- normalizePath(file.path("..", "..", ".."))
nh  <- read.csv(file.path(root, "R_Codes/R/First_Paper_Code/Real_Data_Analysis/nhanes1.csv"),
                sep = ";", header = FALSE)
bd  <- read.table(file.path(root, "R_Codes/Real_Data_Analysis/RSS/H3_n30_RSS/bonedata1.txt"),
                  sep = "\t", header = TRUE)
cat("nhanes1.csv rows:", nrow(nh), " cols:", ncol(nh), "\n")
cat("bonedata1.txt rows:", nrow(bd), "\n\n")
cat("nhanes1 column ranges (all rows):\n")
for (j in 1:5) cat(sprintf("  V%d: min %.2f  max %.2f  distinct %d\n", j, min(nh[[j]]), max(nh[[j]]), length(unique(nh[[j]]))))

cat("\nMissing-value codes:\n")
i3 <- which(nh$V3 == 8888); i5 <- which(nh$V5 >= 8000); i4 <- which(nh$V4 >= 8)
cat("  V3 == 8888:", length(i3), " V5 >= 8000:", length(i5), " V4 >= 8:", length(i4), "\n")
cat("  V5-coded rows inside the V3-coded rows:", sum(i5 %in% i3), "of", length(i5), "\n")
cat("  V5 values on those rows:", paste(unique(nh$V5[i5]), collapse = ", "), "\n")

nh2 <- nh[-i3, ]
cat("\nAfter dropping V3 == 8888 (the step in First_Paper_Code/.Rhistory):", nrow(nh2), "rows\n")
cmp <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-9))
cat("  x       == V4  in the same row order:", cmp(bd$x, nh2$V4), "\n")
cat("  age     == -V2 in the same row order:", cmp(bd$age, -nh2$V2), "\n")
cat("  weight1 == V3  in the same row order:", cmp(bd$weight1, nh2$V3), "\n")
cat("  weight2 == V5  in the same row order:", cmp(bd$weight2, nh2$V5), "\n")

cat("\nIs weight1 a body mass index? Implied height = sqrt(weight2 / weight1), metres:\n")
print(round(quantile(sqrt(bd$weight2 / bd$weight1), c(0, .01, .25, .5, .75, .99, 1)), 3))

cat("\nComponent label 'com' against BMD thresholds:\n")
cat("  max x with com 1:", max(bd$x[bd$com == 1]), "  min x with com 2:", min(bd$x[bd$com == 2]), "\n")
cat("  com == 1 + (x > 0.885) for every row:", all(bd$com == 1 + (bd$x > 0.885)), "\n")
# posterior-based labelling under the thesis's fitted 'population' mixture
p <- 0.8646408; m <- c(0.6628744, 0.8953581); s <- 0.1169325
post2 <- (1 - p) * dnorm(bd$x, m[2], s) / (p * dnorm(bd$x, m[1], s) + (1 - p) * dnorm(bd$x, m[2], s))
cat("  agreement with MAP labels from the thesis normal mixture:", mean(bd$com == 1 + (post2 > .5)), "\n")
xs <- sort(unique(bd$x)); cut_map <- xs[which(sapply(xs, function(v) {
  (1 - p) * dnorm(v, m[2], s) > p * dnorm(v, m[1], s) }))[1]]
cat("  smallest x whose MAP label is component 2:", cut_map, "\n")

cat("\nCorrelations with BMD (x), Pearson:\n")
cat(sprintf("  -age %.3f | weight1 %.3f | weight2 %.3f\n", cor(bd$x, bd$age), cor(bd$x, bd$weight1), cor(bd$x, bd$weight2)))
cat("\nDoes any simple rule give 3,299 rows? nhanes1.csv has", nrow(nh), "rows in total, all with V1 ==",
    paste(unique(nh$V1), collapse = ","), "and V2 (age) from", min(nh$V2), "to", max(nh$V2), "\n")
