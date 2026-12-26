# Transcriptome-wide random 99-gene null for the independent CSCC Stereo-seq section.
# Reads the Seurat object (counts layer) and the fixed overlap-weight table; writes the
# three-row summary used in Supplementary Table S34.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})

BASE <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
ROOT <- file.path(BASE, "08_manuscript", "v46_high_density")
ST <- file.path(ROOT, "source_tables")
RDS <- file.path(BASE, "optimization_v8_public_validation/data/independent_spatial/scidb11624/spatial.rds")
MP_FILE <- file.path(BASE, "optimization_v8_public_validation/results/spatial_independent_validation/MP_genes_present_in_reference.txt")

obj <- readRDS(RDS)
counts <- as(LayerData(obj, assay = "RNA", layer = "counts"), "dgCMatrix")
md <- obj@meta.data
stopifnot(identical(colnames(counts), rownames(md)))
wdf <- read.csv(file.path(ST, "v46_spot_weights.csv"))
w <- wdf$w[match(colnames(counts), wdf$spot_id)]
is_mal <- md$SpotType == "Malignant"
lib <- colSums(counts)
nspots <- ncol(counts)

mp_all <- readLines(MP_FILE)
mp <- intersect(mp_all, rownames(counts))
X <- counts %*% Diagonal(x = 10000 / lib)
X@x <- log1p(X@x)
rs <- Matrix::rowSums(X)
X2 <- X; X2@x <- X2@x^2
rs2 <- Matrix::rowSums(X2); rm(X2)
mu <- as.numeric(rs) / nspots
v <- pmax(0, as.numeric(rs2) / nspots - mu^2)
sdv <- sqrt(v)
detect <- Matrix::rowSums(counts > 0) / nspots
mp_idx <- match(mp, rownames(X))
pool_idx <- setdiff(which(detect >= 0.05 & sdv > 1e-8), mp_idx)

wdiff <- function(s) {
  sm <- s[is_mal]; sn <- s[!is_mal]
  sum(sm * w[is_mal]) / sum(w[is_mal]) - sum(sn * w[!is_mal]) / sum(w[!is_mal])
}
zpop <- function(x) (x - mean(x)) / sqrt(mean((x - mean(x))^2))

# Observed 99-gene MPscore: one constant gene (AGER) contributes zero z-score.
Zmp <- matrix(0, nrow = length(mp_idx), ncol = nspots)
nz <- which(sdv[mp_idx] > 1e-8)
Zmp[nz, ] <- sweep(sweep(as.matrix(X[mp_idx[nz], , drop = FALSE]), 1, mu[mp_idx[nz]], "-"), 1, sdv[mp_idx[nz]], "/")
s_obs <- zpop(colMeans(Zmp))
obs <- wdiff(s_obs)

mu_pool <- mu[pool_idx]; sd_pool <- sdv[pool_idx]
edges <- as.numeric(quantile(mu_pool, probs = seq(0, 1, length.out = 11), names = FALSE))
bin_fun <- function(x) pmin(pmax(findInterval(x, edges[2:10]) + 1L, 1L), 10L)
pool_bin <- bin_fun(mu_pool); mp_bin <- bin_fun(mu[mp_idx])
set.seed(20261225)
nsets <- 500; ng <- length(mp_idx)
W_un <- matrix(0, nrow = length(pool_idx), ncol = nsets)
for (b in 1:nsets) {
  rel <- sample.int(length(pool_idx), ng, replace = FALSE)
  W_un[cbind(rel, rep(b, ng))] <- 1 / (ng * sd_pool[rel])
}
W_ma <- matrix(0, nrow = length(pool_idx), ncol = nsets)
idx_by_bin <- split(seq_along(pool_idx), pool_bin)
for (b in 1:nsets) {
  rel <- integer(ng); used <- integer(0)
  for (j in 1:ng) {
    cand <- idx_by_bin[[as.character(mp_bin[j])]]
    repeat { pick <- sample(cand, 1); if (!(pick %in% used)) break }
    rel[j] <- pick; used <- c(used, pick)
  }
  W_ma[cbind(rel, rep(b, ng))] <- 1 / (ng * sd_pool[rel])
}
score_sets <- function(W) {
  S <- crossprod(X[pool_idx, , drop = FALSE], W)
  const <- as.numeric(colSums(W * mu_pool))
  S <- sweep(S, 2, const, "-")
  S <- sweep(S, 2, colMeans(S), "-")
  S <- sweep(S, 2, sqrt(colMeans(S^2)), "/")
  wm <- w[is_mal]; wn <- w[!is_mal]
  colSums(S[is_mal, , drop = FALSE] * wm) / sum(wm) - colSums(S[!is_mal, , drop = FALSE] * wn) / sum(wn)
}
un <- score_sets(W_un); ma <- score_sets(W_ma)
summ <- data.frame(
  null_type = c("observed_99_gene_MPscore", "unmatched_random_99", "expression_decile_matched_random_99"),
  n_sets = c(1, 500, 500),
  weighted_diff = c(obs, NA, NA),
  null_mean = c(NA, mean(un), mean(ma)),
  null_sd = c(NA, sd(un), sd(ma)),
  null_ci_low = c(NA, quantile(un, 0.025), quantile(ma, 0.025)),
  null_ci_high = c(NA, quantile(un, 0.975), quantile(ma, 0.975)),
  z = c(NA, (obs - mean(un)) / sd(un), (obs - mean(ma)) / sd(ma)),
  empirical_p = c(NA, (sum(un >= obs) + 1) / 501, (sum(ma >= obs) + 1) / 501)
)
print(summ)
write.csv(summ, file.path(ST, "v46_transcriptome_random99_summary.csv"), row.names = FALSE)