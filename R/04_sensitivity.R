# ============================================================================
# 04_sensitivity.R
# Robustness checks for the primary findings:
#   (a) prior sensitivity for TNFRSF1A across normal(0,0.5), (0,1), (0,5)
#   (b) leave-one-out across all 62 donors for TNFRSF1A and ADAM17
#
# Input:  results/multistudy_full_pseudobulk.csv  (from 02)
# Output: results/prior_sensitivity.csv
#         results/loo_sensitivity.csv
#
# Coefficients are natural log; multiply by 1.4427 for log2.
#
# NOTE: Reconstructed from the project record. Verify the output reproduces
# prior_sensitivity.csv and loo_sensitivity.csv before release.
# ============================================================================

library(brms)
library(dplyr)

options(brms.backend = "cmdstanr")
OUT_DIR <- "results"

pb_df <- read.csv(file.path(OUT_DIR, "multistudy_full_pseudobulk.csv"))
pb_df$group <- factor(pb_df$group, levels = c("healthy", "T2D"))

fit_gene <- function(gene, data, b_prior, seed = 42) {
  f <- bf(paste0(gene, " ~ offset(log(total_counts)) + group"))
  brm(formula = f, data = data, family = negbinomial(),
      prior = c(b_prior,
                prior(normal(5, 2), class = "Intercept"),
                prior(gamma(2, 0.5), class = "shape")),
      chains = 4, iter = 2000, warmup = 1000, seed = seed,
      silent = 2, refresh = 0)
}

summ <- function(fit) {
  post <- as_draws_df(fit)
  c(post_mean  = round(mean(post$b_groupT2D), 3),
    ci_lower   = round(quantile(post$b_groupT2D, 0.025), 3),
    ci_upper   = round(quantile(post$b_groupT2D, 0.975), 3),
    prob_lower = round(mean(post$b_groupT2D < 0), 4))
}

# ---- (a) Prior sensitivity for TNFRSF1A ----
priors <- list(
  narrow  = prior(normal(0, 0.5), class = "b"),
  default = prior(normal(0, 1),   class = "b"),
  wide    = prior(normal(0, 5),   class = "b")
)

prior_rows <- lapply(names(priors), function(nm) {
  cat("Prior sensitivity:", nm, "\n")
  s <- summ(fit_gene("TNFRSF1A", pb_df, priors[[nm]]))
  data.frame(prior = nm, gene = "TNFRSF1A", t(s))
})
write.csv(bind_rows(prior_rows),
          file.path(OUT_DIR, "prior_sensitivity.csv"), row.names = FALSE)

# ---- (b) Leave-one-out across all donors ----
loo_rows <- list()
for (gene in c("TNFRSF1A", "ADAM17")) {
  for (i in seq_len(nrow(pb_df))) {
    d  <- pb_df$donor_id[i]
    sub <- pb_df[-i, ]
    cat("LOO", gene, "dropping", d, "\n")
    s <- summ(fit_gene(gene, sub, prior(normal(0, 1), class = "b")))
    loo_rows[[paste0(gene, "_", d)]] <- data.frame(
      gene = gene, dropped = d,
      study = pb_df$study[i], group = pb_df$group[i], t(s)
    )
  }
}
write.csv(bind_rows(loo_rows),
          file.path(OUT_DIR, "loo_sensitivity.csv"), row.names = FALSE)
cat("\nSaved prior_sensitivity.csv and loo_sensitivity.csv\n")
