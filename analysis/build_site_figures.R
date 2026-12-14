# =============================================================================
# Build every figure and number used on the GitHub Pages site (docs/).
#
# Reproduces the plots of the Honours report from the saved data, with the
# following corrections to the submitted report:
#   1. Global Moran's I, Monte Carlo test, Moran scatter plot and LISA are
#      computed on the standardised incidence ratio SIR = Y / E, not on the
#      raw counts Y.
#   2. The SN-MCMC posterior mean of phi is taken from the phi draws (the
#      original script overwrote phi.hat with the T0 means).
#   3. The SN-MCMC estimates are compared against the realisation that the
#      sampler was actually fitted to (SimulatedData.RData), not real_values.rds.
#   4. Fitted values of the SN model use the same rescaled offset E / max(E)
#      that the sampler used.
#
# Run from the project root:  Rscript analysis/build_site_figures.R
# =============================================================================

suppressPackageStartupMessages({
  library(sf); library(spdep); library(INLA); library(coda)
  library(ggplot2); library(patchwork); library(ggrepel)
  library(scales); library(sn); library(jsonlite)
})

# ---- Paths ------------------------------------------------------------------
old_code   <- "/Users/ethansmith/Documents/Math Stats Honours/Research Report/Code"
f_minn     <- file.path(old_code, "US/final_data.RData")   # Minnesota sf data
f_sim      <- file.path(old_code, "SimulatedData.RData")   # simulated data (Algorithm 1)
f_bym2_sim <- file.path(old_code, "bym2_results.rds")      # INLA BYM2 fit to simulated data
f_chain1   <- "chain1_data.rds"                            # thinned SN-MCMC chain 1
f_chain2   <- "chain2_data.rds"                            # thinned SN-MCMC chain 2

out_fig <- "docs/figures"
out_dat <- "docs/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dat, recursive = TRUE, showWarnings = FALSE)
set.seed(20452277)

# ---- Visual system ----------------------------------------------------------
ink   <- "#191919"; ink2 <- "#666666"; grid_col <- "#e6e6e6"; surface <- "#ffffff"
blue  <- "#257de0"; orange <- "#f47230"; hist_gray <- "#8c9099"
seq_blue <- c("#e3effd", "#9dc8f7", "#519ced", "#2370cd", "#0e3d7e")
seq_violet <- c("#efeafc", "#c4b6f4", "#9887ef", "#6a4ce2", "#3d2391")   # SVI
seq_orange <- c("#fef0e6", "#fbc29f", "#f4955e", "#e2621f", "#9c3d0c")   # temperature
seq_teal   <- c("#e3f6f1", "#9fdfcf", "#4cc2a6", "#00977a", "#005c4a")   # posterior SD
div_pal  <- c("#1757ac", "#6aabf1", "#efefef", "#f08a8a", "#c62f30")
lisa_pal <- c("High-High" = "#c62f30", "Low-Low" = "#1757ac",
              "High-Low" = "#f4a3a3", "Low-High" = "#9dc8f7",
              "Not significant" = "#ebebeb")

base_family <- "Helvetica"
theme_site <- function(...) {
  theme_minimal(base_size = 11, base_family = base_family) +
    theme(text = element_text(colour = ink),
          axis.text = element_text(colour = ink2),
          axis.title = element_text(colour = ink2),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
          plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(colour = ink2, size = 9),
          legend.title = element_text(size = 9, colour = ink2),
          legend.text = element_text(size = 8, colour = ink2),
          plot.background = element_rect(fill = surface, colour = NA), ...)
}
theme_map <- function(...) {
  theme_void(base_size = 11, base_family = base_family) +
    theme(text = element_text(colour = ink),
          plot.title = element_text(face = "bold", size = 11, margin = margin(b = 4)),
          plot.subtitle = element_text(colour = ink2, size = 9),
          legend.title = element_text(size = 9, colour = ink2),
          legend.text = element_text(size = 8, colour = ink2),
          legend.key.height = unit(14, "pt"), legend.key.width = unit(8, "pt"),
          plot.background = element_rect(fill = surface, colour = NA),
          plot.margin = margin(6, 6, 6, 6), ...)
}
save_fig <- function(p, name, w, h) {
  ggsave(file.path(out_fig, paste0(name, ".png")), p, width = w, height = h,
         dpi = 200, device = ragg::agg_png, bg = surface)
}
county_line <- function() list(linewidth = 0.15, colour = "#ffffff")
map_layer <- function(data, fill) {
  geom_sf(data = data, aes(fill = {{ fill }}), linewidth = 0.15, colour = "#ffffff")
}
seq_scale <- function(name, trans = "identity", labels = waiver(), colours = seq_blue, ...)
  scale_fill_gradientn(name = name, colours = colours, trans = trans, labels = labels, ...)
div_scale <- function(name, lim, ...)
  scale_fill_gradientn(name = name, colours = div_pal, limits = c(-lim, lim), ...)

num <- function(x, d = 3) round(unname(x), d)
results <- list()

# ---- Data -------------------------------------------------------------------
e <- new.env(); load(f_minn, envir = e)
mn <- st_transform(st_as_sf(e$final_data), 26915)   # NAD83 / UTM 15N
mn$SIR <- mn$y / mn$E
e <- new.env(); load(f_sim, envir = e); sim <- e$Data
bym2_sim <- readRDS(f_bym2_sim)
c1 <- readRDS(f_chain1); c2 <- readRDS(f_chain2)

nb  <- poly2nb(mn, queen = TRUE)
lw  <- nb2listw(nb, style = "W")
W   <- as.matrix(nb2mat(nb, style = "W"))
results$n_counties <- nrow(mn)
results$neighbours <- list(mean = num(mean(card(nb)), 2), min = min(card(nb)), max = max(card(nb)))

# =============================================================================
# SECTION 3 - SIMULATION STUDY
# =============================================================================
sim_map <- mn[, c("county_nam")]
sim_map$y   <- sim$y
sim_map$phi <- sim$phi

# Fig: simulated counts
p <- ggplot() + map_layer(sim_map, y) +
  seq_scale("Simulated\ncases", trans = "log10", labels = label_comma()) +
  labs(title = "Simulated case counts", subtitle = "Algorithm 1, log colour scale") + theme_map()
save_fig(p, "sim_cases", 4.2, 4.6)

# Fig: BYM2 (INLA) fit to simulated data
sim_map$y_fit    <- round(bym2_sim$summary.fitted.values$mean)
sim_map$y_res    <- sim_map$y_fit - sim_map$y
sim_map$phi_fit  <- bym2_sim$summary.random$ID[1:87, "mean"]
sim_map$phi_res  <- sim_map$phi_fit - sim_map$phi

pa <- ggplot() + map_layer(sim_map, y_fit) +
  seq_scale("Fitted\ncases", trans = "log10", labels = label_comma()) +
  labs(title = "Fitted counts") + theme_map()
pb <- ggplot(sim_map, aes(y_res)) +
  geom_histogram(binwidth = 1, fill = hist_gray, colour = surface, linewidth = 0.5) +
  labs(title = "Count residuals", x = expression(hat(Y) - Y), y = "Counties") + theme_site()
lim <- max(abs(sim_map$phi_res))
pc <- ggplot() + map_layer(sim_map, phi_res) + div_scale(expression(hat(phi) - phi), lim) +
  labs(title = "Random-effect residuals") + theme_map()
pd <- ggplot(sim_map, aes(phi_res)) +
  geom_histogram(bins = 12, fill = hist_gray, colour = surface, linewidth = 0.5) +
  labs(title = "Random-effect residuals", x = expression(hat(phi) - phi), y = "Counties") + theme_site()
save_fig((pa | pb) / (pc | pd), "sim_bym2_fit", 8, 7.4)

fx <- bym2_sim$summary.fixed; hy <- bym2_sim$summary.hyperpar
results$sim_bym2 <- list(
  fixed = data.frame(term = c("Intercept (β₀)", "X1 (β₁)", "X2 (β₂)"), truth = c(0.5, -0.5, 0.5),
                     mean = num(fx$mean), sd = num(fx$sd), lo = num(fx$`0.025quant`), hi = num(fx$`0.975quant`)),
  hyper = data.frame(term = c("Precision τ", "Mixing φ_mix"), mean = num(hy$mean), sd = num(hy$sd),
                     lo = num(hy$`0.025quant`), hi = num(hy$`0.975quant`)),
  max_abs_count_resid = max(abs(sim_map$y_res)))

# ---- SN model via Gibbs / MH (saved thinned chains) -------------------------
pool <- function(a, b) rbind(as.matrix(a), as.matrix(b))
beta_draws <- pool(c1$chain1_beta, c2$chain2_beta)
lam_draws  <- c(as.numeric(c1$chain1_lambda), as.numeric(c2$chain2_lambda))
sig_draws  <- c(as.numeric(c1$chain1_sig), as.numeric(c2$chain2_sig))
phi_draws  <- pool(c1$chain1_phi, c2$chain2_phi)
t0_draws   <- pool(c1$chain1_T0, c2$chain2_T0)

# chain 1 = the run reported in the thesis (Table 3)
beta_hat1 <- colMeans(as.matrix(c1$chain1_beta))
phi_hat1  <- colMeans(as.matrix(c1$chain1_phi))
t0_hat1   <- colMeans(as.matrix(c1$chain1_T0))
results$sn_table <- data.frame(
  term  = c("β₀", "β₁", "β₂", "λ", "σ²"),
  truth = c(0.5, -0.5, 0.5, 0.5, 2),
  est   = num(c(beta_hat1, mean(c1$chain1_lambda), mean(c1$chain1_sig)), 4))

# PSRF (two chains)
psrf <- function(a, b) gelman.diag(mcmc.list(mcmc(as.matrix(a)), mcmc(as.matrix(b))),
                                   autoburnin = FALSE, multivariate = FALSE)$psrf[, 1]
results$sn_psrf <- num(c(psrf(c1$chain1_beta, c2$chain2_beta),
                         lambda = psrf(c1$chain1_lambda, c2$chain2_lambda),
                         sigma2 = psrf(c1$chain1_sig, c2$chain2_sig)), 3)

# Trace + density small multiples for the scalar parameters
pars <- list(`beta[0]` = list(c1$chain1_beta[, 1], c2$chain2_beta[, 1], 0.5),
             `beta[1]` = list(c1$chain1_beta[, 2], c2$chain2_beta[, 2], -0.5),
             `beta[2]` = list(c1$chain1_beta[, 3], c2$chain2_beta[, 3], 0.5),
             `lambda`  = list(c1$chain1_lambda, c2$chain2_lambda, 0.5),
             `sigma^2` = list(c1$chain1_sig, c2$chain2_sig, 2))
tr <- do.call(rbind, lapply(names(pars), function(k) rbind(
  data.frame(par = k, chain = "Chain 1", it = seq_along(pars[[k]][[1]]), v = as.numeric(pars[[k]][[1]])),
  data.frame(par = k, chain = "Chain 2", it = seq_along(pars[[k]][[2]]), v = as.numeric(pars[[k]][[2]])))))
truth <- data.frame(par = names(pars), v = sapply(pars, `[[`, 3))
tr$par <- factor(tr$par, levels = names(pars)); truth$par <- factor(truth$par, levels = names(pars))
chain_cols <- c("Chain 1" = blue, "Chain 2" = orange)
p_tr <- ggplot(tr, aes(it, v, colour = chain)) + geom_line(linewidth = 0.25, alpha = 0.8) +
  geom_hline(data = truth, aes(yintercept = v), linetype = 2, colour = ink, linewidth = 0.4) +
  facet_wrap(~par, ncol = 1, scales = "free_y", labeller = label_parsed, strip.position = "left") +
  scale_colour_manual(values = chain_cols, name = NULL) +
  labs(title = "Trace plots (thinned draws)", x = "Retained draw", y = NULL) +
  theme_site(strip.placement = "outside", legend.position = "top")
p_de <- ggplot(tr, aes(v, colour = chain)) + geom_density(linewidth = 0.6) +
  geom_vline(data = truth, aes(xintercept = v), linetype = 2, colour = ink, linewidth = 0.4) +
  facet_wrap(~par, ncol = 1, scales = "free", labeller = label_parsed, strip.position = "left") +
  scale_colour_manual(values = chain_cols, name = NULL) +
  labs(title = "Marginal posterior densities", x = NULL, y = NULL) +
  theme_site(strip.placement = "outside", legend.position = "top", axis.text.y = element_blank())
save_fig(p_tr | p_de, "sn_traces", 9, 8.5)

# Corrected residual box plots: phi.hat from phi draws, truth = SimulatedData
res_df <- rbind(data.frame(what = "hat(phi) - phi", r = phi_hat1 - sim$phi),
                data.frame(what = "hat(T)[0] - T[0]", r = t0_hat1 - sim$T0))
p <- ggplot(res_df, aes(what, r)) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
  geom_boxplot(width = 0.45, fill = "#cce3fd", colour = "#1b64be", outlier.colour = "#1b64be",
               linewidth = 0.4) +
  scale_x_discrete(labels = function(x) parse(text = x)) +
  labs(title = "SN model: random-effect residuals", x = NULL, y = "Posterior mean − truth") +
  theme_site()
save_fig(p, "sn_residual_boxplots", 5, 4.2)
results$sn_cor <- list(phi = num(cor(phi_hat1, sim$phi)), T0 = num(cor(t0_hat1, sim$T0)))

# Corrected fitted values (sampler used E / max(E))
X  <- cbind(1, sim$x1, sim$x2)
Es <- sim$E / max(sim$E)
sim_map$y_fit_sn <- as.numeric(Es * exp(X %*% beta_hat1 + phi_hat1))
p <- ggplot(sim_map, aes(y, y_fit_sn)) +
  geom_abline(slope = 1, intercept = 0, colour = ink2, linetype = 2, linewidth = 0.4) +
  geom_point(colour = blue, size = 2.2, alpha = 0.85) +
  scale_x_log10(labels = label_comma()) +
  scale_y_log10(labels = label_number(big.mark = ",", drop0trailing = TRUE)) +
  labs(title = "SN model: fitted vs simulated counts",
       subtitle = "Dashed line = perfect fit (log–log axes)",
       x = "Simulated cases Y", y = expression("Fitted " * hat(Y))) + theme_site()
save_fig(p, "sn_fitted_vs_sim", 5, 4.4)
results$sn_fit_median_ratio <- num(median(sim_map$y_fit_sn / sim_map$y), 4)

# =============================================================================
# SECTION 4 - MINNESOTA APPLICATION
# =============================================================================
p1 <- ggplot() + map_layer(mn, Population) +
  seq_scale("Population", trans = "log10", labels = label_comma()) +
  labs(title = "Population (2019)") + theme_map()
p2 <- ggplot() + map_layer(mn, y) +
  seq_scale("Cases", trans = "log10", labels = label_comma()) +
  labs(title = "Observed cases (2020)") + theme_map()
p3 <- ggplot() + map_layer(mn, SIR) +
  # diverging around SIR = 1 on the log scale (0.375 ... 2.67)
  scale_fill_gradientn(name = "SIR", colours = div_pal, trans = "log",
                       limits = c(1 / 2.7, 2.7), breaks = c(0.5, 1, 2), oob = squish) +
  labs(title = "Standardised incidence ratio", subtitle = "SIR = Y / E") + theme_map()
save_fig(p1 | p2 | p3, "mn_pop_cases_sir", 11, 4.4)

q1 <- ggplot() + map_layer(mn, Margin) +
  scale_fill_gradientn(name = "DFL − Rep.\nmargin (pp)", colours = rev(div_pal),
                       limits = c(-55, 55)) +
  labs(title = "Political alignment (2020)") + theme_map()
q2 <- ggplot() + map_layer(mn, RPL_THEMES) + seq_scale("SVI", colours = seq_violet) +
  labs(title = "Social Vulnerability Index") + theme_map()
q3 <- ggplot() + map_layer(mn, Temp) + seq_scale("°C", colours = seq_orange) +
  labs(title = "Mean 2 m temperature (2020)") + theme_map()
save_fig(q1 | q2 | q3, "mn_covariates", 11, 4.4)

# ---- Global Moran's I on the SIR (corrected) --------------------------------
gm_sir   <- moran.test(mn$SIR, lw, alternative = "greater")
gm_y     <- moran.test(mn$y, lw, alternative = "greater")
mc_sir   <- moran.mc(mn$SIR, lw, nsim = 9999, alternative = "greater")
ebi      <- EBImoran.mc(mn$y, mn$E, lw, nsim = 9999, alternative = "greater")
results$moran <- list(
  sir = list(I = num(gm_sir$estimate[1], 4), EI = num(gm_sir$estimate[2], 4),
             z = num(gm_sir$statistic, 2), p = signif(gm_sir$p.value, 2),
             mc_p = num(mc_sir$p.value, 4), kurtosis = num(moments::kurtosis(mn$SIR), 2)),
  counts_original = list(I = num(gm_y$estimate[1], 4), z = num(gm_y$statistic, 2)),
  ebi = list(I = num(ebi$statistic, 4), p = num(ebi$p.value, 4)))

p <- ggplot(data.frame(I = mc_sir$res[-length(mc_sir$res)]), aes(I)) +
  geom_histogram(bins = 50, fill = "#9dc8f7", colour = surface, linewidth = 0.3) +
  geom_vline(xintercept = mc_sir$statistic, colour = "#c62f30", linewidth = 0.8) +
  annotate("text", x = mc_sir$statistic, y = Inf, vjust = 1.5, hjust = 1.05, size = 3.2,
           family = base_family, colour = ink,
           label = sprintf("Observed I = %.3f", mc_sir$statistic)) +
  labs(title = "Monte Carlo permutation test (9,999 permutations)",
       subtitle = "Moran's I of the SIR under random relabelling of counties",
       x = "Simulated Moran's I", y = "Frequency") + theme_site()
save_fig(p, "moran_mc", 6, 3.8)

# ---- Moran scatter plot on standardised SIR ---------------------------------
z   <- as.numeric(scale(mn$SIR))
lz  <- lag.listw(lw, z)
lm_sir <- localmoran(mn$SIR, lw, alternative = "two.sided")
quad <- as.character(attr(lm_sir, "quadr")$mean)
pval <- lm_sir[, 5]
mn$lisa <- ifelse(pval < 0.05, quad, "Not significant")
mn$lisa <- factor(mn$lisa, levels = names(lisa_pal))
mn$Ii   <- lm_sir[, "Ii"]
sc <- data.frame(county = mn$county_nam, z = z, lz = lz, lisa = mn$lisa)
lab_ids <- with(sc, lisa != "Not significant" | county %in% c("Hennepin", "Ramsey") |
                  abs(z) > 2)
p <- ggplot(sc, aes(z, lz)) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3, linetype = 3) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.3, linetype = 3) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = ink, linewidth = 0.6) +
  geom_point(aes(fill = lisa), shape = 21, size = 2.6, colour = surface, stroke = 0.4) +
  geom_text_repel(data = sc[lab_ids, ], aes(label = county), size = 2.6, colour = ink2,
                  family = base_family, max.overlaps = 30, seed = 1, min.segment.length = 0.2) +
  scale_fill_manual(values = lisa_pal, name = "LISA (p < 0.05)", drop = TRUE) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.8, size = 3.2, colour = ink,
           family = base_family, label = sprintf("slope = Moran's I = %.3f", gm_sir$estimate[1])) +
  labs(title = "Moran scatter plot of the SIR",
       x = "Standardised SIR", y = "Spatial lag of standardised SIR") +
  theme_site(legend.position = "right")
save_fig(p, "moran_scatter_sir", 7.2, 5)

# ---- LISA maps: corrected (SIR) next to original (counts) -------------------
lm_y <- localmoran(mn$y, lw, alternative = "two.sided")
mn$lisa_y <- factor(ifelse(lm_y[, 5] < 0.05, as.character(attr(lm_y, "quadr")$mean), "Not significant"),
                    levels = names(lisa_pal))
r1 <- ggplot() + geom_sf(data = mn, aes(fill = lisa_y), linewidth = 0.15, colour = "#ffffff") +
  scale_fill_manual(values = lisa_pal, drop = FALSE, guide = "none") +
  labs(title = "Original: raw counts Y", subtitle = "Picks out population, not risk") + theme_map()
r2 <- ggplot() + geom_sf(data = mn, aes(fill = lisa), linewidth = 0.15, colour = "#ffffff") +
  scale_fill_manual(values = lisa_pal, drop = TRUE, name = "LISA cluster\n(two-sided p < 0.05)") +
  labs(title = "Corrected: SIR = Y / E", subtitle = "Clusters of elevated / reduced relative risk") +
  theme_map()
save_fig(r1 | r2, "lisa_compare", 9, 4.8)

lisa_tab <- data.frame(county = mn$county_nam, SIR = num(mn$SIR, 2), Ii = num(mn$Ii, 3),
                       p = signif(pval, 2), cluster = as.character(mn$lisa))
lisa_tab <- lisa_tab[lisa_tab$cluster != "Not significant", ]
lisa_tab <- lisa_tab[order(lisa_tab$cluster, -lisa_tab$SIR), ]
results$lisa <- list(table = lisa_tab,
                     counts = as.list(table(as.character(mn$lisa))),
                     hennepin_ramsey_sir = num(mn$SIR[mn$county_nam %in% c("Hennepin", "Ramsey")], 2),
                     n_sig_fdr = sum(p.adjust(pval, "BH") < 0.05),
                     sig_fdr = mn$county_nam[p.adjust(pval, "BH") < 0.05],
                     orig_HH = sort(mn$county_nam[mn$lisa_y == "High-High"]),
                     sir_range = num(range(mn$SIR), 2), sir_mean = num(mean(mn$SIR), 2))

# =============================================================================
# BYM2 MODELS (INLA) ON MINNESOTA DATA
# =============================================================================
fit_bym2 <- function(x1) {
  D <- list(ID = 1:87, Y = mn$y, E = mn$E, X1 = as.numeric(scale(x1)),
            X2 = as.numeric(scale(mn$RPL_THEMES)))
  inla(Y ~ 1 + X1 + X2 + offset(log(E)) +
         f(ID, model = "bym2", graph = W, scale.model = TRUE, constr = TRUE),
       data = D, family = "poisson",
       control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
       control.predictor = list(compute = TRUE))
}
m1 <- fit_bym2(mn$Margin)
m2 <- fit_bym2(mn$Temp)
tab_inla <- function(m, x1name) {
  fx <- m$summary.fixed; hy <- m$summary.hyperpar
  data.frame(term = c("Intercept (β₀)", paste0(x1name, " (β₁)"), "SVI (β₂)", "Precision τ", "Mixing φ_mix"),
             mean = num(c(fx$mean, hy$mean)), sd = num(c(fx$sd, hy$sd)),
             lo = num(c(fx$`0.025quant`, hy$`0.025quant`)), hi = num(c(fx$`0.975quant`, hy$`0.975quant`)),
             RR = c(num(exp(fx$mean)), NA, NA))
}
crit <- function(m) c(LPML = num(sum(log(m$cpo$cpo)), 2), DIC = num(m$dic$dic, 2),
                      pD = num(m$dic$p.eff, 2), WAIC = num(m$waic$waic, 2), pW = num(m$waic$p.eff, 2))
results$bym2 <- list(m1 = tab_inla(m1, "Margin"), m2 = tab_inla(m2, "Temp"),
                     crit = data.frame(criterion = c("LPML", "DIC", "DIC p_eff", "WAIC", "WAIC p_eff"),
                                       m1 = unname(crit(m1)), m2 = unname(crit(m2))))

# Decomposition of the BYM2 effect (Model 1)
tau <- m1$summary.hyperpar["Precision for ID", "mean"]
phm <- m1$summary.hyperpar["Phi for ID", "mean"]
mn$bym   <- m1$summary.random$ID[1:87, "mean"]
mn$besag <- m1$summary.random$ID[88:174, "mean"]
mn$iid   <- (mn$bym * sqrt(tau) - mn$besag * sqrt(phm)) / sqrt(1 - phm)
dmap <- function(v, ttl, leg) {
  lim <- max(abs(mn[[v]]))
  ggplot() + geom_sf(data = mn, aes(fill = .data[[v]]), linewidth = 0.15, colour = "#ffffff") +
    div_scale(leg, lim) + labs(title = ttl) + theme_map()
}
save_fig(dmap("bym", "Total effect φ", "φ") | dmap("besag", "Structured γ* (Besag)", "γ*") |
           dmap("iid", "Unstructured ν (iid)", "ν"), "bym2_decomposition", 11, 4.4)

# Fitted values, uncertainty and residuals (Model 1)
mn$fit  <- round(m1$summary.fitted.values$mean)
mn$fsd  <- m1$summary.fitted.values$sd
mn$res  <- mn$fit - mn$y
mn$rr   <- m1$summary.fitted.values$mean / mn$E
f1 <- ggplot() + map_layer(mn, fit) + seq_scale("Cases", trans = "log10", labels = label_comma()) +
  labs(title = "Predicted cases") + theme_map()
f2 <- ggplot() + map_layer(mn, fsd) + seq_scale("SD", trans = "log10", labels = label_comma(), colours = seq_teal) +
  labs(title = "Posterior SD of prediction") + theme_map()
lim <- max(abs(mn$res))
f3 <- ggplot() + map_layer(mn, res) + div_scale("Ŷ − Y", lim) +
  labs(title = "Residuals") + theme_map()
f4 <- ggplot() + map_layer(mn, rr) +
  scale_fill_gradientn(name = "RR", colours = div_pal, trans = "log",
                       limits = c(1 / 2.7, 2.7), breaks = c(0.5, 1, 2), oob = squish) +
  labs(title = "Smoothed relative risk", subtitle = "posterior mean of θ = μ / E") + theme_map()
save_fig((f1 | f2) / (f3 | f4), "bym2_fit", 8.5, 8.8)
results$bym2_resid <- list(max_abs = max(abs(mn$res)), mean_abs = num(mean(abs(mn$res)), 1))
results$rr_top <- head(data.frame(county = mn$county_nam, rr = num(mn$rr, 2))[order(-mn$rr), ], 5)

writeLines(toJSON(results, auto_unbox = TRUE, pretty = TRUE, dataframe = "rows", na = "null"),
           file.path(out_dat, "results.json"))
cat("Done. Figures in", out_fig, "\n")
