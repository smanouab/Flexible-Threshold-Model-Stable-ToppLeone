###############################################################################
# Application aux données réelles
#
# NOTE : A CHARGER AVANT helpers.R et thereshold_model_estimation.R
# 
#   source("helpers.R")
###############################################################################

library(tidyverse)
library(survival)
library(goftest)
library(FMStable)
library(parallel)


listing_data <- read_csv("../data/listing_data_tidy.csv")
midline_data <- read_csv('../data/midline_data_tidy.csv')
endline_data <- read_csv('../data/endline_data_tidy.csv')

listing_income = listing_data$lis_e34
mid_inc = midline_data$mid_g17
mid_inc <- mid_inc[mid_inc > 0]
end_inc = endline_data$end_G17
end_inc <- end_inc[end_inc > 0]

list_estim <- EmAlgo_global(listing_income, mc.cores = 1)
mid_estim  <- EmAlgo_global(mid_inc,        mc.cores = 1)
end_estim  <- EmAlgo_global(end_inc,        mc.cores = 1)

list_estim
mid_estim
end_estim

make_theta_hat <- function(fit) {
  e <- fit$estimates
  c(ustar=unname(e["ustar"]), p=unname(fit$p_prof), m=unname(e["m"]), theta=unname(e["theta"]),
    alpha=unname(e["alpha"]), gamma=unname(e["gamma"]), zeta=unname(e["zeta"]))
}
list_pars <- make_theta_hat(list_estim)
mid_pars  <- make_theta_hat(mid_estim)
end_pars  <- make_theta_hat(end_estim)

## Enregistrement des estimations
saveRDS(list_estim, "../results/fitg_list.rds")
saveRDS(mid_estim, "../results/fitg_mid.rds")
saveRDS(end_estim, "../results/fitg_end.rds")

#==========================================================================
#Performance=========================================================
#==========================================================================

compute_criteria <- function(logLik, b, n) {
  # b = nbre de paramètres
  AIC  <- -2 * logLik + 2 * b
  BIC  <- -2 * logLik + log(n) * b
  AICc <- AIC + (2*b*(b+1))/(n-b-1)
  HQIC <- -2 * logLik + 2 * log(log(n)) * b
  
  return(c(AIC,BIC,AICc,HQIC))
}

ks_stat <- function(x, pars) {
  suppressWarnings(
    ks.test(x, "ptlestable",
            ustar = pars["ustar"], p=pars["p"], m=pars["m"], theta=pars["theta"],
            alpha=pars["alpha"], gamma=pars["gamma"], zeta=pars["zeta"])$statistic
  )
}


boot_ks_pvalue <- function(x, theta_hat, B = 1000, seed = 2026, mc.cores = 1) {
  x <- x[is.finite(x) & x > 0]
  n <- length(x)
  D_obs <- ks_stat(x, theta_hat)
  
  eta0 <- c(theta_hat["ustar"], theta_hat["m"], theta_hat["theta"],
            theta_hat["alpha"], theta_hat["gamma"], theta_hat["zeta"])
  
  set.seed(unname(seed))
  seeds <- sample.int(1e6, B)
  
  one_rep <- function(b) {
    set.seed(seeds[b])
    tryCatch({
      xb  <- rtlestable(n, theta_hat)
      fit <- EmAlgo(xb, eta0 = eta0, verbose = FALSE)      # WARM-START
      e   <- fit$estimates
      pb  <- c(ustar=unname(e["ustar"]), p=unname(fit$p), m=unname(e["m"]),
               theta=unname(e["theta"]), alpha=unname(e["alpha"]),
               gamma=unname(e["gamma"]), zeta=unname(e["zeta"]))
      ks_stat(xb, pb)
    }, error = function(err) NA_real_)
  }
  
  D_b <- if (mc.cores > 1) unlist(mclapply(seq_len(B), one_rep, mc.cores = mc.cores))
  else                sapply(seq_len(B), one_rep)
  
  ok <- is.finite(D_b)
  list(D_obs    = unname(D_obs),
       p_value  = mean(D_b[ok] >= D_obs),
       n_exceed = sum(D_b[ok] >= D_obs),
       B_ok     = sum(ok),
       n_fail   = sum(!ok),
       D_b      = D_b,
       seed     = unname(seed))
}


#==================================================================================
#Qualité d'ajustement==============================================================
#==================================================================================

size_list = length(listing_income)
size_mid = length(mid_inc)
size_end = length(end_inc)

list_perf <- compute_criteria(list_estim$CL_final,6,size_list)
list_perf
mid_perf <- compute_criteria(mid_estim$CL_final,6,size_mid)
mid_perf
end_perf <- compute_criteria(end_estim$CL_final,6,size_end)
end_perf

# AD : goftest::ad.test(..., estimated = TRUE)  -> set.seed (Braun est aléatoire)

## ---- 2014 ----
boot_list <- boot_ks_pvalue(listing_income, list_pars, B = 1000,
                            seed = 2014, mc.cores = 1)
ad_list <- goftest::ad.test(listing_income, "ptlestable",
                            ustar = list_pars["ustar"], p = list_pars["p"],
                            m = list_pars["m"], theta = list_pars["theta"],
                            alpha = list_pars["alpha"], gamma = list_pars["gamma"],
                            zeta = list_pars["zeta"], estimated = TRUE)
cat(sprintf("KS 2014 : D_obs=%.5f  p=%.4f  (%d/%d dépassements, %d échecs)\n",
            boot_list$D_obs, boot_list$p_value, boot_list$n_exceed, boot_list$B_ok, boot_list$n_fail))
cat(sprintf("AD 2014 : A=%.5f  p=%.4f\n", ad_list$statistic, ad_list$p.value))

## ---- 2015 ----
boot_mid <- boot_ks_pvalue(mid_inc, mid_pars, B = 1000,
                           seed = 2015, mc.cores = 1)
ad_mid <- goftest::ad.test(mid_inc, "ptlestable",
                           ustar = mid_pars["ustar"], p = mid_pars["p"],
                           m = mid_pars["m"], theta = mid_pars["theta"],
                           alpha = mid_pars["alpha"], gamma = mid_pars["gamma"],
                           zeta = mid_pars["zeta"], estimated = TRUE)
cat(sprintf("KS 2015 : D_obs=%.5f  p=%.4f  (%d/%d dépassements, %d échecs)\n",
            boot_mid$D_obs, boot_mid$p_value, boot_mid$n_exceed, boot_mid$B_ok, boot_mid$n_fail))
cat(sprintf("AD 2015 : A=%.5f  p=%.4f\n", ad_mid$statistic, ad_mid$p.value))

## ---- 2016 ----
boot_end <- boot_ks_pvalue(end_inc, end_pars, B = 1000,
                           seed = 2016, mc.cores = 1)

ad_end <- goftest::ad.test(end_inc, "ptlestable",
                           ustar = end_pars["ustar"], p = end_pars["p"],
                           m = end_pars["m"], theta = end_pars["theta"],
                           alpha = end_pars["alpha"], gamma = end_pars["gamma"],
                           zeta = end_pars["zeta"], estimated = TRUE)
cat(sprintf("KS 2016 : D_obs=%.5f  p=%.4f  (%d/%d dépassements, %d échecs)\n",
            boot_end$D_obs, boot_end$p_value, boot_end$n_exceed, boot_end$B_ok, boot_end$n_fail))
cat(sprintf("AD 2016 : A=%.5f  p=%.4f\n", ad_end$statistic, ad_end$p.value))




#==================================================================================
#Diagnostic graphique==============================================================
#==================================================================================

qtlestable <- function(probs, ustar, p, m, theta, alpha, gamma, zeta) {
  FB_u <- (1 - exp(-theta * ustar))^m
  FT_u <- FMStable::pEstable(ustar,
                             FMStable::setParam(alpha=alpha, location=zeta, logscale=log(gamma), pm=0))
  ST_u <- 1 - FT_u
  sapply(probs, function(u) {
    if (u <= 0) return(0); if (u >= 1) return(Inf)
    if (u <= p) {
      v <- u * FB_u / p; v <- pmin(pmax(v, 1e-15), 1 - 1e-15)
      -(1/theta) * log(1 - v^(1/m))
    } else {
      v <- FT_u + (u - p) * ST_u / (1 - p); v <- pmin(pmax(v, 1e-15), 1 - 1e-15)
      suppressWarnings(FMStable::qEstable(v,
                                          FMStable::setParam(alpha=alpha, location=zeta, logscale=log(gamma), pm=0)))
    }
  })
}

diagnostic_plots <- function(x, pars,
                             conf_level = 0.95) {
  
  n  <- length(x)
  xs <- sort(x)
  
  # Probabilités empiriques (Hazen, évite 0 et 1)
  p_emp <- (seq_len(n) - 0.5) / n
  
  # CDF théorique aux points empiriques (pour PP-plot) 
  p_theo <- ptlestable(xs,
                       ustar = pars$ustar, p     = pars$p,
                       m     = pars$m,     theta = pars$theta,
                       alpha = pars$alpha, gamma = pars$gamma,
                       zeta = pars$zeta)
  
  # ── Quantiles théoriques (pour QQ-plot) ───────────────────────
  q_theo <- qtlestable(p_emp,
                       ustar = pars$ustar, p     = pars$p,
                       m     = pars$m,     theta = pars$theta,
                       alpha = pars$alpha, gamma = pars$gamma,
                       zeta = pars$zeta)
  
  # ── Bandes de confiance Kolmogorov-Smirnov (niveau conf_level) ─
  # Basées sur l'approximation de la loi limite de l'ECDF
  epsilon   <- sqrt(-log((1 - conf_level) / 2) / (2 * n))
  p_lo      <- pmax(p_emp - epsilon, 0)
  p_hi      <- pmin(p_emp + epsilon, 1)
  
  # Bandes QQ : inverser les bornes KS
  q_lo <- qtlestable(p_lo,
                     ustar=pars$ustar, p=pars$p, m=pars$m,
                     theta=pars$theta, alpha=pars$alpha,
                     gamma=pars$gamma, zeta =pars$zeta)
  q_hi <- qtlestable(p_hi,
                     ustar=pars$ustar, p=pars$p, m=pars$m,
                     theta=pars$theta, alpha=pars$alpha,
                     gamma=pars$gamma, zeta=pars$zeta)
  
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1.5))
  
  # ── PP-plot ────────────────────────────────────────────────────
  plot(p_emp, p_theo,
       xlab = "Empirical probability",
       ylab = "Theoretical probability",
       pch  = 16, cex = 0.5, col = "steelblue",
       xlim = c(0, 1), ylim = c(0, 1), asp = 1)
  polygon(c(0, 1, 1, 0),
          c(epsilon, 1, 1 - epsilon, 0),
          col = adjustcolor("gray70", alpha.f = 0.25),
          border = NA)
  abline(0, 1, col = "red", lwd = 1.5)
  # ── QQ-plot ────────────────────────────────────────────────────
  ok <- is.finite(q_theo) & is.finite(q_lo) & is.finite(q_hi)
  
  plot(q_theo[ok], xs[ok],
       xlab = "Theoretical quantiles",
       ylab = "Empirical quantiles",
       pch  = 16, cex = 0.5, col = "steelblue")
  polygon(c(q_lo[ok], rev(q_hi[ok])),
          c(xs[ok],   rev(xs[ok])),
          col    = adjustcolor("gray70", alpha.f = 0.25),
          border = NA)
  abline(0, 1, col = "red", lwd = 1.5)
  par(mfrow = c(1, 1))
}


mk_pars <- function(fit) {
  e <- fit$estimates
  list(ustar=unname(e["ustar"]), p=unname(fit$p_prof), m=unname(e["m"]), theta=unname(e["theta"]),
       alpha=unname(e["alpha"]), gamma=unname(e["gamma"]), zeta=unname(e["zeta"]))
}
params <- list(listing = mk_pars(list_estim),
               mid     = mk_pars(mid_estim),
               end     = mk_pars(end_estim))

datasets <- list(
  listing = listing_income,
  mid     = mid_inc,
  end     = end_inc
)

## Enregistrement des figures
for (nm in names(datasets)) {
  
  png(
    filename = paste0("diagnostic_", nm, ".png"),
    width = 1800,
    height = 900,
    res = 300
  )
  
  diagnostic_plots(
    x     = datasets[[nm]],
    pars  = params[[nm]]
  )
  
  dev.off()
}


## ================================================================
##  Erreurs-types bootstrap des estimations de la Table 8.
##
##  Bootstrap parametrique (meme principe que le bootstrap KS) :
##   - on simule depuis le modele ajuste Fb(.;eta_hat) (rtlestable),
##   - chaque echantillon est reajuste par le MEME algorithme alterne,
##     warm-starte en eta_hat (optimum global deja localise),
##   - la SE d'un parametre est l'ecart-type des reestimations.
##  Graines par replicat => strictement reproductible (serie ou parallele).
##  B : B=500 suffit pour des SE stables ; mettre B=1000 (valeur de la
##  Table 9) pour la version finale.
## ================================================================

boot_se <- function(x, theta_hat, B = 500, seed = 2026, mc.cores = 1) {
  x <- x[is.finite(x) & x > 0]; n <- length(x)
  eta0 <- c(theta_hat["ustar"], theta_hat["m"], theta_hat["theta"],
            theta_hat["alpha"], theta_hat["gamma"], theta_hat["zeta"])   # warm start
  set.seed(unname(seed)); seeds <- sample.int(1e6, B)                    # une graine par replicat
  one <- function(b) {
    set.seed(seeds[b])
    tryCatch({
      xb  <- rtlestable(n, theta_hat)                                    # echantillon bootstrap ~ modele ajuste
      fit <- EmAlgo(xb, eta0 = eta0)                                     # reajustement warm-start
      e   <- fit$estimates
      ph  <- exp(log_profile_p(e["ustar"], e["m"], e["theta"],
                               e["alpha"], e["gamma"], e["zeta"])["log_p"])  # p profile du replicat
      c(ustar = unname(e["ustar"]), m = unname(e["m"]), theta = unname(e["theta"]),
        alpha = unname(e["alpha"]), gamma = unname(e["gamma"]), zeta = unname(e["zeta"]),
        p_hat = unname(ph))
    }, error = function(err) rep(NA_real_, 7))
  }
  use_par <- mc.cores > 1 && .Platform$OS.type != "windows"
  M <- if (use_par) do.call(rbind, parallel::mclapply(seq_len(B), one, mc.cores = mc.cores))
  else            t(vapply(seq_len(B), one, numeric(7)))
  ok  <- stats::complete.cases(M)
  SE  <- apply(M[ok, , drop = FALSE], 2, sd)
  list(SE = SE, B = B, B_ok = sum(ok), n_fail = sum(!ok), seed = unname(seed))
}

## -- erreurs-types pour les trois vagues (depuis le fit courant de la Table 8) --
waves <- list("2014" = "../results/fitg_list.rds", "2015" = "../results/fitg_mid.rds", "2016" = "../results/fitg_end.rds")
B <- 500; MC <- 2
for (yr in names(waves)) {
  o <- readRDS(waves[[yr]]); e <- o$fit$estimates
  pb <- unname(exp(log_profile_p(e["ustar"], e["m"], e["theta"],
                                 e["alpha"], e["gamma"], e["zeta"])["log_p"]))
  theta_hat <- c(ustar = unname(e["ustar"]), p = pb, m = unname(e["m"]), theta = unname(e["theta"]),
                 alpha = unname(e["alpha"]), gamma = unname(e["gamma"]), zeta = unname(e["zeta"]))
  r <- boot_se(o$x, theta_hat, B = B, seed = 2026, mc.cores = MC)
  cat(sprintf("\n== %s ==  B=%d  B_ok=%d  n_fail=%d\n", yr, r$B, r$B_ok, r$n_fail))
  cat(sprintf("   SE: u*=%.0f  m=%.3f  theta=%.2e  alpha=%.3f  gamma=%.0f  zeta=%.0f  p_hat=%.4f\n",
              r$SE["ustar"], r$SE["m"], r$SE["theta"], r$SE["alpha"], r$SE["gamma"], r$SE["zeta"], r$SE["p_hat"]))
}
