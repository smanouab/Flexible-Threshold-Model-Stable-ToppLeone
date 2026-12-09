## ================================================================
##  Comparaison GPD et Stable 
##  Modele splicé : corps TLE (m, theta) sous u*, queue GPD (sigma, xi) au-dessus.
##  p profile par CONTINUITE de la densite au seuil, avec le hasard GPD h_T(u)=1/sigma.
## ================================================================

# source("helpers.R")
#source("estimation.R")  


## -- log-densite conditionnelle de la queue GPD sur (u, +Inf) : g(x - u) --
log_g_gpd <- function(x, u, sigma, xi) {
  y <- (x - u) / sigma
  if (abs(xi) < 1e-8) return(-log(sigma) - y)             # limite exponentielle (xi -> 0)
  a <- 1 + xi * y
  ifelse(a > 0, -log(sigma) - (1/xi + 1) * log(pmax(a, 1e-300)), -Inf)  # -Inf hors support
}

## -- p profile par continuite pour la queue GPD --
## continuite : p * h_B(u) = (1 - p) * h_T(u), avec h_T(u) = g(0)/1 = 1/sigma.
## => d = log h_B(u) + log(sigma) = log h_B - log h_T ; p = sigmoid(-d).
log_profile_p_gpd <- function(u, m, theta, sigma, xi) {
  loghB <- log(m) + log(theta) - theta * u - log1p(-exp(-theta * u))   # log du hasard inverse du corps
  d <- loghB + log(sigma)
  if (!is.finite(d)) return(c(log_p = NA_real_, log_1mp = NA_real_))
  c(log_p = log_sigmoid(-d), log_1mp = log_sigmoid(d))
}

## -- MLE GPD sur les depassements y > 0 : sert d'INITIALISATION de la queue --
gpd_fit <- function(y) {
  nll <- function(par) { xi <- par[1]; s <- exp(par[2]); z <- 1 + xi * y / s
  if (any(z <= 0)) return(1e10)
  if (abs(xi) < 1e-6) return(length(y) * par[2] + sum(y) / s)
  length(y) * par[2] + (1/xi + 1) * sum(log(z)) }
  o <- optim(c(0.3, log(mean(y))), nll, method = "Nelder-Mead",
             control = list(reltol = 1e-10, maxit = 5000))
  c(sigma = exp(o$par[2]), xi = o$par[1])
}

## ================================================================
##  Un ajustement a partir d'un depart eta0 = (u, m, theta, sigma, xi)
## ================================================================
EmAlgo_gpd <- function(x, eta0, max_iter = 150, tol = 1e-6, verbose = FALSE) {
  n <- length(x)
  
  ## log-vraisemblance de classification (p profile), partition induite par u
  CL_at <- function(eta) {
    u_<-eta[1]; m_<-eta[2]; th_<-eta[3]; s_<-eta[4]; xi_<-eta[5]
    if (u_<=0 || m_<=0 || th_<=0 || s_<=0) return(-Inf)
    lp <- log_profile_p_gpd(u_, m_, th_, s_, xi_)
    if (any(!is.finite(lp))) return(-Inf)
    idxB <- x < u_; nB <- sum(idxB); nT <- n - nB
    if (nB < 5 || nT < 5) return(-Inf)
    FB_u <- max(FB(u_, m_, th_), 1e-300)
    as.numeric(nB*lp["log_p"]   + sum(log(pmax(fB(x[idxB], m_, th_), 1e-300))) - nB*log(FB_u) +
                 nT*lp["log_1mp"] + sum(log_g_gpd(x[!idxB], u_, s_, xi_)))
  }
  
  ## CM-step 1 : partition (x_body, x_tail) FIXEE ; u reste libre, borne a I^(t)
  negQ_join1 <- function(pars, x_body, x_tail) {
    u_<-pars[1]; m_<-pars[2]; th_<-pars[3]; s_<-pars[4]; xi_<-pars[5]
    if (u_<=0 || m_<=0 || th_<=0 || s_<=0) return(1e10)
    lp <- log_profile_p_gpd(u_, m_, th_, s_, xi_)
    if (any(!is.finite(lp))) return(1e10)
    n1 <- length(x_body); n2 <- length(x_tail)
    FB_u <- max(FB(u_, m_, th_), 1e-300)
    Q1 <- n1*lp["log_p"]   + sum(log(pmax(fB(x_body, m_, th_), 1e-300))) - n1*log(FB_u)
    Q2 <- n2*lp["log_1mp"] + sum(log_g_gpd(x_tail, u_, s_, xi_))
    val <- as.numeric(Q1 + Q2); if (!is.finite(val)) 1e10 else -val
  }
  
  ## CM-step 2 : (m, theta, sigma, xi) fixes, recherche globale de u sur [Q05, Q95]
  CM_step2 <- function(m_, th_, s_, xi_, u_lo, u_hi) {
    obj <- function(u) -CL_at(c(u, m_, th_, s_, xi_))
    r <- tryCatch(optimize(obj, c(u_lo, u_hi), tol = 1e-10), error = function(e) NULL)
    if (is.null(r)) NULL else list(u = r$minimum, CL = -r$objective)
  }
  
  ## initialisation et bornes
  eta  <- as.numeric(eta0)
  u_lo <- as.numeric(quantile(x, 0.05)); u_hi <- as.numeric(quantile(x, 0.95))
  lower_b <- c(u_lo, 1e-4, 1e-8, 1e-3, -0.4)        # u, m, theta, sigma, xi
  upper_b <- c(u_hi, 50,   50,   1e9,  0.95)        # xi < 1 (moyenne finie) impose par 0.95
  eta <- pmin(pmax(eta, lower_b), upper_b)
  CL_prev <- CL_at(eta); converged <- FALSE
  
  for (iter in 1:max_iter) {
    u_cur  <- eta[1]; x_body <- x[x < u_cur]; x_tail <- x[x >= u_cur]
    if (length(x_body) < 5 || length(x_tail) < 5) break
    I_lo <- max(u_lo, max(x_body)); I_hi <- min(u_hi, min(x_tail))      # cellule de compatibilite
    lower1 <- c(I_lo, lower_b[2:5]); upper1 <- c(I_hi, upper_b[2:5])
    eta_start <- pmin(pmax(eta, lower1), upper1)
    o1 <- tryCatch(nlminb(eta_start, negQ_join1, x_body = x_body, x_tail = x_tail,
                          lower = lower1, upper = upper1, control = list(iter.max = 1000, rel.tol = 1e-10)),
                   error = function(e) list(par = eta_start))
    e1 <- o1$par
    s2 <- CM_step2(e1[2], e1[3], e1[4], e1[5], u_lo, u_hi); if (is.null(s2)) break
    eta_new <- c(s2$u, e1[2:5]); CL_new <- s2$CL
    if (verbose) cat(sprintf("it %3d | u*=%10.2f | CL=%.4f | dCL=%.3e\n", iter, eta_new[1], CL_new, CL_new - CL_prev))
    if (CL_new < CL_prev - 1e-8) { converged <- TRUE; break }                       # garde d'ascension
    if (abs(CL_new - CL_prev) < tol) { converged <- TRUE; eta <- eta_new; CL_prev <- CL_new; break }
    eta <- eta_new; CL_prev <- CL_new
  }
  names(eta) <- c("ustar", "m", "theta", "sigma", "xi")
  p_hat <- exp(log_profile_p_gpd(eta["ustar"], eta["m"], eta["theta"], eta["sigma"], eta["xi"])["log_p"])
  list(estimates = eta, p = mean(x < eta["ustar"]), p_hat = unname(p_hat),
       CL_final = CL_prev, n_iter = iter, converged = converged)
}

## ================================================================
##  Multi-start : corps init = moments conditionnels (TLE), queue init = MLE GPD
## ================================================================
EmAlgo_gpd_global <- function(x, p_grid = seq(0.1, 0.9, 0.05), mc.cores = 1) {
  one <- function(pin) {
    q0  <- as.numeric(quantile(x, pin))
    thB <- tryCatch(init_body(x, pin), error = function(e) NULL)       # (m, theta) : inchange vs stable
    if (is.null(thB)) return(NULL)
    y <- x[x > q0] - q0; if (length(y) < 5) return(NULL)
    thT <- tryCatch(gpd_fit(y), error = function(e) NULL)              # (sigma, xi) : MLE GPD des depassements
    if (is.null(thT)) return(NULL)
    eta0 <- c(q0, as.numeric(thB["m"]), as.numeric(thB["theta"]), unname(thT["sigma"]), unname(thT["xi"]))
    tryCatch(EmAlgo_gpd(x, eta0 = eta0), error = function(e) NULL)
  }
  fits <- if (mc.cores > 1) parallel::mclapply(p_grid, one, mc.cores = mc.cores) else lapply(p_grid, one)
  cl <- sapply(fits, function(f) if (is.null(f)) -Inf else f$CL_final)
  best <- fits[[which.max(cl)]]
  best$multistart_diag <- cbind(p_init = p_grid, CL_final = cl,
                                ustar = sapply(fits, function(f) if (is.null(f)) NA else unname(f$estimates["ustar"])))
  best
}

## quantile GPD : exces y tel que G(y) = pt   (inverse de la repartition GPD)
gpd_q <- function(pt, xi, s) if (abs(xi) < 1e-6) -s * log(1 - pt) else (s / xi) * ((1 - pt)^(-xi) - 1)

## quantile conditionnel stable : x tel que P(X <= x | X > u) = pt
stab_q <- function(pt, u, al, ga, ze) {
  FTu <- FT(u, al, ga, ze)
  qEstable(FTu + pt * (1 - FTu), setParam(al, location = ze, logscale = log(ga), pm = 0))
}

## superquantile stable : SQ = q + int_q^Inf S(x) dx / S(q)
## (S = 1 - F_T ; les constantes du splice se simplifient dans le rapport)
SQ_stab <- function(q, al, ga, ze) {
  S <- function(x) 1 - FT(x, al, ga, ze)
  I <- tryCatch(integrate(S, q, Inf, rel.tol = 1e-6)$value,
                error = function(e) integrate(S, q, q + 200 * ga, rel.tol = 1e-6, subdivisions = 600)$value)
  q + I / max(S(q), 1e-300)
}

## -- une vague : x = donnees, es = estimation stable, eg = estimation GPD --
qsq_wave <- function(x, es, eg, levels = c(0.95, 0.99)) {
  us <- unname(es["ustar"]); pts <- mean(x < us)     # p empirique, decomposition stable
  ug <- unname(eg["ustar"]); ptg <- mean(x < ug)     # p empirique, decomposition GPD
  for (p in levels) {
    qe  <- as.numeric(quantile(x, p, type = 1)); SQe <- mean(x[x > qe])              # empirique
    pt_s <- (p - pts) / (1 - pts)                                                    # niveau conditionnel (stable)
    qs  <- stab_q(pt_s, us, es["alpha"], es["gamma"], es["zeta"]); SQs <- SQ_stab(qs, es["alpha"], es["gamma"], es["zeta"])
    pt_g <- (p - ptg) / (1 - ptg)                                                    # niveau conditionnel (GPD)
    qg  <- ug + gpd_q(pt_g, eg["xi"], eg["sigma"]); SQg <- qg + (eg["sigma"] + eg["xi"] * (qg - ug)) / (1 - eg["xi"])
    cat(sprintf("  Q_%.2f : emp=%.0f stab=%.0f GPD=%.0f | SQ_%.2f : emp=%.0f stab=%.0f GPD=%.0f\n",
                p, qe, unname(qs), unname(qg), p, SQe, unname(SQs), unname(SQg)))
  }
}

## ================================================================
##  application_gpd.R  --  Section 5.3 : comparaison stable vs GPD, 
##  Quantiles Q_p et superquantiles SQ_p du modele splice, par vague.
##
##  chaque modele (corps TLE + queue) est ajuste par le MEME
##  algorithme alterne a maximisation (multi-start sur grille fine p0),
##  et selectionne SON PROPRE seuil u*. Tout est DETERMINISTE :
##

##  La queue stable est DEJA estimee (vecteur es : ustar,m,theta,alpha,gamma,zeta) ;
##  la queue GPD est fournie par EmAlgo_gpd (vecteur eg : ustar,m,theta,sigma,xi).

##  Prerequis dans le repertoire courant :
##  Estimation.R, helpers.R, 
##  list_inc.csv, mid_inc.csv, end_inc.csv  (une colonne "x"). Si les données ne sont pas
##  encore importés, désactiver le code d'importation qui suit.
## ================================================================


# listing_data <- read_csv("../data/listing_data_tidy.csv")
# midline_data <- read_csv('../data/midline_data_tidy.csv')
# endline_data <- read_csv('../data/endline_data_tidy.csv')
# 
# listing_income = listing_data$lis_e34
# mid_inc = midline_data$mid_g17
# mid_inc <- mid_inc[mid_inc > 0]
# end_inc = endline_data$end_G17
# end_inc <- end_inc[end_inc > 0]

es_2014 <- readRDS("../results/fitg_list.rds")$fit$estimates   # stable estimates (ustar,m,theta,alpha,gamma,zeta)
es_2015 <- readRDS("../results/fitg_mid.rds")$fit$estimates
es_2016 <- readRDS("../results/fitg_end.rds")$fit$estimates


eg_2014 <- EmAlgo_gpd_global(listing_income, p_grid = seq(0.1, 0.9, 0.05))$estimates
eg_2015 <- EmAlgo_gpd_global(mid_inc,        p_grid = seq(0.1, 0.9, 0.05))$estimates
eg_2016 <- EmAlgo_gpd_global(end_inc,        p_grid = seq(0.1, 0.9, 0.05))$estimates

cat("2014:\n"); qsq_wave(listing_income, es_2014, eg_2014)
cat("2015:\n"); qsq_wave(mid_inc,        es_2015, eg_2015)
cat("2016:\n"); qsq_wave(end_inc,        es_2016, eg_2016)
