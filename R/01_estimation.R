library(FMStable)
library(statmod)
library(parallel)
## =====================================================================
## 1. Densites, fonctions de repartition, et fonctions de score
## =====================================================================

# Corps : Topp-Leone exponentielle, parametres (m,theta)
fB <- function(x, m, theta) m * theta * exp(-theta*x) * (1 - exp(-theta*x))^(m-1)
FB <- function(x, m, theta) (1 - exp(-theta*x))^m
qB <- function(u, m, theta) -(1/theta) * log(1 - u^(1/m))

# Queue : loi stable (parametrisation S0 de Nolan), parametres (alpha,gamma,zeta)
fT <- function(x, alpha, gam, zeta)
  FMStable::dEstable(x, setParam(alpha=alpha, location=zeta, logscale=log(gam), pm=0))
FT <- function(x, alpha, gam, zeta)
  FMStable::pEstable(x, setParam(alpha=alpha, location=zeta, logscale=log(gam), pm=0))


log_sigmoid <- function(z) ifelse(z >= 0, -log1p(exp(-z)), z - log1p(exp(z)))


log_profile_p <- function(u, m, theta, alpha, gam, zeta) {
  # retourne log(p) et log(1-p)
  u<-unname(u); m<-unname(m); theta<-unname(theta)
  alpha<-unname(alpha); gam<-unname(gam); zeta<-unname(zeta)
  fB_val <- fB(u, m, theta); FB_val <- FB(u, m, theta)
  fT_val <- fT(u, alpha, gam, zeta); FT_val <- FT(u, alpha, gam, zeta)
  log_hB <- log(fB_val) - log(pmax(FB_val, 1e-300))
  log_hT <- log(fT_val) - log(pmax(1 - FT_val, 1e-300))
  if(!is.finite(log_hB) || !is.finite(log_hT)) return(c(log_p=NA_real_, log_1mp=NA_real_))
  d <- log_hB - log_hT
  c(log_p = log_sigmoid(-d), log_1mp = log_sigmoid(d))
}


hB_fn <- function(u,m,theta) fB(u,m,theta)/pmax(FB(u,m,theta),1e-300)
hT_fn <- function(u,alpha,gam,zeta) fT(u,alpha,gam,zeta)/pmax(1-FT(u,alpha,gam,zeta),1e-300)

find_ustar_local <- function(p, m, theta, alpha, gam, zeta) {
  g <- function(u) {
    hb <- tryCatch(hB_fn(u,m,theta), error=function(e) NA_real_)
    ht <- tryCatch(hT_fn(u,alpha,gam,zeta), error=function(e) NA_real_)
    if(!is.finite(hb) || !is.finite(ht)) return(NA_real_)
    p*hb - (1-p)*ht
  }
  mode_B <- if(m > 1) log(m)/theta else 0
  upper_u <- max(1e7, mode_B*20, zeta)
  tryCatch(uniroot(g, lower=0.01, upper=upper_u, tol=1e-10)$root, error=function(e) NA_real_)
}

# Vraisemblance spliced "vraie" (p empirique), utilisee uniquement pour
# classer les 5 candidats d'initialisation entre eux.
loglik_spliced_true <- function(pars, x) {
  n <- length(x)
  u_<-pars[1]; m_<-pars[2]; th_<-pars[3]; al_<-pars[4]; ga_<-pars[5]; ze_<-pars[6]
  if(u_<=0||m_<=0||th_<=0||al_<=1||al_>=2||ga_<=0) return(-Inf)
  p_ <- mean(x<=u_); if(is.na(p_)||p_<=0||p_>=1) return(-Inf)
  FB_u<-max(FB(u_,m_,th_),1e-300); ST_u<-max(1-FT(u_,al_,ga_,ze_),1e-300)
  f_x<-numeric(n); idx1<-which(x<=u_); idx2<-which(x>u_)
  if(length(idx1)>0) f_x[idx1]<-p_*fB(x[idx1],m_,th_)/FB_u
  if(length(idx2)>0) f_x[idx2]<-(1-p_)*fT(x[idx2],al_,ga_,ze_)/ST_u
  ll <- sum(log(pmax(f_x,1e-300))); if(!is.finite(ll)) -Inf else ll
}

# Strategie multi-grille : 5 candidats p_init in {0.1,...,0.9}, chacun
# fournit (theta_B via moments incomplets, theta_T via quantile-superquantile
# et on retient le candidat de plus haute vraisemblance

run_multi_init <- function(x,verbose) {
  p_grids <- seq(0.1, 0.9, 0.2)
  init_log_lik <- numeric(length(p_grids)); init_pars <- vector("list", length(p_grids))
  for(i in seq_along(p_grids)) {
    init <- Em_init(x, p_init=p_grids[i], verbose=verbose)
    #ustar <- find_ustar_local(init[1],init[2],init[3],init[4],init[5],init[6])
    #if(is.na(ustar)) ustar <- as.numeric(quantile(x, init[1]))  # repli si uniroot echoue
    ustar <- as.numeric(quantile(x, init[1]))
    init_pars[[i]] <- c(ustar, init[2:6])
    init_log_lik[i] <- loglik_spliced_true(init_pars[[i]], x)
  }
  init_pars[[which.max(init_log_lik)]]
}


## =====================================================================
## 4. ALGORITHME PRINCIPAL -- CM-steps a support garanti
## =====================================================================


EmAlgo <- function(x, max_iter=150, tol=1e-6, eta0=NULL, verbose=FALSE) {
  n <- length(x)
  
  # ---- Log-vraisemblance de classification, p PROFILE (Eq. 3.18/3.22) 
  
  CL_at <- function(eta) {
    u_<-eta[1]; m_<-eta[2]; th_<-eta[3]; al_<-eta[4]; ga_<-eta[5]; ze_<-eta[6]
    if(u_<=0||m_<=0||th_<=0||al_<=1||al_>=2||ga_<=0) return(-Inf)
    lp <- log_profile_p(u_,m_,th_,al_,ga_,ze_)
    if(any(!is.finite(lp))) return(-Inf)
    idxB <- x<u_; nB <- sum(idxB); nT <- n-nB
    if(nB<5 || nT<5) return(-Inf)   # taille minimale de partition 
    FB_u<-max(FB(u_,m_,th_),1e-300); ST_u<-max(1-FT(u_,al_,ga_,ze_),1e-300)
    as.numeric(nB*lp["log_p"] + sum(log(pmax(fB(x[idxB],m_,th_),1e-300))) - nB*log(FB_u) +
                 nT*lp["log_1mp"] + sum(log(pmax(fT(x[!idxB],al_,ga_,ze_),1e-300))) - nT*log(ST_u))
  }
  
  # ---- Objectif du CM-step 1 : partition (x_body,x_tail) FIXEE, mais u
  #      reste une variable libre de l'optimisation (contrainte a I^(t) via
  #      les bornes lower/upper passees a nlminb, voir plus bas). ----
  negQ_join1 <- function(pars, x_body, x_tail) {
    u_<-pars[1]; m_<-pars[2]; th_<-pars[3]; al_<-pars[4]; ga_<-pars[5]; ze_<-pars[6]
    if(u_<=0||m_<=0||th_<=0||al_<=1||al_>=2||ga_<=0) return(1e10)
    lp <- log_profile_p(u_,m_,th_,al_,ga_,ze_)
    if(any(!is.finite(lp))) return(1e10)
    n1<-length(x_body); n2<-length(x_tail)
    FB_u<-max(FB(u_,m_,th_),1e-300); ST_u<-max(1-FT(u_,al_,ga_,ze_),1e-300)
    Q1 <- n1*lp["log_p"]   + sum(log(pmax(fB(x_body,m_,th_),1e-300))) - n1*log(FB_u)
    Q2 <- n2*lp["log_1mp"] + sum(log(pmax(fT(x_tail,al_,ga_,ze_),1e-300))) - n2*log(ST_u)
    val <- as.numeric(Q1+Q2); if(!is.finite(val)) 1e10 else -val
  }
  
  # ---- CM-step 2 : theta_B,theta_T fixes, recherche GLOBALE de u sur
  #      [Q_0.05, Q_0.95] (pas restreinte a I^(t)) ----
  CM_step2 <- function(m_,th_,al_,ga_,ze_, u_lo,u_hi) {
    obj <- function(u) -CL_at(c(u,m_,th_,al_,ga_,ze_))
    res <- tryCatch(optimize(obj, interval=c(u_lo,u_hi), tol=1e-10), error=function(e) NULL)
    if(is.null(res)) return(NULL)
    list(u=res$minimum, CL=-res$objective)
  }
  
  # ---- Initialisation ----
  best_init <- if (is.null(eta0)) run_multi_init(x, verbose) else eta0
  #print(best_init)
  eta <- c(as.numeric(best_init[1]), as.numeric(best_init[2:6]))
  u_lo <- as.numeric(quantile(x,0.05)); u_hi <- as.numeric(quantile(x,0.95))
  lower_b <- c(u_lo, 1e-4,1e-8,1.001,1e-3,0); upper_b <- c(u_hi, 50,50,1.999,1e9,1e9)
  
  CL_history <- numeric(max_iter); converged <- FALSE
  CL_prev <- CL_at(eta)
  
  for(iter in 1:max_iter) {
    u_cur <- eta[1]
    x_body <- x[x < u_cur]; x_tail <- x[x >= u_cur]
    if(length(x_body)<5 || length(x_tail)<5) {
      warning(sprintf("Iteration %d : partition degeneree (n_body=%d, n_tail=%d).",
                      iter, length(x_body), length(x_tail)))
      break
    }
    
    # Intervalle I^(t) : seul domaine ou (x_body,x_tail) restent valides pour u
    I_lo <- max(u_lo, max(x_body))
    I_hi <- min(u_hi, min(x_tail))
    
    # ---- CM-step 1 : optimisation jointe (u,theta_B,theta_T), u in I^(t) ----
    lower1 <- c(I_lo, lower_b[2:6]); upper1 <- c(I_hi, upper_b[2:6])
    eta_start <- pmin(pmax(eta, lower1), upper1)
    opt1 <- tryCatch(
      nlminb(eta_start, negQ_join1, x_body=x_body, x_tail=x_tail,
             lower=lower1, upper=upper1, control=list(iter.max=1000, rel.tol=1e-10)),
      error=function(e) list(par=eta_start))
    eta_step1 <- opt1$par
    
    # ---- CM-step 2 : recherche globale de u, theta fixes ----
    step2 <- CM_step2(eta_step1[2],eta_step1[3],eta_step1[4],eta_step1[5],eta_step1[6], u_lo,u_hi)
    if(is.null(step2)) { warning(sprintf("Iteration %d : CM-step 2 invalide.",iter)); break }
    eta_new <- c(step2$u, eta_step1[2:6]); CL_new <- step2$CL
    
    CL_history[iter] <- CL_new
    if(verbose) cat(sprintf(
      "Iter %3d | I=(%.2f,%.2f] | u*=%9.3f | CL=%12.4f | dCL=%.4e\n",
      iter, I_lo, I_hi, eta_new[1], CL_new, CL_new-CL_prev))
    
    if(abs(CL_new - CL_prev) < tol) { converged <- TRUE; eta <- eta_new; CL_prev <- CL_new; break }
    eta <- eta_new; CL_prev <- CL_new
    if(iter == max_iter) warning("max_iter atteint sans convergence.")
  }
  
  names(eta) <- c("ustar","m","theta","alpha","gamma","zeta")
  list(
    estimates  = eta,
    p          = mean(x < eta["ustar"]),
    p_prof    = unname(exp(log_profile_p(eta["ustar"], eta["m"], eta["theta"],
                                          eta["alpha"], eta["gamma"], eta["zeta"])["log_p"])),
    CL_final   = CL_prev,
    n_iter     = iter,
    CL_history = CL_history[1:iter],
    converged  = converged
  )
}
## ---- Multi-start de l'EM complet --------------------------
EmAlgo_global <- function(x, p_grid=seq(0.1,0.9,0.05), mc.cores=1, verbose=FALSE){
  one <- function(pin){
    init <- tryCatch(Em_init(x, p_init=pin), error=function(e) NULL)
    if(is.null(init)) return(NULL)
    eta0 <- c(as.numeric(quantile(x, init[1])), as.numeric(init[2:6]))
    tryCatch(EmAlgo(x, eta0=eta0), error=function(e) NULL) }
  fits <- if(mc.cores>1) mclapply(p_grid, one, mc.cores=mc.cores) else lapply(p_grid, one)
  cl <- sapply(fits, function(f) if(is.null(f)) -Inf else f$CL_final)
  us <- sapply(fits, function(f) if(is.null(f)) NA else unname(f$estimates["ustar"]))
  best <- fits[[which.max(cl)]]
  best }

