###############################################################################
# Etude de simulation de l'algorithme d'estimation par maximum de vraisemblance
#
# A CHARGER AVANT helpers.R et Estimation.R:
# source("helpers.R")
# source ("Estimation.R")
###############################################################################

library(parallel)

## =====================================================================
## Simulation du modele spliced 
## =====================================================================

simulate_spliced <- function(n, params) {
  p=params["p"]; m=params["m"]; theta=params["theta"]
  al=params["alpha"]; ga=params["gamma"]; ze=params["zeta"]
  g <- function(u){
    hB_ <- fB(u,m,theta)/FB(u,m,theta)
    hT_ <- fT(u,al,ga,ze)/(1-FT(u,al,ga,ze))
    hB_safe <- ifelse(is.nan(hB_),0,hB_)
    p*hB_safe - (1-p)*hT_
  }
  mode_B <- if(m > 1) log(m)/theta else 1/theta
  upper_u <- max(50, mode_B * 20, ze)
  uc <- uniroot(g, lower=0.01, upper=upper_u, tol=1e-10)$root
  U0 <- runif(n); U1 <- runif(n); X <- numeric(n)
  for(i in 1:n) {
    if(U0[i] <= p) {
      X[i] <- qB(U1[i]*FB(uc,m,theta), m, theta)
    } else {
      v <- FT(uc,al,ga,ze) + U1[i]*(1-FT(uc,al,ga,ze))
      X[i] <- qEstable(v, setParam(al,location=ze,logscale=log(ga),pm=0))
    }
  }
  X
}


simulation <- function(n, pars, replications=50, master_seed=2024, verbose_progress=TRUE) {
  set.seed(master_seed)
  seed_vector <- sample.int(1e6, replications)   # un entier distinct par replication
  
  results <- matrix(NA, nrow=replications, ncol=7)
  colnames(results) <- c("ustar","p","m","theta","alpha","gamma","zeta")
  n_converged <- 0
  
  for(i in 1:replications) {
    set.seed(seed_vector[i])
    sample_i <- simulate_spliced(n, pars)
    est <- tryCatch(EmAlgo_global(sample_i, p_grid=seq(0.1,0.9,0.05), mc.cores=1), error=function(e) NULL)
    if(!is.null(est)) {
      results[i,] <- c(est$estimates['ustar'], est$p, est$estimates[c("m","theta","alpha","gamma","zeta")])
      if(est$converged) n_converged <- n_converged + 1
    }
    if(verbose_progress) cat(sprintf("Replication %d/%d (graine %d) terminee.\n",
                                     i, replications, seed_vector[i]))
  }
  
  p0<-pars["p"]; m0<-pars["m"]; theta0<-pars["theta"]
  al0<-pars["alpha"]; ga0<-pars["gamma"]; ze0<-pars["zeta"]
  u0 <- find_ustar_local(p0,m0,theta0,al0,ga0,ze0)
  true_params <- c(ustar=unname(u0), p=unname(p0), m=unname(m0), theta=unname(theta0),
                   alpha=unname(al0), gamma=unname(ga0), zeta=unname(ze0))
  true_matrix <- matrix(true_params, nrow=replications, ncol=7, byrow=TRUE)
  
  mean_estimates <- colMeans(results, na.rm=TRUE)
  biases   <- mean_estimates - true_params
  mse      <- colMeans((results - true_matrix)^2, na.rm=TRUE)
  rmse <- sqrt(mse)
  stdev<- sqrt(apply(results, 2, var, na.rm=TRUE))
  
  cat(sprintf("\nTaux de convergence : %d/%d (%.0f%%)\n", n_converged, replications, 100*n_converged/replications))
  
  list(
    table = data.frame(True=true_params, Mean_Estimate=mean_estimates,
                       Bias=biases, RMSE=rmse, MSE=mse, stdev=stdev),
    raw_results = results,
    seed_vector = seed_vector,     # a documenter/rapporter pour reproductibilite
    master_seed = master_seed,
    n_converged = n_converged
  )
}


## =====================================================================
## 6. Exemple d'utilisation
## =====================================================================

pars_1 <- c(p=0.3, m=10, theta=4, alpha=1.5, gamma=1, zeta=100)
# pars_2 <- c(p=0.8, m=2, theta=0.2, alpha=1.8, gamma=100, zeta=1000)
# pars_3 <- c(p=0.9, m=2, theta=0.2, alpha=1.5, gamma=10, zeta=30)


pars_3 <- c(p=0.9, m=2, theta=0.2, alpha=1.5, gamma=10, zeta=30)
for (n in c(250,1000)){
  res <- simulation(n, pars=pars_3, replications=50)
  cat("\nParamètres:")
  print(pars_3)
  cat(sprintf("\n n = %d \n", n))
  print(res$table)
}

for (n in c(250, 1000)){
  res <- simulation(n, pars=pars_1, replications=50)
  cat("\nParamètres:")
  print(pars_1)
  cat(sprintf("\n n = %d \n", n))
  print(res$table)
}
