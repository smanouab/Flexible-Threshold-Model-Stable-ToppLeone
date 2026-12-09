###############################################################################
# Fonctions du manuscrit necessaires a l'estimation et aux simulations
#
###############################################################################
library(FMStable)

ptlestable <- function(x,ustar,p,m,theta,alpha,gamma,zeta,
                       lower.tail = TRUE, log.p = FALSE){
  FB <- function(u, m, theta)
    (1 - exp(-theta*u))^m
  FT <- function(u, alpha, gam, zeta)
    FMStable::pEstable(u, setParam(alpha=alpha, location=zeta,
                                   logscale=log(gam), pm=0))
  FB_u <- pmax(FB(ustar, m, theta), 1e-300)
  ST_u <- pmax(1 - FT(ustar, alpha, gamma, zeta), 1e-300)
  
  x    <- as.numeric(x)
  cdf  <- numeric(length(x))
  idx1 <- which(x <= ustar)
  idx2 <- which(x >  ustar)
  if (length(idx1) > 0)
    cdf[idx1] <- p * FB(x[idx1], m, theta) / FB_u
  
  if (length(idx2) > 0) {
    FT_x <- FT(x[idx2], alpha, gamma, zeta)
    FT_u <- 1 - ST_u
    cdf[idx2] <- p + (1 - p) * (FT_x - FT_u) / ST_u
  }
  
  if (!lower.tail) cdf <- 1 - cdf
  if (log.p)       cdf <- log(cdf)
  
  cdf
}

rtlestable <- function(n, params) {
  ustar <- params["ustar"]; p <- params["p"]; m <- params["m"]; theta <- params["theta"]
  al <- params["alpha"]; ga <- params["gamma"]; ze <- params["zeta"]
  
  FB_u <- (1 - exp(-theta*ustar))^m
  FT_u <- FMStable::pEstable(ustar, setParam(alpha=al, location=ze,
                                             logscale=log(ga), pm=0))
  U <- runif(n); X <- numeric(n); body <- U <= p
  
  X[body] <- -(1/theta) * log(1 - (U[body]/p * FB_u)^(1/m))
  
  if (any(!body)) {
    v <- FT_u + (U[!body] - p)/(1 - p) * (1 - FT_u)
    X[!body] <- FMStable::qEstable(v, setParam(alpha=al, location=ze,
                                               logscale=log(ga), pm=0))
  }
  as.numeric(X)
}


g_minus_1_batch <- function(zs, alpha, beta, n=400) {
  gl <- statmod::gauss.quad(n, kind = "laguerre", alpha = 0)
  t <- gl$nodes; w <- gl$weights
  r <- t^(1/alpha)
  dr_dt <- (1/alpha) * t^(1/alpha - 1)
  tan_term <- tan(pi*alpha/2) * beta * r^alpha
  wbase <- w * (r^(-2) * dr_dt)
  M <- outer(zs, r) - matrix(tan_term, nrow=length(zs), ncol=n, byrow=TRUE)
  as.numeric((cos(M) - 1) %*% wbase)
}

# Conservee pour compatibilite (identique a l'original) : un seul point.
g_minus_1 <- function(x, alpha, beta) g_minus_1_batch(x, alpha, beta)

superquantile_emp <- function(x, p){
  q <- quantile(x, probs = p)
  mean(x[x > q])
}

# quantile_superquantile_estim 
quantile_superquantile_estim <- function(Qs, SQs, verbose=FALSE) {
  
  objective_function <- function(params, Qs, SQs){
    al <- params[1]; ga <- params[2]; ze <- params[3]
    if(al <= 0 || ga <= 0) return(1e10)
    if(abs(al - 1) < 1e-2) return(1e10)
    if(abs(1/al - round(1/al)) < 1e-2) return(1e10)
    
    P_T_Q <- suppressWarnings(
      pEstable(Qs, setParam(alpha=al, location=ze, logscale=log(ga), pm=0), lower.tail=FALSE))
    z <- (Qs - ze + ga*tan(pi*al/2))/ga
    g1 <- g_minus_1_batch(z, alpha=al, beta=0.999)
    H_val <- (ze - ga*tan(pi*al/2) - Qs)/(2*P_T_Q) + (ga/(pi*P_T_Q)) * (gamma(1-1/al) - g1)
    err <- sum((SQs - Qs - H_val)^2)
    if (!is.finite(err)) return(1e10)
    err
  }
  
  init_params <- c(al=1.5, ga=diff(range(Qs))/4, ze=median(Qs))
  
  res <- optim(par=init_params, fn=objective_function, Qs=Qs, SQs=SQs,
               method="L-BFGS-B", lower=c(1.01,0.01,0), upper=c(1.999,Inf,Inf),
               control=list(maxit=500, factr=1e7, pgtol=1e-8))
  
  if(verbose){
    if(res$convergence==0) cat("Convergence atteinte a l'initialisation \n")
    else warning("Convergence non atteinte a l'initialisation\n")
  }
  res$par
}

incomplete_moment_estim <- function(x_body,
                                    q_values = c(0.5, 1, 1.5, 2),
                                    prob_body,
                                    init_pars = NULL,
                                    verbose   = FALSE) {
  
  IM_q_numint <- function(Qp, m, theta, q) {
    if(Qp <= 0 || !is.finite(Qp)) return(NA_real_)
    integrand <- function(x) {
      vals <- x^q * fB(x, m, theta)
      vals[!is.finite(vals)] <- 0
      vals
    }
    lower_lim <- if(m < 1) 1e-10 else 0
    tryCatch({
      num   <- integrate(integrand, lower=lower_lim, upper=Qp,
                         subdivisions=500, rel.tol=1e-6)$value
      denom <- FB(Qp, m, theta)
      if(!is.finite(num) || denom < 1e-300) NA_real_ else num/denom
    }, error=function(e) NA_real_)
  }
  
  # Quantiles des observations corps directement
  Q_body_emp <- as.numeric(quantile(x_body, probs=prob_body))
  
  # Moments incomplets empiriques sur observations corps
  Imq_emp <- unlist(lapply(q_values, function(q)
    sapply(Q_body_emp, function(Q)
      mean(x_body[x_body <= Q]^q)
    )
  ))
  
  # Vérification dimensions
  expected <- length(q_values) * length(Q_body_emp)
  stopifnot(length(Imq_emp) == expected)
  
  # Objectif : erreur relative au carré 
  objective <- function(pars) {
    m_    <- pars[1]; theta_ <- pars[2]
    if(m_ <= 0 || theta_ <= 0) return(1e10)
    
    err <- 0; idx <- 1
    for(q in q_values) {
      for(Q in Q_body_emp) {
        th_val  <- IM_q_numint(Q, m_, theta_, q)
        emp_val <- Imq_emp[idx]
        if(!is.na(th_val) && is.finite(th_val) &&
           is.finite(emp_val) && abs(emp_val) > 1e-300) {
          err <- err + ((emp_val - th_val) / emp_val)^2
        }
        idx <- idx + 1
      }
    }
    if(!is.finite(err)) 1e10 else err
  }
  
  # Init data-driven si non fournie
  if(is.null(init_pars))
    init_pars <- c(2,1.5)
  
  if(verbose)
    cat(sprintf("Init IM-matching : m=%.3f, theta=%.6f\n",
                init_pars["m"], init_pars["theta"]))
  
  opt <- tryCatch(
    optim(init_pars, objective, method="L-BFGS-B",
          lower=c(0.01, 1e-7), upper=c(Inf, Inf),
          control=list(maxit=2000, factr=1e5, pgtol=1e-9)),
    error=function(e) list(par=init_pars, value=Inf)
  )
  
  names(opt$par) <- c("m","theta")
  opt$par
}

init_body <- function(x, p_init) {
  
  x_body <- sort(x[x <= quantile(x, p_init)])
  
  theta_B <- incomplete_moment_estim(
    x_body  = x_body,
    q_values = c(0.5, 1, 1.5, 2),
    prob_body = seq(0.1, 0.9, by=0.1)
  )
  
  theta_B
}

Em_init <- function(x, p_init = 0.5,verbose=F){
  p <- c(p = p_init)
  
  prob_levels <- p_init + (1 - p_init) * seq(0.1, 0.9, by = 0.01)  # p_level > p_init
  Q_hat  <- sapply(prob_levels, function(pp) quantile(x, pp))
  SQ_hat <- sapply(prob_levels, function(pp) superquantile_emp(x, pp))
  
  theta_T <- quantile_superquantile_estim(Q_hat, SQ_hat,verbose = verbose)
  theta_B <- init_body(x, p_init)
  if(verbose) cat("Paramètres initiales estimés: ", c(p, theta_B, theta_T),"\n")
  c(p, theta_B, theta_T)
}

cat("Fonctions d initialisation (moments incomplets, quantile-superquantile vectorise) chargees.
")
