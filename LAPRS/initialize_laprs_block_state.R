initialize_laprs_block_state <- function(prep, rho_prior_expected = 100,
                                         rho_prior_weight = 1,
                                         tau_init = c(0.3, 0.05), sigma2_init = 1){
  
  K <- 2L
  
  p_total <- sum(vapply(prep$blocks, function(z) length(z$x_col), integer(1)))
  if(p_total < 2L)
    stop("Fewer than two usable variants remain.")
  
  m_rho <- min(rho_prior_expected, p_total - 1)
  eta_rho <- rho_prior_weight
  a_rho <- eta_rho * m_rho
  b_rho <- eta_rho * (p_total - m_rho)
  rho_init <- a_rho / (a_rho + b_rho)
  
  for(bb in seq_along(prep$blocks)){
    p_b <- length(prep$blocks[[bb]]$x_col)
    prep$blocks[[bb]]$r <- rep(rho_init, p_b)
    prep$blocks[[bb]]$phi <- matrix(1 / K, p_b, K, dimnames = list(NULL, c("cis", "trans")))
    prep$blocks[[bb]]$lambda <- rep(1, p_b)
    prep$blocks[[bb]]$mu <- matrix(0, p_b, K)
    prep$blocks[[bb]]$v <- matrix(1, p_b, K)
    prep$blocks[[bb]]$beta_hat <- rep(0, p_b)
    prep$blocks[[bb]]$Ej2 <- rep(0, p_b)
  }
  
  return(list(prep = prep,
              p_total = p_total,
              a_rho = a_rho,
              b_rho = b_rho,
              A_rho = a_rho,
              B_rho = b_rho,
              rho = rho_init,
              logit_rho = log(rho_init) - log1p(-rho_init),
              tau_k = tau_init,
              sigma2 = sigma2_init))
}
