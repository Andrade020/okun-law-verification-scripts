# =============================================================================
# 23_okun_bayes.R  -- M6: Lei de Okun BAYESIANA (regressao)
# Comparacao DIRETA com o MQO (B0): mesma equacao, inferencia bayesiana.
#  (a) niveis:        ugap = a + b*ygap                  -> posterior de b, IC
#  (b) assimetrica:   ugap = a + b_exp*ygap + g*D + d*(ygap*D)
#                     -> P(assimetria) = P(d < 0 | dados)  [vs p-valor MQO ~0.05]
# Amostrador de Gibbs conjugado (Normal-Inverse-Gamma), prior fracamente
# informativo. Tambem uma versao com shrinkage (ridge bayesiano) para robustez.
# Salva saida/modelos/M6_okun_bayes.rds
# =============================================================================

source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260617)

df <- carregar_dados()

# --- Gibbs para regressao linear bayesiana: y = X b + e, e~N(0,s2) ---
# Prior: b ~ N(b0, V0);  s2 ~ InvGamma(a0/2, c0/2)
gibbs_reg <- function(y, X, b0, V0, a0 = 0.02, c0 = 0.02,
                      ndraw = 40000, nburn = 10000) {
  n <- length(y); k <- ncol(X)
  V0i <- solve(V0); V0ib0 <- V0i %*% b0
  XtX <- crossprod(X); Xty <- crossprod(X, y)
  s2 <- var(y); B <- matrix(NA, ndraw - nburn, k); S2 <- numeric(ndraw - nburn)
  for (it in 1:ndraw) {
    Vn <- solve(V0i + XtX / s2)
    bn <- Vn %*% (V0ib0 + Xty / s2)
    b  <- as.numeric(bn + t(chol(Vn)) %*% rnorm(k))
    resid <- y - X %*% b
    an <- a0 + n; cn <- c0 + sum(resid^2)
    s2 <- 1 / rgamma(1, an / 2, cn / 2)
    if (it > nburn) { B[it - nburn, ] <- b; S2[it - nburn] <- s2 }
  }
  colnames(B) <- colnames(X)
  list(B = B, s2 = S2)
}

q3 <- function(x) quantile(x, c(0.025, 0.5, 0.975))

cat("================ M6  Lei de Okun bayesiana ================\n\n")

# ---- (a) niveis ----
y  <- df$ugap
Xa <- cbind(1, df$ygap); colnames(Xa) <- c("const", "ygap")
ga <- gibbs_reg(y, Xa, b0 = c(0, 0), V0 = diag(c(1e4, 1e2)))
ba <- ga$B[, "ygap"]; qa <- q3(ba); larg_a <- qa[3] - qa[1]
cat("(a) NIVEIS  ugap = a + b*ygap\n")
cat(sprintf("    beta posterior: mediana = %.3f  IC95%% = [%.3f, %.3f]  largura = %.3f\n",
            qa[2], qa[1], qa[3], larg_a))
cat(sprintf("    P(beta > 0 | dados) = %.4f\n", mean(ba > 0)))
cat(sprintf("    [comparar com MQO B0: beta=0.529, IC HC3=[0.382,0.676], largura=0.294]\n\n"))

# ---- (a') ridge bayesiano (shrinkage mais forte no beta) ----
ga2 <- gibbs_reg(y, Xa, b0 = c(0, 0), V0 = diag(c(1e4, 1)))   # prior tight em beta
ba2 <- ga2$B[, "ygap"]; qa2 <- q3(ba2)
cat(sprintf("(a') RIDGE bayesiano (prior N(0,1) em beta): mediana=%.3f IC=[%.3f,%.3f] largura=%.3f\n\n",
            qa2[2], qa2[1], qa2[3], qa2[3]-qa2[1]))

# ---- (b) assimetrica ----
D  <- df$recessao_codace
Xb <- cbind(1, df$ygap, D, df$ygap * D)
colnames(Xb) <- c("const", "ygap", "D", "ygapD")
gb <- gibbs_reg(y, Xb, b0 = c(0,0,0,0), V0 = diag(c(1e4, 1e2, 1e4, 1e2)))
b_exp <- gb$B[, "ygap"]
delta <- gb$B[, "ygapD"]
b_rec <- b_exp + delta
p_asym <- mean(delta < 0)               # P(coef de Okun menor em recessao)
p_asym2 <- mean(b_exp > b_rec)          # equivalente
cat("(b) ASSIMETRICA  ugap = a + b_exp*ygap + g*D + d*(ygap*D)\n")
cat(sprintf("    beta_exp: mediana=%.3f IC=[%.3f,%.3f]\n", median(b_exp), q3(b_exp)[1], q3(b_exp)[3]))
cat(sprintf("    beta_rec: mediana=%.3f IC=[%.3f,%.3f]\n", median(b_rec), q3(b_rec)[1], q3(b_rec)[3]))
cat(sprintf("    delta   : mediana=%.3f IC=[%.3f,%.3f]\n", median(delta), q3(delta)[1], q3(delta)[3]))
cat(sprintf("    >> P(assimetria: delta<0 | dados) = %.4f\n", p_asym))
cat(sprintf("    [comparar com MQO B0: p-valor(delta)=0.053, ou seja evidencia frequentista borderline]\n"))

res_M6 <- list(
  niveis = list(beta_post = qa, largura_ic = unname(larg_a), p_pos = mean(ba > 0),
                draws = ba),
  ridge  = list(beta_post = qa2, largura_ic = unname(qa2[3]-qa2[1])),
  asym   = list(beta_exp = q3(b_exp), beta_rec = q3(b_rec), delta = q3(delta),
                p_assimetria = p_asym)
)
saveRDS(res_M6, file.path(DIR_MOD, "M6_okun_bayes.rds"))
cat("\n-> salvo: saida/modelos/M6_okun_bayes.rds\n")
