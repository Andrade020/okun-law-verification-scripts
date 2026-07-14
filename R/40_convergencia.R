# =============================================================================
# 40_convergencia.R  -- diagnosticos de convergencia MCMC (R-hat de Gelman-Rubin
# e tamanho efetivo de amostra, ESS) para os modelos bayesianos M1, M3 e M6.
# Reviewers de periodicos bayesianos exigem isso. Salva tabela LaTeX.
# =============================================================================

suppressMessages({ library(BVAR); library(bvarsv); library(coda) })
source(file.path(".",
                 "R", "lib_dados.R"))

Y  <- matriz_sistema()
df <- carregar_dados()
iy <- which(VARS_SISTEMA == "ygap"); iu <- which(VARS_SISTEMA == "ugap")

pr <- bv_priors(hyper='auto',
                mn=bv_minnesota(lambda=bv_lambda(), alpha=bv_alpha(), var=1e7),
                soc=bv_soc())

cat("================ Convergencia ================\n\n")

# ---- M1: 3 cadeias BVAR ----
chains_hyper <- list()
for (c in 1:3) {
  set.seed(1000 + c)
  f <- bvar(Y, lags=4, n_draw=30000, n_burn=10000, n_thin=3, priors=pr, verbose=FALSE)
  chains_hyper[[c]] <- mcmc(f$hyper)          # colunas: lambda, soc
}
ml_hyper <- mcmc.list(chains_hyper)
rhat_m1 <- gelman.diag(ml_hyper, autoburnin=FALSE, multivariate=FALSE)$psrf
ess_m1  <- effectiveSize(ml_hyper)
cat("M1 (BVAR) hiperparametros:\n")
cat("  R-hat: ", paste(sprintf("%s=%.3f", rownames(rhat_m1), rhat_m1[,1]), collapse="  "), "\n")
cat("  ESS  : ", paste(sprintf("%s=%.0f", names(ess_m1), ess_m1), collapse="  "), "\n\n")

# ---- M3: 2 cadeias TVP-VAR-SV (parametro de variancia residual no tempo) ----
Yb <- ts(df[, c("ygap","ugap")], start=c(2012,2), frequency=4)
ch3 <- list()
for (c in 1:2) {
  set.seed(2000 + c)
  fit <- bvar.sv.tvp(Yb, p=2, tau=16, nrep=20000, nburn=4000, thinfac=10,
                     itprint=1e9, save.parameters=TRUE)
  Tt <- dim(fit$Beta.draws)[2]
  # escalar monitorado: coef. TVP (eq. ugap sobre ygap_{t-1}) no ultimo periodo
  sc <- fit$Beta.draws[4, Tt, ]               # linha 4 ~ coef ugap<-ygap(lag1)
  ch3[[c]] <- mcmc(matrix(sc, ncol=1, dimnames=list(NULL,"tvp_okun_T")))
}
ml3 <- mcmc.list(ch3)
rhat_m3 <- gelman.diag(ml3, autoburnin=FALSE)$psrf
ess_m3  <- effectiveSize(ml3)
cat("M3 (TVP-VAR-SV) coef. de Okun (ultimo periodo):\n")
cat(sprintf("  R-hat = %.3f   ESS = %.0f\n\n", rhat_m3[1,1], ess_m3[1]))

# ---- M6: 2 cadeias Gibbs (assimetria) ----
gibbs_beta <- function(seed) {
  set.seed(seed)
  y <- df$ugap; D <- df$recessao_codace
  X <- cbind(1, df$ygap, D, df$ygap*D)
  n <- length(y); k <- ncol(X); V0 <- diag(c(1e4,1e2,1e4,1e2)); V0i <- solve(V0)
  XtX <- crossprod(X); Xty <- crossprod(X,y); s2 <- var(y)
  ndraw <- 20000; nburn <- 5000; B <- matrix(NA, ndraw-nburn, k)
  for (it in 1:ndraw) {
    Vn <- solve(V0i + XtX/s2); bn <- Vn %*% (V0i%*%rep(0,k) + Xty/s2)
    b <- as.numeric(bn + t(chol(Vn)) %*% rnorm(k))
    s2 <- 1/rgamma(1,(0.02+n)/2,(0.02+sum((y-X%*%b)^2))/2)
    if (it>nburn) B[it-nburn,] <- b
  }
  mcmc(matrix(B[,4], ncol=1, dimnames=list(NULL,"delta")))   # interacao = delta
}
ml6 <- mcmc.list(gibbs_beta(31), gibbs_beta(32))
rhat_m6 <- gelman.diag(ml6, autoburnin=FALSE)$psrf
ess_m6  <- effectiveSize(ml6)
cat("M6 (Gibbs) delta (interacao de assimetria):\n")
cat(sprintf("  R-hat = %.3f   ESS = %.0f\n", rhat_m6[1,1], ess_m6[1]))

# ---- tabela LaTeX ----
fmt <- function(x,d=3) formatC(x, format="f", digits=d)
linhas <- paste0(
  "Hierarchical BVAR & $\\lambda$ (tightness) & ", fmt(rhat_m1["lambda",1]), " & ", sprintf("%.0f", ess_m1["lambda"]), " \\\\\n",
  "Hierarchical BVAR & sum-of-coefficients & ", fmt(rhat_m1["soc",1]), " & ", sprintf("%.0f", ess_m1["soc"]), " \\\\\n",
  "TVP-VAR-SV & Okun coef.\\ (last $t$) & ", fmt(rhat_m3[1,1]), " & ", sprintf("%.0f", ess_m3[1]), " \\\\\n",
  "Okun regression (Gibbs) & $\\beta_{\\text{rec}}-\\beta_{\\text{exp}}$ & ", fmt(rhat_m6[1,1]), " & ", sprintf("%.0f", ess_m6[1]), " \\\\\n")
tab <- paste0("\\begin{tabular}{llcc}\n\\toprule\n",
  "Model & Monitored quantity & $\\hat R$ & ESS \\\\\n\\midrule\n", linhas,
  "\\bottomrule\n\\end{tabular}\n")
writeLines(tab, file.path(DIR_TAB, "tab_convergencia.tex"))
cat("\n-> salvo: saida/tabelas/tab_convergencia.tex\n")
