# =============================================================================
# 52_okun_ar1.R  -- Okun bayesiana com ERROS AR(1) (corrige a autocorrelacao
# residual apontada pelo PPC). Verossimilhanca correta: e_t = rho e_{t-1} + u_t.
# Testa se a evidencia de assimetria SOBREVIVE a inferencia correta.
# Tambem cross-check frequentista por DOLS (regressao de cointegracao).
# Salva saida/comparacao/okun_ar1.rds e tabela.
# =============================================================================

suppressMessages({ library(sandwich); library(lmtest) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260618)
df <- carregar_dados()
y <- df$ugap; n <- length(y)

# ---- Gibbs com erros AR(1) (Cochrane-Orcutt bayesiano) ----
gibbs_ar1 <- function(y, X, V0, ndraw=60000, nburn=15000) {
  k <- ncol(X); V0i <- solve(V0)
  b <- as.numeric(solve(crossprod(X), crossprod(X, y))); rho <- 0.3; s2 <- var(y)
  B <- matrix(NA, ndraw-nburn, k); RHO <- numeric(ndraw-nburn); S2 <- numeric(ndraw-nburn)
  for (it in 1:ndraw) {
    # 1) beta | rho, s2  -- quase-diferenciacao (t=2..n)
    ys <- y[-1] - rho*y[-n]; Xs <- X[-1,,drop=FALSE] - rho*X[-n,,drop=FALSE]
    Vn <- solve(V0i + crossprod(Xs)/s2); bn <- Vn %*% (crossprod(Xs, ys)/s2)
    b <- as.numeric(bn + t(chol(Vn)) %*% rnorm(k))
    # 2) rho | beta, s2  -- AR(1) nos residuos
    e <- as.numeric(y - X %*% b)
    den <- sum(e[-n]^2); num <- sum(e[-1]*e[-n])
    vr <- 1/(1/1 + den/s2); mr <- vr*(num/s2)        # prior rho ~ N(0,1)
    rho <- rnorm(1, mr, sqrt(vr))
    while (abs(rho) >= 0.999) rho <- rnorm(1, mr, sqrt(vr))
    # 3) s2 | beta, rho
    u <- e[-1] - rho*e[-n]
    s2 <- 1/rgamma(1, (0.02 + (n-1))/2, (0.02 + sum(u^2))/2)
    if (it > nburn) { B[it-nburn,]<-b; RHO[it-nburn]<-rho; S2[it-nburn]<-s2 }
  }
  colnames(B)<-colnames(X); list(B=B, rho=RHO, s2=S2)
}
q3 <- function(x) quantile(x, c(0.025,0.5,0.975))

# ---- (a) niveis ----
Xa <- cbind(1, df$ygap); colnames(Xa)<-c("const","ygap")
ga <- gibbs_ar1(y, Xa, diag(c(1e4,1e2)))
ba <- ga$B[,"ygap"]; qa <- q3(ba)

# ---- (b) assimetrica ----
D <- df$recessao_codace
Xb <- cbind(1, df$ygap, D, df$ygap*D); colnames(Xb)<-c("const","ygap","D","ygapD")
gb <- gibbs_ar1(y, Xb, diag(c(1e4,1e2,1e4,1e2)))
bexp <- gb$B[,"ygap"]; delta <- gb$B[,"ygapD"]; brec <- bexp+delta
p_asym <- mean(delta < 0)

cat("================ Okun com erros AR(1) ================\n\n")
cat(sprintf("rho (niveis):  mediana=%.3f  IC=[%.3f, %.3f]\n", median(ga$rho), q3(ga$rho)[1], q3(ga$rho)[3]))
cat(sprintf("beta niveis:   mediana=%.3f  IC=[%.3f, %.3f]  largura=%.3f\n",
            qa[2], qa[1], qa[3], qa[3]-qa[1]))
cat(sprintf("  [iid era: 0.528, [0.406,0.654], largura 0.248]\n\n"))
cat(sprintf("rho (assim.):  mediana=%.3f\n", median(gb$rho)))
cat(sprintf("beta_exp=%.3f [%.3f,%.3f]  beta_rec=%.3f [%.3f,%.3f]\n",
            median(bexp),q3(bexp)[1],q3(bexp)[3], median(brec),q3(brec)[1],q3(brec)[3]))
cat(sprintf("delta=%.3f [%.3f,%.3f]\n", median(delta),q3(delta)[1],q3(delta)[3]))
cat(sprintf(">> P(assimetria: delta<0) = %.4f   [iid era 0.987]\n", p_asym))

# ---- cross-check frequentista: DOLS (1 lead, 1 lag das diferencas) ----
dyg <- c(NA, diff(df$ygap))
dols_df <- data.frame(ugap=y, ygap=df$ygap,
                      dlead=c(dyg[-1], NA), dlag=c(NA, dyg[-n]))
dols <- lm(ugap ~ ygap + dlead + dlag, data=dols_df)
b_dols <- coef(dols)["ygap"]
se_dols <- sqrt(NeweyWest(dols, lag=2)["ygap","ygap"])
cat(sprintf("\nDOLS (cointegracao) beta_LP = %.3f  (HAC s.e. %.3f, IC95 [%.3f,%.3f])\n",
            b_dols, se_dols, b_dols-1.96*se_dols, b_dols+1.96*se_dols))

saveRDS(list(niveis=list(beta=qa, rho=q3(ga$rho), larg=unname(qa[3]-qa[1])),
             asym=list(beta_exp=q3(bexp), beta_rec=q3(brec), delta=q3(delta),
                       rho=q3(gb$rho), p_assimetria=p_asym),
             dols=list(beta=unname(b_dols), se=unname(se_dols))),
        file.path(DIR_CMP,"okun_ar1.rds"))

# tabela LaTeX: iid vs AR(1)
fmt<-function(x,d=3) formatC(x,format="f",digits=d)
tab <- paste0("\\begin{tabular}{lcc}\n\\toprule\n",
  "Quantity & i.i.d.\\ errors & AR(1) errors \\\\\n\\midrule\n",
  "Okun $\\beta$ (levels) & 0.528 & ", fmt(qa[2]), " \\\\\n",
  "95\\% interval width & 0.248 & ", fmt(qa[3]-qa[1]), " \\\\\n",
  "$\\hat\\rho$ (residual AR1) & -- & ", fmt(median(ga$rho)), " \\\\\n",
  "$P(\\beta_{\\text{rec}}<\\beta_{\\text{exp}})$ (asymmetry) & 0.990 & ", fmt(p_asym), " \\\\\n",
  "\\bottomrule\n\\end{tabular}\n")
writeLines(tab, file.path(DIR_TAB,"tab_ar1.tex"))
cat("\n-> salvo: okun_ar1.rds e tab_ar1.tex\n")
