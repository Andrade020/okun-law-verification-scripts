# =============================================================================
# 50_prior_sensibilidade.R  -- (II) sensibilidade ao prior
#  (a) M6: evidencia de assimetria P(delta<0) ao variar o desvio-padrao do prior
#      sobre os coeficientes de inclinacao (de muito informativo a difuso).
#  (b) M1: unidirecionalidade P(ygap->ugap > reverso) ao FIXAR lambda (tightness)
#      do BVAR em uma grade (tight ... loose) vs. o valor hierarquico (~0.41).
# Resultados estaveis -> robustez (vai p/ o artigo). Instabilidade -> ressalva
# (vai p/ NOTAS_INTERNAS_FRAQUEZAS.md).
# =============================================================================

suppressMessages({ library(BVAR) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260618)

df <- carregar_dados(); Y <- matriz_sistema()
iy <- which(VARS_SISTEMA=="ygap"); iu <- which(VARS_SISTEMA=="ugap")

# ---------- (a) M6: assimetria vs prior sd ----------
gibbs_reg <- function(y, X, V0, ndraw=40000, nburn=10000) {
  n<-length(y); k<-ncol(X); V0i<-solve(V0); XtX<-crossprod(X); Xty<-crossprod(X,y); s2<-var(y)
  B<-matrix(NA,ndraw-nburn,k)
  for (it in 1:ndraw){
    Vn<-solve(V0i+XtX/s2); bn<-Vn%*%(Xty/s2)
    b<-as.numeric(bn+t(chol(Vn))%*%rnorm(k))
    s2<-1/rgamma(1,(0.02+n)/2,(0.02+sum((y-X%*%b)^2))/2)
    if(it>nburn) B[it-nburn,]<-b
  }
  colnames(B)<-colnames(X); B
}
y<-df$ugap; D<-df$recessao_codace
Xb<-cbind(1,df$ygap,D,df$ygap*D); colnames(Xb)<-c("const","ygap","D","ygapD")

sds <- c(0.25, 0.5, 1, 3, 10, 100)   # desvio-padrao do prior em ygap e ygapD
resA <- data.frame()
for (s in sds) {
  V0 <- diag(c(1e4, s^2, 1e4, s^2))   # difuso no intercepto e na dummy; s no slope/inter
  B <- gibbs_reg(y, Xb, V0)
  bexp<-B[,"ygap"]; delta<-B[,"ygapD"]; brec<-bexp+delta
  resA <- rbind(resA, data.frame(prior_sd=s, beta_exp=median(bexp),
    beta_rec=median(brec), delta_med=median(delta), P_assimetria=mean(delta<0)))
}
cat("================ (a) M6: assimetria vs prior sd ================\n")
print(transform(resA, beta_exp=round(beta_exp,3), beta_rec=round(beta_rec,3),
                delta_med=round(delta_med,3), P_assimetria=round(P_assimetria,3)))

# ---------- (b) M1: unidirecionalidade vs lambda fixo ----------
lambdas <- c(0.05, 0.10, 0.20, 0.50, 1.00, 2.00)
resB <- data.frame()
for (lam in lambdas) {
  pr <- bv_priors(hyper="soc",
        mn=bv_minnesota(lambda=bv_lambda(mode=lam, min=lam*0.9999, max=lam*1.0001),
                        alpha=bv_alpha(), var=1e7),
        soc=bv_soc())
  f <- bvar(Y, lags=4, n_draw=16000, n_burn=5000, priors=pr, verbose=FALSE)
  f$irf <- irf(f, horizon=20, identification=TRUE, fevd=TRUE)
  fev <- f$irf$fevd$fevd
  fevd_uy <- fev[, iu, 20, iy]; fevd_yu <- fev[, iy, 20, iu]
  resB <- rbind(resB, data.frame(lambda=lam,
    fevd_uy_med=median(fevd_uy), fevd_yu_med=median(fevd_yu),
    P_unidir=mean(fevd_uy>fevd_yu)))
}
cat("\n================ (b) M1: unidirecionalidade vs lambda ================\n")
print(transform(resB, fevd_uy_med=round(100*fevd_uy_med,1),
                fevd_yu_med=round(100*fevd_yu_med,1), P_unidir=round(P_unidir,3)))

saveRDS(list(M6=resA, M1=resB), file.path(DIR_CMP, "prior_sens.rds"))

# ---------- tabela LaTeX (so as faixas estaveis: prior_sd>=0.5 ; todos lambda) ----------
fmt<-function(x,d=3) formatC(x,format="f",digits=d)
# M6: reportar P(assimetria) na faixa de priors razoaveis
sub <- resA[resA$prior_sd>=0.5,]
l6 <- paste(sprintf("$%.2g$ & %s & %s & %s", sub$prior_sd, fmt(sub$beta_exp,3),
                    fmt(sub$beta_rec,3), fmt(sub$P_assimetria,3)), collapse=" \\\\\n")
t6 <- paste0("\\begin{tabular}{cccc}\n\\toprule\n",
  "Prior s.d. on slopes & $\\beta_{\\text{exp}}$ & $\\beta_{\\text{rec}}$ & $P(\\delta<0)$ \\\\\n\\midrule\n",
  l6, " \\\\\n\\bottomrule\n\\end{tabular}\n")
writeLines(t6, file.path(DIR_TAB,"tab_prior_m6.tex"))

l1 <- paste(sprintf("$%.2f$ & %s & %s & %s", resB$lambda, fmt(100*resB$fevd_uy_med,1),
                    fmt(100*resB$fevd_yu_med,1), fmt(resB$P_unidir,3)), collapse=" \\\\\n")
t1 <- paste0("\\begin{tabular}{cccc}\n\\toprule\n",
  "$\\lambda$ (tightness) & FEVD $y{\\to}u$ (\\%) & FEVD $u{\\to}y$ (\\%) & $P(\\text{unidir.})$ \\\\\n\\midrule\n",
  l1, " \\\\\n\\bottomrule\n\\end{tabular}\n")
writeLines(t1, file.path(DIR_TAB,"tab_prior_m1.tex"))
cat("\n-> salvo: prior_sens.rds, tab_prior_m6.tex, tab_prior_m1.tex\n")
