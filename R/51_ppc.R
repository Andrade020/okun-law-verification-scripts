# =============================================================================
# 51_ppc.R  -- (I) checagens preditivas (prior e posterior) para M6 (Okun bayes.)
# Posterior predictive: replica ugap a partir do posterior e compara estatisticas
# de teste observadas vs replicadas (p-valores bayesianos). Calibracao boa =>
# p ~ 0.5. Desvios extremos => mau ajuste (ressalva interna).
# =============================================================================

source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260618)
df <- carregar_dados()
y <- df$ugap; D <- df$recessao_codace
Xb <- cbind(1, df$ygap, D, df$ygap*D); colnames(Xb)<-c("const","ygap","D","ygapD")
n <- length(y)

# Gibbs guardando beta e s2
gibbs_full <- function(V0, ndraw=30000, nburn=8000) {
  k<-ncol(Xb); V0i<-solve(V0); XtX<-crossprod(Xb); Xty<-crossprod(Xb,y); s2<-var(y)
  B<-matrix(NA,ndraw-nburn,k); S2<-numeric(ndraw-nburn)
  for (it in 1:ndraw){
    Vn<-solve(V0i+XtX/s2); bn<-Vn%*%(Xty/s2)
    b<-as.numeric(bn+t(chol(Vn))%*%rnorm(k))
    s2<-1/rgamma(1,(0.02+n)/2,(0.02+sum((y-Xb%*%b)^2))/2)
    B[max(0,it-nburn)+0,]; if(it>nburn){B[it-nburn,]<-b; S2[it-nburn]<-s2}
  }
  list(B=B,S2=S2)
}
fit <- gibbs_full(diag(c(1e4,1e2,1e4,1e2)))

skew <- function(x){m<-mean(x); mean((x-m)^3)/ (mean((x-m)^2))^1.5}
acf1 <- function(r){ r<-r-mean(r); sum(r[-1]*r[-length(r)])/sum(r^2) }

# estatisticas observadas
stats_obs <- c(
  sd     = sd(y),
  range  = max(y)-min(y),
  skew   = skew(y),
  acf1   = acf1(residuals(lm(y~df$ygap+D+df$ygap:D)))
)

ndr <- nrow(fit$B)
Trep <- matrix(NA, ndr, length(stats_obs)); colnames(Trep)<-names(stats_obs)
for (d in 1:ndr) {
  mu <- as.numeric(Xb %*% fit$B[d,]); yr <- mu + rnorm(n,0,sqrt(fit$S2[d]))
  rr <- yr - as.numeric(Xb %*% fit$B[d,])
  Trep[d,] <- c(sd(yr), max(yr)-min(yr), skew(yr), acf1(rr))
}
pB <- sapply(seq_along(stats_obs), function(j) mean(Trep[,j] >= stats_obs[j]))
names(pB) <- names(stats_obs)

cat("================ Posterior predictive checks (M6) ================\n")
res <- data.frame(estatistica=names(stats_obs), obs=round(stats_obs,3),
                  p_bayes=round(pB,3))
print(res, row.names=FALSE)
cat("\n(Interpretacao: p_bayes ~0.5 = bom ajuste; proximo de 0 ou 1 = ma calibracao.)\n")

# ---- prior predictive (sanity): prior fracamente informativo ----
npp<-3000; sdpp<-numeric(npp)
for (i in 1:npp){
  b<-rnorm(4,0,c(100,10,100,10)); s2<-1/rgamma(1,0.01,0.01)
  s2<-min(s2,1e6)
  yr<-as.numeric(Xb%*%b)+rnorm(n,0,sqrt(s2)); sdpp[i]<-sd(yr)
}
cat(sprintf("\nPrior predictive de sd(ugap): mediana=%.1f  IC90=[%.1f, %.1f]  (obs=%.1f)\n",
            median(sdpp), quantile(sdpp,.05), quantile(sdpp,.95), sd(y)))

# ---- figura PPC ----
png(file.path(DIR_FIG,"fig7_ppc.png"), width=1500, height=600, res=160)
op<-par(mfrow=c(1,3), mar=c(4,3,3,1))
for (j in c("sd","range","acf1")) {
  hist(Trep[,j], breaks=40, col="grey85", border="white",
       main=paste0("PPC: ", j, "  (p=", round(pB[j],2), ")"), xlab=j)
  abline(v=stats_obs[j], col="firebrick", lwd=3)
}
par(op); dev.off()

saveRDS(list(stats_obs=stats_obs, pB=pB, prior_sd=sdpp), file.path(DIR_CMP,"ppc.rds"))
cat("\n-> salvo: saida/comparacao/ppc.rds e figura fig7_ppc.png\n")
