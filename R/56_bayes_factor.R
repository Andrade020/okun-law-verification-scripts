# =============================================================================
# 56_bayes_factor.R  -- Bayes factor para a ASSIMETRIA (H1: theta_exp != theta_rec)
# vs SIMETRIA (H0: um unico theta), no ECM bem especificado (lags 1-4 + COVID).
#  (a) aproximacao por BIC (Kass & Raftery 1995): livre de prior, padrao aplicado.
#  (b) Savage-Dickey (densidade em delta=0) sob priors sensatos + sensibilidade
#      ao prior (ilustra o paradoxo de Lindley).
# =============================================================================

source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260618)
df <- carregar_dados(); n <- nrow(df)

coint<-lm(ugap~ygap,data=df); ect<-residuals(coint)
dU<-diff(df$ugap);dY<-diff(df$ygap);D<-df$recessao_codace[-1]
trim<-df$trimestre[-1]; covid<-as.integer(trim %in% c("2020T2","2020T3"))
L<-function(x,k)c(rep(NA,k),x[1:(length(x)-k)])
dat<-data.frame(dU,ectL=ect[-n],dY,D,
  dU1=L(dU,1),dU2=L(dU,2),dU3=L(dU,3),dU4=L(dU,4),
  dY1=L(dY,1),dY2=L(dY,2),dY3=L(dY,3),dY4=L(dY,4),covid)
dat<-dat[complete.cases(dat),]; nn<-nrow(dat)

# H1 (assimetrico): th_exp, th_rec   |   H0 (simetrico): um theta sobre dY
m1<-lm(dU~ectL+I(dY*(1-D))+I(dY*D)+dU1+dU2+dU3+dU4+dY1+dY2+dY3+dY4+covid,data=dat)
m0<-lm(dU~ectL+dY        +dU1+dU2+dU3+dU4+dY1+dY2+dY3+dY4+covid,data=dat)

cat("================ Bayes factor: assimetria vs simetria ================\n\n")
# ---- (a) BIC ----
bic1<-BIC(m1); bic0<-BIC(m0)
bf10_bic<-exp((bic0-bic1)/2)          # BF_10 = exp(-(BIC1-BIC0)/2)
cat("(a) Aproximacao por BIC (Kass-Raftery):\n")
cat(sprintf("    BIC(simetrico)=%.2f  BIC(assimetrico)=%.2f  dBIC=%.2f\n", bic0, bic1, bic1-bic0))
cat(sprintf("    BF_10 (assimetria vs simetria) = %.3f   => BF_01 = %.2f\n", bf10_bic, 1/bf10_bic))
lr<-2*(as.numeric(logLik(m1))-as.numeric(logLik(m0)))
cat(sprintf("    (razao de verossimilhanca: chi2(1)=%.2f, p=%.3f)\n\n", lr, pchisq(lr,1,lower.tail=FALSE)))

# ---- (b) Savage-Dickey em delta = theta_rec - theta_exp = 0 ----
# Gibbs no modelo assimetrico com prior N(0, psd^2) em cada coef de inclinacao;
# delta tem prior N(0, 2 psd^2). BF_01 = post0/prior0.
gibbs_delta<-function(psd, nd=60000, nb=15000){
  X<-model.matrix(m1); y<-dat$dU; k<-ncol(X)
  V0i<-diag(1/psd^2,k); XtX<-crossprod(X); Xty<-crossprod(X,y); s2<-var(y)
  ie<-which(colnames(X)=="I(dY * (1 - D))"); ir<-which(colnames(X)=="I(dY * D)")
  dlt<-numeric(nd-nb)
  for(it in 1:nd){Vn<-solve(V0i+XtX/s2);b<-as.numeric(Vn%*%(Xty/s2)+t(chol(Vn))%*%rnorm(k))
   s2<-1/rgamma(1,(0.02+length(y))/2,(0.02+sum((y-X%*%b)^2))/2); if(it>nb) dlt[it-nb]<-b[ir]-b[ie]}
  dlt
}
cat("(b) Savage-Dickey (BF_01 = simetria vs assimetria) por escala de prior:\n")
for(psd in c(0.25,0.5,1,10)){
  d<-gibbs_delta(psd)
  post0<-dnorm(0,mean(d),sd(d)); prior0<-dnorm(0,0,sqrt(2)*psd)
  cat(sprintf("    prior sd(theta)=%-5.2g : BF_01=%.2f  (BF_10=%.2f)  [P(delta>0)=%.2f]\n",
              psd, post0/prior0, prior0/post0, mean(d>0)))
}
cat("\nNota: prior difuso (sd=10) infla BF_01 artificialmente (paradoxo de Lindley);\n")
cat("a aprox. por BIC e os priors sensatos (sd~0.25-0.5) sao os numeros defensaveis.\n")

saveRDS(list(bf10_bic=bf10_bic, bic1=bic1, bic0=bic0, lr=lr,
             p_lr=pchisq(lr,1,lower.tail=FALSE)),
        file.path(DIR_CMP,"bayes_factor.rds"))
cat("\n-> salvo: saida/comparacao/bayes_factor.rds\n")
