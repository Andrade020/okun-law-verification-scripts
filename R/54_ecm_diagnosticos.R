# =============================================================================
# 54_ecm_diagnosticos.R  -- bateria honesta de diagnosticos do ECM assimetrico:
#  (1) autocorrelacao de ordem superior (Ljung-Box, Breusch-Godfrey)
#  (2) heterocedasticidade (Breusch-Pagan) e efeitos ARCH (ARCH-LM)
#  (3) normalidade (Jarque-Bera)
#  (4) COINTEGRACAO: ADF (Engle-Granger) no residuo de longo prazo
#  (5) robustez a COVID: ECM com dummies de impulso 2020 + reteste da assimetria
# =============================================================================

suppressMessages({ library(lmtest); library(urca) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260618)
df <- carregar_dados(); n <- nrow(df)

coint <- lm(ugap ~ ygap, data=df); ect <- residuals(coint)
dU<-diff(df$ugap); dY<-diff(df$ygap); D<-df$recessao_codace[-1]
ectL<-ect[-n]; dUl<-c(NA, dU[-length(dU)])
dat <- data.frame(dU,dY,D,ectL,dUl, trim=df$trimestre[-1])[-1,]

modE <- lm(dU ~ ectL + I(dY*(1-D)) + I(dY*D) + dUl, data=dat)
e <- residuals(modE)

jb <- function(x){n<-length(x); s<-mean(scale(x,scale=TRUE)^3); k<-mean(scale(x,scale=TRUE)^4)
  stat<-n/6*(s^2+(k-3)^2/4); c(stat=stat, p=pchisq(stat,2,lower.tail=FALSE))}
archlm <- function(e,q=4){e2<-e^2; n<-length(e2)
  X<-embed(e2,q+1); m<-lm(X[,1]~X[,-1]); r2<-summary(m)$r.squared
  stat<-(n-q)*r2; c(stat=stat, p=pchisq(stat,q,lower.tail=FALSE))}

cat("================ Diagnosticos do ECM assimetrico ================\n\n")
cat("(1) Autocorrelacao:\n")
for (L in c(4,8,12)){bt<-Box.test(e,lag=L,type="Ljung-Box")
  cat(sprintf("    Ljung-Box(%d): stat=%.2f  p=%.3f\n",L,bt$statistic,bt$p.value))}
bg<-bgtest(modE,order=4); cat(sprintf("    Breusch-Godfrey(4): LM=%.2f  p=%.3f\n",bg$statistic,bg$p.value))

cat("\n(2) Heterocedasticidade / ARCH:\n")
bp<-bptest(modE); cat(sprintf("    Breusch-Pagan: LM=%.2f  p=%.3f\n",bp$statistic,bp$p.value))
a<-archlm(e,4); cat(sprintf("    ARCH-LM(4):    LM=%.2f  p=%.3f\n",a["stat"],a["p"]))

cat("\n(3) Normalidade:\n")
j<-jb(e); cat(sprintf("    Jarque-Bera: stat=%.2f  p=%.3f\n",j["stat"],j["p"]))

cat("\n(4) Cointegracao (Engle-Granger): ADF no residuo de longo prazo\n")
adf<-ur.df(ect, type="none", selectlags="AIC")
cat(sprintf("    ADF stat = %.3f  (criticos EG ~ -3.34 a 5%%, -2.76 a 10%%)\n", adf@teststat[1]))
cat(sprintf("    gamma (ECM) = %.3f, p = %.4f  (gamma<0 signif. => cointegracao)\n",
            coef(modE)["ectL"], summary(modE)$coefficients["ectL","Pr(>|t|)"]))

# ---- (5) robustez a COVID ----
cat("\n(5) ECM com dummies de impulso COVID (2020T2, 2020T3):\n")
covid <- as.integer(dat$trim %in% c("2020T2","2020T3"))
modC <- lm(dU ~ ectL + I(dY*(1-D)) + I(dY*D) + dUl + covid, data=dat)
ec <- residuals(modC)
cat(sprintf("    theta_exp=%.3f  theta_rec=%.3f  (dif=%.3f)\n",
            coef(modC)["I(dY * (1 - D))"], coef(modC)["I(dY * D)"],
            coef(modC)["I(dY * D)"]-coef(modC)["I(dY * (1 - D))"]))
for (L in c(4,8)){bt<-Box.test(ec,lag=L,type="Ljung-Box")
  cat(sprintf("    Ljung-Box(%d): p=%.3f\n",L,bt$p.value))}
cat(sprintf("    ARCH-LM(4): p=%.3f   Jarque-Bera: p=%.3f   Breusch-Pagan: p=%.3f\n",
            archlm(ec,4)["p"], jb(ec)["p"], bptest(modC)$p.value))

# Bayes: P(theta_rec>theta_exp) no modelo com COVID
gibbs<-function(y,X,ndraw=40000,nburn=10000,psd=10){k<-ncol(X);V0i<-diag(1/psd^2,k)
 XtX<-crossprod(X);Xty<-crossprod(X,y);s2<-var(y);B<-matrix(NA,ndraw-nburn,k)
 for(it in 1:ndraw){Vn<-solve(V0i+XtX/s2);b<-as.numeric(Vn%*%(Xty/s2)+t(chol(Vn))%*%rnorm(k))
  s2<-1/rgamma(1,(0.02+length(y))/2,(0.02+sum((y-X%*%b)^2))/2);if(it>nburn)B[it-nburn,]<-b};B}
Xc<-with(dat,cbind(1,ectL,dY*(1-D),dY*D,dUl,covid))
Bc<-gibbs(dat$dU,Xc); p_c<-mean(Bc[,4]>Bc[,3])
cat(sprintf("    >> P(theta_rec > theta_exp | dados, com COVID) = %.4f  [sem COVID era 0.97]\n", p_c))

saveRDS(list(lb=sapply(c(4,8,12),function(L)Box.test(e,lag=L,type="Ljung-Box")$p.value),
             bg=bg$p.value, bp=bp$p.value, arch=a["p"], jb=j["p"],
             adf=adf@teststat[1], gamma_p=summary(modE)$coefficients["ectL","Pr(>|t|)"],
             covid=list(p_asym=p_c, lb4=Box.test(ec,4,type="Ljung-Box")$p.value,
                        arch=archlm(ec,4)["p"], jb=jb(ec)["p"])),
        file.path(DIR_CMP,"ecm_diag.rds"))
cat("\n-> salvo: saida/comparacao/ecm_diag.rds\n")
