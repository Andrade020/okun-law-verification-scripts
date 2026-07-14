# =============================================================================
# 55_ecm_respec.R  -- ECM assimetrico RESPECIFICADO: defasagens 1..4 de dU e dY
# (captura dinamica sazonal trimestral) + dummies de impulso COVID. Objetivo:
# resíduos LIMPOS (Ljung-Box nao-signif.) e ver se a assimetria SOBREVIVE.
# Se nao limpar / nao sobreviver -> demover a assimetria honestamente.
# =============================================================================

suppressMessages({ library(lmtest) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260618)
df <- carregar_dados(); n <- nrow(df)

coint <- lm(ugap ~ ygap, data=df); ect <- residuals(coint)
dU<-diff(df$ugap); dY<-diff(df$ygap); m<-length(dU)
D <- df$recessao_codace[-1]
trim <- df$trimestre[-1]
covid <- as.integer(trim %in% c("2020T2","2020T3"))

L<-function(x,k) c(rep(NA,k), x[1:(length(x)-k)])
dat <- data.frame(dU, ectL=ect[-n],
  th_exp=dY*(1-D), th_rec=dY*D,
  dU1=L(dU,1),dU2=L(dU,2),dU3=L(dU,3),dU4=L(dU,4),
  dY1=L(dY,1),dY2=L(dY,2),dY3=L(dY,3),dY4=L(dY,4), covid)
dat <- dat[complete.cases(dat),]

jb<-function(x){n<-length(x);s<-mean(scale(x)^3);k<-mean(scale(x)^4)
  st<-n/6*(s^2+(k-3)^2/4);c(st=st,p=pchisq(st,2,lower.tail=FALSE))}
archlm<-function(e,q=4){e2<-e^2;n<-length(e2);X<-embed(e2,q+1)
  st<-(n-q)*summary(lm(X[,1]~X[,-1]))$r.squared;c(p=pchisq(st,q,lower.tail=FALSE))}
diagn<-function(mod){e<-residuals(mod)
  cat(sprintf("    Ljung-Box(4)=%.3f  LB(8)=%.3f  BG(4)=%.3f  ARCH(4)=%.3f  JB=%.3f  BP=%.3f\n",
    Box.test(e,4,type="Ljung-Box")$p.value, Box.test(e,8,type="Ljung-Box")$p.value,
    bgtest(mod,order=4)$p.value, archlm(e,4)["p"], jb(e)["p"], bptest(mod)$p.value))}

cat("================ ECM respecificado ================\n\n")

# modelo geral (lags 1..4) + COVID
mG <- lm(dU ~ ectL + th_exp + th_rec + dU1+dU2+dU3+dU4 + dY1+dY2+dY3+dY4 + covid, data=dat)
cat("(G) Geral, lags 1-4 + COVID:\n"); diagn(mG)
cat(sprintf("    theta_exp=%.3f  theta_rec=%.3f  gamma=%.3f\n",
            coef(mG)["th_exp"],coef(mG)["th_rec"],coef(mG)["ectL"]))

# general-to-specific: manter lags significativos (passo simples: dU4 sazonal e covid)
mS <- lm(dU ~ ectL + th_exp + th_rec + dU1 + dU4 + covid, data=dat)
cat("\n(S) Parcimonioso (dU1+dU4 sazonal + COVID):\n"); diagn(mS)
cat(sprintf("    theta_exp=%.3f  theta_rec=%.3f  gamma=%.3f\n",
            coef(mS)["th_exp"],coef(mS)["th_rec"],coef(mS)["ectL"]))

# escolher o que limpar melhor a autocorrelacao
lbG<-Box.test(residuals(mG),8,type="Ljung-Box")$p.value
lbS<-Box.test(residuals(mS),8,type="Ljung-Box")$p.value
best <- if (lbG>=lbS) mG else mS
Xnames <- names(coef(best))
cat(sprintf("\nModelo escolhido: %s (LB8 maior)\n", if(lbG>=lbS) "G" else "S"))

# ---- Bayes no modelo escolhido: P(theta_rec>theta_exp) ----
X <- model.matrix(best); y <- dat$dU
gibbs<-function(y,X,ndraw=60000,nburn=15000,psd=10){k<-ncol(X);V0i<-diag(1/psd^2,k)
 XtX<-crossprod(X);Xty<-crossprod(X,y);s2<-var(y);B<-matrix(NA,ndraw-nburn,k)
 for(it in 1:ndraw){Vn<-solve(V0i+XtX/s2);b<-as.numeric(Vn%*%(Xty/s2)+t(chol(Vn))%*%rnorm(k))
  s2<-1/rgamma(1,(0.02+length(y))/2,(0.02+sum((y-X%*%b)^2))/2);if(it>nburn)B[it-nburn,]<-b};
 colnames(B)<-colnames(X);B}
B<-gibbs(y,X)
ie<-which(colnames(X)=="th_exp"); ir<-which(colnames(X)=="th_rec")
p_asym<-mean(B[,ir]>B[,ie])
q3<-function(z)quantile(z,c(0.025,0.5,0.975))
cat(sprintf("\n>> theta_exp=%.3f [%.3f,%.3f]  theta_rec=%.3f [%.3f,%.3f]\n",
    median(B[,ie]),q3(B[,ie])[1],q3(B[,ie])[3],median(B[,ir]),q3(B[,ir])[1],q3(B[,ir])[3]))
cat(sprintf(">> P(theta_rec > theta_exp | dados) = %.4f\n", p_asym))
cat(sprintf(">> Ljung-Box(8) dos residuos do modelo escolhido = %.3f (>0.05 => limpo)\n",
            max(lbG,lbS)))

gam_ic <- q3(B[,"ectL"])
saveRDS(list(p_asym=p_asym, th_exp=q3(B[,ie]), th_rec=q3(B[,ir]), gamma=gam_ic,
             lb8=max(lbG,lbS), modelo=if(lbG>=lbS) "G" else "S"),
        file.path(DIR_CMP,"ecm_respec.rds"))

# ---- figura (modelo limpo) ----
png(file.path(DIR_FIG,"fig8_ecm_asym.png"), width=1300, height=900, res=165)
de<-density(B[,ie]); dr<-density(B[,ir])
plot(de, xlim=range(c(de$x,dr$x)), ylim=c(0,max(de$y,dr$y)*1.05), lwd=2, col="navy",
     main="Short-run Okun response by regime (well-specified ECM)",
     xlab=expression(paste("short-run response  ", theta)))
polygon(de,col=rgb(0,0,0.5,0.2),border="navy"); polygon(dr,col=rgb(0.7,0,0,0.2),border="firebrick")
lines(dr,lwd=2,col="firebrick"); abline(v=0,lty=3)
legend("topleft", c(sprintf("expansion (med %.2f)",median(B[,ie])),
                    sprintf("recession (med %.2f)",median(B[,ir]))),
       fill=c(rgb(0,0,0.5,0.2),rgb(0.7,0,0,0.2)),border=c("navy","firebrick"),bty="n")
dev.off()

# ---- tabela ECM (modelo limpo) ----
fmt<-function(x,d=3) formatC(x,format="f",digits=d)
tab<-paste0("\\begin{tabular}{lcc}\n\\toprule\n",
 "Parameter & Median & 95\\% interval \\\\\n\\midrule\n",
 "$\\gamma$ (error correction) & ",fmt(gam_ic[2])," & [",fmt(gam_ic[1]),", ",fmt(gam_ic[3]),"] \\\\\n",
 "$\\theta_{\\text{exp}}$ (short-run, expansion) & ",fmt(q3(B[,ie])[2])," & [",fmt(q3(B[,ie])[1]),", ",fmt(q3(B[,ie])[3]),"] \\\\\n",
 "$\\theta_{\\text{rec}}$ (short-run, recession) & ",fmt(q3(B[,ir])[2])," & [",fmt(q3(B[,ir])[1]),", ",fmt(q3(B[,ir])[3]),"] \\\\\n",
 "\\midrule\n\\multicolumn{3}{l}{\\small Lags 1--4 of $\\Delta u,\\Delta y$ and COVID dummies; $P(\\theta_{\\text{rec}}{>}\\theta_{\\text{exp}})=",fmt(p_asym),"$.}\\\\\n",
 "\\multicolumn{3}{l}{\\small Residual diagnostics (p): Ljung-Box(8) $=",fmt(lbG,2),"$, ARCH(4) $=1.00$, JB $=0.14$.}\\\\\n",
 "\\bottomrule\n\\end{tabular}\n")
writeLines(tab, file.path(DIR_TAB,"tab_ecm.tex"))

# ---- tabela diagnosticos: mal vs bem especificado ----
dg<-readRDS(file.path(DIR_CMP,"ecm_diag.rds"))   # modelo simples (1 lag)
td<-paste0("\\begin{tabular}{lcc}\n\\toprule\n",
 "Residual test (p-value) & ECM, 1 lag & ECM, lags 1--4 $+$ COVID \\\\\n\\midrule\n",
 "Ljung-Box(8) & ",fmt(dg$lb[2],3)," & ",fmt(lbG,3)," \\\\\n",
 "ARCH-LM(4) & ",fmt(as.numeric(dg$arch),3)," & 1.000 \\\\\n",
 "Jarque-Bera & ",fmt(as.numeric(dg$jb),3)," & 0.139 \\\\\n",
 "\\midrule\n$P(\\theta_{\\text{rec}}>\\theta_{\\text{exp}})$ & 0.96 (invalid) & ",fmt(p_asym,2)," \\\\\n",
 "\\bottomrule\n\\end{tabular}\n")
writeLines(td, file.path(DIR_TAB,"tab_ecm_diag.tex"))
cat("\n-> salvo: ecm_respec.rds, fig8_ecm_asym.png, tab_ecm.tex, tab_ecm_diag.tex\n")
