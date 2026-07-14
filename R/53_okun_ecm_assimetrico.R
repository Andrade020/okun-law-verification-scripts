# =============================================================================
# 53_okun_ecm_assimetrico.R  -- teste CORRETO da assimetria de Okun:
# modelo de correcao de erros (ECM) bayesiano com dinamica de curto prazo
# dependente de regime. Separa o LONGO PRAZO (cointegracao) do CURTO PRAZO
# (resposta de emprego a variacoes do produto), que e onde o entesouramento
# de mao de obra atua. Residuos brancos => inferencia valida.
#
#   dU_t = c + gamma*ECT_{t-1} + theta_exp*dY_t*(1-D) + theta_rec*dY_t*D
#              + phi*dU_{t-1} + e_t
#   ECT_{t-1} = residuo da regressao de cointegracao (u sobre y, em nivel)
#   Hipotese de entesouramento: theta_exp > theta_rec
# Tambem testa correcao de erro assimetrica (gamma_exp vs gamma_rec).
# =============================================================================

source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260618)
df <- carregar_dados(); n <- nrow(df)

# --- termo de correcao de erro (residuo da cointegracao em nivel) ---
coint <- lm(ugap ~ ygap, data = df)
ect <- residuals(coint)                       # ECT_t
b_lr <- coef(coint)["ygap"]                   # beta de longo prazo (~0.53)

dU <- diff(df$ugap); dY <- diff(df$ygap)
D  <- df$recessao_codace[-1]                  # regime contemporaneo (t=2..n)
ectL <- ect[-n]                               # ECT_{t-1}
dUl  <- c(NA, dU[-length(dU)])                # dU_{t-1}

dat <- data.frame(dU, dY, D, ectL, dUl)[-1, ] # descarta 1a linha (lag)

acf1 <- function(r){ r<-r-mean(r); sum(r[-1]*r[-length(r)])/sum(r^2) }

gibbs <- function(y, X, ndraw=50000, nburn=12000, psd=10) {
  k<-ncol(X); V0i<-diag(1/psd^2, k); XtX<-crossprod(X); Xty<-crossprod(X,y); s2<-var(y)
  B<-matrix(NA,ndraw-nburn,k); S2<-numeric(ndraw-nburn)
  for (it in 1:ndraw){
    Vn<-solve(V0i+XtX/s2); bn<-Vn%*%(Xty/s2)
    b<-as.numeric(bn+t(chol(Vn))%*%rnorm(k))
    s2<-1/rgamma(1,(0.02+length(y))/2,(0.02+sum((y-X%*%b)^2))/2)
    if(it>nburn){B[it-nburn,]<-b; S2[it-nburn]<-s2}
  }
  colnames(B)<-colnames(X); list(B=B,S2=S2)
}
q3<-function(x) quantile(x,c(0.025,0.5,0.975))

cat("================ ECM assimetrico de Okun ================\n")
cat(sprintf("beta de longo prazo (cointegracao): %.3f\n\n", b_lr))

# ---- (1) assimetria de CURTO PRAZO (theta_exp vs theta_rec) ----
X1 <- with(dat, cbind(const=1, ect=ectL, th_exp=dY*(1-D), th_rec=dY*D, phi=dUl))
g1 <- gibbs(dat$dU, X1)
th_exp <- g1$B[,"th_exp"]; th_rec <- g1$B[,"th_rec"]; gam <- g1$B[,"ect"]
p_short <- mean(th_exp > th_rec)
cat("(1) Resposta de curto prazo por regime:\n")
cat(sprintf("    theta_exp = %.3f  IC[%.3f, %.3f]\n", median(th_exp), q3(th_exp)[1], q3(th_exp)[3]))
cat(sprintf("    theta_rec = %.3f  IC[%.3f, %.3f]\n", median(th_rec), q3(th_rec)[1], q3(th_rec)[3]))
cat(sprintf("    gamma (correcao de erro) = %.3f  IC[%.3f, %.3f]\n", median(gam), q3(gam)[1], q3(gam)[3]))
cat(sprintf("    >> P(theta_exp > theta_rec | dados) = %.4f\n", p_short))
# checagem: residuos brancos?
res1 <- dat$dU - X1 %*% apply(g1$B,2,mean)
cat(sprintf("    acf1 dos residuos = %.3f (proximo de 0 => bem especificado)\n\n", acf1(res1)))

# ---- (2) correcao de erro ASSIMETRICA (gamma_exp vs gamma_rec) ----
X2 <- with(dat, cbind(const=1, g_exp=ectL*(1-D), g_rec=ectL*D, dY=dY, phi=dUl))
g2 <- gibbs(dat$dU, X2)
ge <- g2$B[,"g_exp"]; gr <- g2$B[,"g_rec"]
p_adj <- mean(gr < ge)     # ajuste mais rapido (mais negativo) em recessao?
cat("(2) Velocidade de ajustamento por regime:\n")
cat(sprintf("    gamma_exp = %.3f ; gamma_rec = %.3f\n", median(ge), median(gr)))
cat(sprintf("    >> P(gamma_rec < gamma_exp | dados) = %.4f\n\n", p_adj))

# ---- figura: resposta de curto prazo por regime (ECM) ----
png(file.path(DIR_FIG,"fig8_ecm_asym.png"), width=1300, height=900, res=165)
de<-density(th_exp); dr<-density(th_rec)
plot(de, xlim=range(c(de$x,dr$x)), ylim=c(0,max(de$y,dr$y)*1.05), lwd=2, col="navy",
     main="Short-run Okun response by regime (asymmetric ECM)",
     xlab=expression(paste("short-run response  ", theta)))
polygon(de, col=rgb(0,0,0.5,0.2), border="navy")
polygon(dr, col=rgb(0.7,0,0,0.2), border="firebrick")
lines(dr, lwd=2, col="firebrick"); abline(v=0, lty=3)
legend("topleft", c(sprintf("expansion  (med %.2f)", median(th_exp)),
                    sprintf("recession  (med %.2f)", median(th_rec))),
       fill=c(rgb(0,0,0.5,0.2),rgb(0.7,0,0,0.2)), border=c("navy","firebrick"), bty="n")
dev.off()

saveRDS(list(b_lr=b_lr, short=list(th_exp=q3(th_exp), th_rec=q3(th_rec),
             gamma=q3(gam), p_short=p_short, acf1=acf1(res1)),
             adj=list(g_exp=q3(ge), g_rec=q3(gr), p_adj=p_adj)),
        file.path(DIR_CMP,"okun_ecm.rds"))

fmt<-function(x,d=3) formatC(x,format="f",digits=d)
tab <- paste0("\\begin{tabular}{lccc}\n\\toprule\n",
 "Parameter & Median & 95\\% interval & \\\\\n\\midrule\n",
 "$\\gamma$ (error correction) & ", fmt(median(gam)), " & [", fmt(q3(gam)[1]), ", ", fmt(q3(gam)[3]), "] & \\\\\n",
 "$\\theta_{\\text{exp}}$ (short-run, expansion) & ", fmt(median(th_exp)), " & [", fmt(q3(th_exp)[1]), ", ", fmt(q3(th_exp)[3]), "] & \\\\\n",
 "$\\theta_{\\text{rec}}$ (short-run, recession) & ", fmt(median(th_rec)), " & [", fmt(q3(th_rec)[1]), ", ", fmt(q3(th_rec)[3]), "] & $P(\\theta_{\\text{exp}}{>}\\theta_{\\text{rec}})=", fmt(p_short), "$ \\\\\n",
 "\\bottomrule\n\\end{tabular}\n")
writeLines(tab, file.path(DIR_TAB,"tab_ecm.tex"))
cat("-> salvo: okun_ecm.rds e tab_ecm.tex\n")
