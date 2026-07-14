# =============================================================================
# 60_robustez_hp.R  -- ROBUSTEZ a medida de hiato (apendice): refaz os resultados
# centrais com hiatos via filtro Hodrick-Prescott (lambda=1600) em vez das series
# do IBRE/FGV. Hiato do produto = 100*(log PIB - tendencia HP); hiato do trabalho
# (utilizacao) = -(desemprego - tendencia HP). Reroda: (a) Okun OLS+DOLS,
# (b) BVAR unidirecionalidade, (c) ECM assimetria. Compara com o baseline IBRE.
# =============================================================================

suppressMessages({ library(BVAR); library(sandwich); library(lmtest) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260618)

# ---- HP filter (implementacao direta) ----
hp <- function(y, lambda=1600){ n<-length(y); I<-diag(n)
  D<-diff(diff(I)); solve(I + lambda*crossprod(D), y) }

raw <- read.csv(file.path(DIR_DADOS,"dados_hp_raw.csv"), stringsAsFactors=FALSE)
raw$tau_y <- hp(raw$log_pib); raw$tau_u <- hp(raw$desemprego)
raw$ygap_hp <- 100*(raw$log_pib - raw$tau_y)
raw$ugap_hp <- -(raw$desemprego - raw$tau_u)        # utilizacao: + = mercado apertado

# alinhar a 2012T2..2025T2
raw$q <- raw$trimestre
ini<-which(raw$q=="2012Q2"); fim<-which(raw$q=="2025Q2")
hpd <- raw[ini:fim, c("q","ygap_hp","ugap_hp")]

base <- carregar_dados()                              # tem Cambio/IPCA/Selic/recessao
stopifnot(nrow(hpd)==nrow(base))
df <- data.frame(ygap=hpd$ygap_hp, ugap=hpd$ugap_hp,
                 Cambio=base$Cambio, IPCA=base$IPCA, Selic=base$Selic,
                 recessao_codace=base$recessao_codace)

cat("================ ROBUSTEZ: hiatos via HP ================\n")
cat(sprintf("corr(ygap_HP, ygap_IBRE)=%.2f  corr(ugap_HP, ugap_IBRE)=%.2f\n\n",
            cor(df$ygap, base$ygap), cor(df$ugap, base$ugap)))

# ---- (a) Okun OLS + DOLS ----
m<-lm(ugap~ygap,data=df); V<-vcovHC(m,"HC3")
b<-coef(m)["ygap"]; se<-sqrt(V["ygap","ygap"])
cat(sprintf("(a) Okun OLS: beta=%.3f  IC95=[%.3f,%.3f]  (IBRE: 0.529)\n",
            b, b-1.96*se, b+1.96*se))
n<-nrow(df); dyg<-c(NA,diff(df$ygap))
dols<-lm(ugap~ygap+I(c(dyg[-1],NA))+I(c(NA,dyg[-n])),data=df)
bd<-coef(dols)["ygap"]; sed<-sqrt(NeweyWest(dols,lag=2)["ygap","ygap"])
cat(sprintf("    DOLS: beta_LP=%.3f [%.3f,%.3f]  (IBRE: 0.553)\n", bd, bd-1.96*sed, bd+1.96*sed))

# ---- (b) BVAR unidirecionalidade ----
Y<-as.matrix(df[,VARS_SISTEMA])
v<-apply(Y,2,var)
pr<-bv_priors(hyper="auto",
   mn=bv_minnesota(lambda=bv_lambda(),alpha=bv_alpha(),var=1e7,
                   psi=bv_psi(mode=v,min=v/1e3,max=v*1e3)), soc=bv_soc())
f<-bvar(Y,lags=4,n_draw=40000,n_burn=12000,priors=pr,verbose=FALSE)
f$irf<-irf(f,horizon=20,identification=TRUE,fevd=TRUE)
iy<-which(VARS_SISTEMA=="ygap");iu<-which(VARS_SISTEMA=="ugap")
fev<-f$irf$fevd$fevd
p_uni<-mean(fev[,iu,20,iy]>fev[,iy,20,iu])
cat(sprintf("\n(b) BVAR: FEVD ygap->ugap med=%.1f%%  reverso=%.1f%%  P(unidir)=%.3f  (IBRE: 0.984)\n",
            100*median(fev[,iu,20,iy]),100*median(fev[,iy,20,iu]),p_uni))

# ---- (c) ECM assimetrico (spec limpa: lags 1-4 + COVID) ----
coint<-lm(ugap~ygap,data=df); ect<-residuals(coint)
dU<-diff(df$ugap);dY<-diff(df$ygap);D<-df$recessao_codace[-1]
trim<-hpd$q[-1]; covid<-as.integer(trim %in% c("2020Q2","2020Q3"))
L<-function(x,k)c(rep(NA,k),x[1:(length(x)-k)])
dat<-data.frame(dU,ectL=ect[-n],th_exp=dY*(1-D),th_rec=dY*D,
  dU1=L(dU,1),dU2=L(dU,2),dU3=L(dU,3),dU4=L(dU,4),
  dY1=L(dY,1),dY2=L(dY,2),dY3=L(dY,3),dY4=L(dY,4),covid)
dat<-dat[complete.cases(dat),]
mE<-lm(dU~ectL+th_exp+th_rec+dU1+dU2+dU3+dU4+dY1+dY2+dY3+dY4+covid,data=dat)
lb8<-Box.test(residuals(mE),8,type="Ljung-Box")$p.value
X<-model.matrix(mE);y<-dat$dU
gibbs<-function(y,X,nd=40000,nb=10000,psd=10){k<-ncol(X);V0i<-diag(1/psd^2,k)
 XtX<-crossprod(X);Xty<-crossprod(X,y);s2<-var(y);B<-matrix(NA,nd-nb,k)
 for(it in 1:nd){Vn<-solve(V0i+XtX/s2);b<-as.numeric(Vn%*%(Xty/s2)+t(chol(Vn))%*%rnorm(k))
  s2<-1/rgamma(1,(0.02+length(y))/2,(0.02+sum((y-X%*%b)^2))/2);if(it>nb)B[it-nb,]<-b}
 colnames(B)<-colnames(X);B}
B<-gibbs(y,X)
ie<-which(colnames(X)=="th_exp");ir<-which(colnames(X)=="th_rec")
p_asym<-mean(B[,ir]>B[,ie])
cat(sprintf("(c) ECM: theta_exp=%.3f theta_rec=%.3f  P(rec>exp)=%.3f  (LB8=%.2f)  (IBRE: 0.84)\n",
            median(B[,ie]),median(B[,ir]),p_asym,lb8))

# ---- tabela LaTeX ----
fmt<-function(x,d=3)formatC(x,format="f",digits=d)
tab<-paste0("\\begin{tabular}{lcc}\n\\toprule\n",
 "Result & IBRE/FGV gaps & HP-filter gaps \\\\\n\\midrule\n",
 "Long-run Okun slope $\\beta$ (OLS) & 0.529 & ",fmt(b)," \\\\\n",
 "Long-run Okun slope $\\beta$ (DOLS) & 0.553 & ",fmt(bd)," \\\\\n",
 "$P(\\text{unidirectional channel})$ & 0.984 & ",fmt(p_uni)," \\\\\n",
 "$P(\\theta_{\\text{rec}}>\\theta_{\\text{exp}})$ & 0.88 & ",fmt(p_asym)," \\\\\n",
 "\\bottomrule\n\\end{tabular}\n")
writeLines(tab, file.path(DIR_TAB,"tab_hp.tex"))
saveRDS(list(beta=b,beta_dols=bd,p_uni=p_uni,p_asym=p_asym,lb8=lb8,
             cor_y=cor(df$ygap,base$ygap),cor_u=cor(df$ugap,base$ugap)),
        file.path(DIR_CMP,"robustez_hp.rds"))
cat("\n-> salvo: tab_hp.tex e robustez_hp.rds\n")
