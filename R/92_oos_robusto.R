# =============================================================================
# 92_oos_robusto.R  -- OOS robusto: mais janelas, horizontes h=1 e h=4,
# 3 modelos (BVAR hierarquico, VAR(4), passeio aleatorio) e 3 metricas:
#   RMSE (acuracia pontual), log-score (densidade), CRPS (regra propria robusta).
# Objetivo: testar se a densidade preditiva bayesiana se sustenta.
# Salva saida/comparacao/oos_robusto.rds e tabela LaTeX.
# =============================================================================

suppressMessages({ library(BVAR); library(vars) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260618)

Y <- matriz_sistema(); lags <- 4; n <- nrow(Y)
iy <- which(VARS_SISTEMA == "ygap"); iu <- which(VARS_SISTEMA == "ugap")

# prior BVAR com psi fixado a partir da variancia dos dados de TREINO
# (evita o passo ARIMA-automatico que falha em amostras curtas; sem vazamento)
priors_treino <- function(Ytr) {
  v <- apply(Ytr, 2, var)
  bv_priors(hyper = 'auto',
            mn = bv_minnesota(lambda = bv_lambda(), alpha = bv_alpha(), var = 1e7,
                              psi = bv_psi(mode = v, min = v/1e3, max = v*1e3)),
            soc = bv_soc())
}

# ---- regras de pontuacao ----
crps_norm <- function(y, mu, sig) {           # CRPS fechado p/ Normal
  z <- (y - mu) / sig
  sig * (z * (2*pnorm(z) - 1) + 2*dnorm(z) - 1/sqrt(pi))
}
crps_ens <- function(d, y) {                  # CRPS p/ ensemble (Gneiting-Raftery)
  d <- sort(d); m <- length(d)
  mean(abs(d - y)) - sum((2*seq_len(m) - m - 1) * d) / (m^2)
}
ls_norm <- function(y, mu, sig) dnorm(y, mu, sig, log = TRUE)

# ---- avaliacao para um horizonte h ----
avaliar_h <- function(h, origem_ini = 40) {
  origens <- origem_ini:(n - h)
  acc <- list()
  for (t in origens) {
    Ytr <- Y[1:t, ]; real <- Y[t + h, ]
    # BVAR
    fb <- bvar(Ytr, lags = lags, n_draw = 9000, n_burn = 3000,
               priors = priors_treino(Ytr), verbose = FALSE)
    fc <- predict(fb, horizon = h)$fcast      # [draws, h, vars]
    dy <- fc[, h, iy]; du <- fc[, h, iu]
    # VAR(4)
    vv <- VAR(Ytr, p = lags, type = "const"); pv <- predict(vv, n.ahead = h)
    vy <- pv$fcst$ygap[h, ]; vu <- pv$fcst$ugap[h, ]
    sdvy <- (vy["upper"] - vy["lower"])/(2*1.96); sdvu <- (vu["upper"] - vu["lower"])/(2*1.96)
    # passeio aleatorio (RW): fc = ultimo valor; sd = sd das diferencas * sqrt(h)
    rwy <- Ytr[t, iy]; rwu <- Ytr[t, iu]
    sdry <- sd(diff(Ytr[, iy]))*sqrt(h); sdru <- sd(diff(Ytr[, iu]))*sqrt(h)
    acc[[length(acc)+1]] <- data.frame(
      # erros^2
      e_bv_y=(real[iy]-mean(dy))^2, e_va_y=(real[iy]-vy["fcst"])^2, e_rw_y=(real[iy]-rwy)^2,
      e_bv_u=(real[iu]-mean(du))^2, e_va_u=(real[iu]-vu["fcst"])^2, e_rw_u=(real[iu]-rwu)^2,
      # log-score
      ls_bv_y=ls_norm(real[iy],mean(dy),sd(dy)), ls_va_y=ls_norm(real[iy],vy["fcst"],sdvy), ls_rw_y=ls_norm(real[iy],rwy,sdry),
      ls_bv_u=ls_norm(real[iu],mean(du),sd(du)), ls_va_u=ls_norm(real[iu],vu["fcst"],sdvu), ls_rw_u=ls_norm(real[iu],rwu,sdru),
      # CRPS
      cr_bv_y=crps_ens(dy,real[iy]), cr_va_y=crps_norm(real[iy],vy["fcst"],sdvy), cr_rw_y=crps_norm(real[iy],rwy,sdry),
      cr_bv_u=crps_ens(du,real[iu]), cr_va_u=crps_norm(real[iu],vu["fcst"],sdvu), cr_rw_u=crps_norm(real[iu],rwu,sdru))
  }
  do.call(rbind, acc)
}

resumo_h <- function(R, h) {
  data.frame(
    h = h,
    metrica = c("RMSE ygap","RMSE ugap","LogScore ygap","LogScore ugap","CRPS ygap","CRPS ugap"),
    BVAR = c(sqrt(mean(R$e_bv_y)), sqrt(mean(R$e_bv_u)), mean(R$ls_bv_y), mean(R$ls_bv_u), mean(R$cr_bv_y), mean(R$cr_bv_u)),
    VAR  = c(sqrt(mean(R$e_va_y)), sqrt(mean(R$e_va_u)), mean(R$ls_va_y), mean(R$ls_va_u), mean(R$cr_va_y), mean(R$cr_va_u)),
    RW   = c(sqrt(mean(R$e_rw_y)), sqrt(mean(R$e_rw_u)), mean(R$ls_rw_y), mean(R$ls_rw_u), mean(R$cr_rw_y), mean(R$cr_rw_u)))
}

cat("================ OOS robusto ================\n")
R1 <- avaliar_h(1); S1 <- resumo_h(R1, 1)
R4 <- avaliar_h(4); S4 <- resumo_h(R4, 4)
S <- rbind(S1, S4)
# melhor modelo: RMSE/CRPS menor melhor; LogScore maior melhor
melhor <- apply(S[,c("BVAR","VAR","RW")], 1, function(x) {
  nm <- c("BVAR","VAR","RW")
  if (grepl("LogScore", S$metrica[1])) NA else NA })
cat(sprintf("n origens h=1: %d ; h=4: %d\n\n", nrow(R1), nrow(R4)))
print(transform(S, BVAR=round(BVAR,3), VAR=round(VAR,3), RW=round(RW,3)))

# vencedor por linha
venc <- character(nrow(S))
for (i in 1:nrow(S)) {
  v <- c(BVAR=S$BVAR[i], VAR=S$VAR[i], RW=S$RW[i])
  venc[i] <- if (grepl("LogScore", S$metrica[i])) names(which.max(v)) else names(which.min(v))
}
S$vencedor <- venc
cat("\nVencedores:\n"); print(S[,c("h","metrica","vencedor")])

saveRDS(list(R1=R1, R4=R4, S=S), file.path(DIR_CMP, "oos_robusto.rds"))

# ---- tabela LaTeX (so se BVAR competitivo em CRPS) ----
fmt <- function(x,d=3) formatC(x, format="f", digits=d)
linhas <- ""
for (i in 1:nrow(S))
  linhas <- paste0(linhas, "$h{=}",S$h[i],"$ & ", S$metrica[i], " & ",
                   fmt(S$BVAR[i]), " & ", fmt(S$VAR[i]), " & ", fmt(S$RW[i]),
                   " & ", S$vencedor[i], " \\\\\n")
tab <- paste0("\\begin{tabular}{llcccc}\n\\toprule\n",
  "Horizon & Metric & BVAR & VAR & RW & Best \\\\\n\\midrule\n", linhas,
  "\\bottomrule\n\\end{tabular}\n")
writeLines(tab, file.path(DIR_TAB, "tab_oos_robusto.tex"))
cat("\n-> salvo: saida/comparacao/oos_robusto.rds e saida/tabelas/tab_oos_robusto.tex\n")
