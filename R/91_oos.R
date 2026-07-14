# =============================================================================
# 91_oos.R  -- Comparacao FORA DA AMOSTRA (pseudo-OOS, 1 passo a frente)
# BVAR hierarquico (M1) vs VAR(4) frequentista. Janela expansivel.
# Metricas: RMSE e densidade preditiva logaritmica (log score) para ygap e ugap.
# log score maior = melhor; RMSE menor = melhor.
# Salva saida/comparacao/oos.rds
# =============================================================================

suppressMessages({ library(BVAR); library(vars) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260617)

Y <- matriz_sistema()
lags <- 4
n <- nrow(Y)
origens <- 43:(n - 1)          # prev 44..53 (10 trimestres avaliados)
iy <- which(VARS_SISTEMA == "ygap"); iu <- which(VARS_SISTEMA == "ugap")

pr_bvar <- bv_priors(hyper='auto',
                     mn=bv_minnesota(lambda=bv_lambda(), alpha=bv_alpha(), var=1e7),
                     soc=bv_soc())

logscore_norm <- function(x, draws) dnorm(x, mean(draws), sd(draws), log = TRUE)

res <- data.frame()
for (t in origens) {
  Ytr <- Y[1:t, ]
  real <- Y[t + 1, ]

  # --- BVAR ---
  fb <- bvar(Ytr, lags = lags, n_draw = 12000, n_burn = 4000, priors = pr_bvar,
             verbose = FALSE)
  fc <- predict(fb, horizon = 1)$fcast        # [draws,1,5]
  dy <- fc[, 1, iy]; du <- fc[, 1, iu]
  bvar_ey <- mean(dy); bvar_eu <- mean(du)
  bvar_lsy <- logscore_norm(real[iy], dy); bvar_lsu <- logscore_norm(real[iu], du)

  # --- VAR frequentista ---
  vv <- VAR(Ytr, p = lags, type = "const")
  pv <- predict(vv, n.ahead = 1)
  vy <- pv$fcst$ygap[1, ]; vu <- pv$fcst$ugap[1, ]   # fcst, lower, upper, CI
  # sd implicito a partir do IC de 95%
  sdy <- (vy["upper"] - vy["lower"]) / (2 * 1.96)
  sdu <- (vu["upper"] - vu["lower"]) / (2 * 1.96)
  var_lsy <- dnorm(real[iy], vy["fcst"], sdy, log = TRUE)
  var_lsu <- dnorm(real[iu], vu["fcst"], sdu, log = TRUE)

  res <- rbind(res, data.frame(
    t = t + 1,
    bvar_ey2 = (real[iy] - bvar_ey)^2, var_ey2 = (real[iy] - vy["fcst"])^2,
    bvar_eu2 = (real[iu] - bvar_eu)^2, var_eu2 = (real[iu] - vu["fcst"])^2,
    bvar_lsy = bvar_lsy, var_lsy = var_lsy,
    bvar_lsu = bvar_lsu, var_lsu = var_lsu))
}

resumo <- data.frame(
  metrica = c("RMSE ygap", "RMSE ugap", "LogScore ygap (media)", "LogScore ugap (media)"),
  BVAR = c(sqrt(mean(res$bvar_ey2)), sqrt(mean(res$bvar_eu2)),
           mean(res$bvar_lsy), mean(res$bvar_lsu)),
  VAR  = c(sqrt(mean(res$var_ey2)), sqrt(mean(res$var_eu2)),
           mean(res$var_lsy), mean(res$var_lsu))
)
resumo$vencedor <- ifelse(grepl("RMSE", resumo$metrica),
                          ifelse(resumo$BVAR < resumo$VAR, "BVAR", "VAR"),
                          ifelse(resumo$BVAR > resumo$VAR, "BVAR", "VAR"))

cat("================ OOS  BVAR vs VAR (1 passo, ", length(origens), " trimestres) ================\n\n", sep="")
print(round.data.frame <- data.frame(metrica = resumo$metrica,
      BVAR = round(resumo$BVAR, 3), VAR = round(resumo$VAR, 3),
      vencedor = resumo$vencedor))

saveRDS(list(detalhe = res, resumo = resumo), file.path(DIR_CMP, "oos.rds"))
cat("\n-> salvo: saida/comparacao/oos.rds\n")
