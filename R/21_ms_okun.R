# =============================================================================
# 21_ms_okun.R  -- M4: Lei de Okun com MUDANCA DE REGIME (Markov-switching)
# Testa a assimetria ENDOGENAMENTE (sem impor a dummy CODACE): dois regimes com
# intercepto, inclinacao (coef. de Okun) e variancia chaveantes. Se os regimes
# recuperarem coeficientes distintos alinhados a recessao/expansao, confirma a
# assimetria de forma independente. Via MSwM (Perlin). Salva M4_ms_okun.rds
# =============================================================================

suppressMessages({ library(MSwM) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260617)

df <- carregar_dados()

cat("================ M4  Okun Markov-switching (2 regimes) ================\n\n")
mod  <- lm(ugap ~ ygap, data = df)
msm  <- msmFit(mod, k = 2, sw = c(TRUE, TRUE, TRUE), control = list(parallel = FALSE))

print(summary(msm))

co <- msm@Coef                      # coeficientes por regime
betas <- co[, "ygap"]
ord <- order(betas)                 # regime de menor beta primeiro
cat("\nCoeficiente de Okun por regime (ordenado):\n")
for (i in ord) cat(sprintf("  Regime %d: intercepto=%.3f  beta_okun=%.3f\n",
                           i, co[i, "(Intercept)"], co[i, "ygap"]))
cat(sprintf("\nDiferenca de beta entre regimes: %.3f\n", diff(sort(betas))))

# probabilidades suavizadas: associar regime de menor beta a recessao CODACE?
prob <- msm@Fit@smoProb[-1, , drop = FALSE]   # T x k
reg_baixo <- ord[1]
corr_rec <- suppressWarnings(cor(prob[, reg_baixo], df$recessao_codace))
cat(sprintf("Corr(prob. do regime de menor beta, dummy recessao CODACE) = %.3f\n", corr_rec))

trans <- msm@transMat
cat("\nMatriz de transicao:\n"); print(round(trans, 3))

res_M4 <- list(coef = co, betas = betas, dif_beta = diff(sort(betas)),
               corr_regime_recessao = corr_rec, transMat = trans,
               smoProb = prob)
saveRDS(res_M4, file.path(DIR_MOD, "M4_ms_okun.rds"))
cat("\n-> salvo: saida/modelos/M4_ms_okun.rds\n")
