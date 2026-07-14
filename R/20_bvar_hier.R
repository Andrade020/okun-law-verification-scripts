# =============================================================================
# 20_bvar_hier.R  -- M1: BVAR HIERARQUICO (prior de Minnesota, shrinkage otimo)
# Prior hierarquico a la Giannone-Lenza-Primiceri (2015): lambda (tightness),
# soc (sum-of-coefficients) e dummy-initial-observation tratados como
# hiperparametros com hiperpriors, integrados por Metropolis-Hastings.
# IRF/FEVD ortogonalizadas (Cholesky, ordem do sistema) com bandas de
# credibilidade -- substituem o bootstrap do VECM.
# Salva saida/modelos/M1_bvar.rds
# =============================================================================

suppressMessages({ library(BVAR) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260617)

Y <- matriz_sistema()        # ordem: Cambio, IPCA, Selic, ygap, ugap
lags <- 4

# ---- priors hierarquicos (GLP 2015) ----
# Minnesota com lambda (tightness) e alpha como hiperparametros + prior de
# sum-of-coefficients (soc). hyper="auto" integra todos por Metropolis-Hastings.
pr <- bv_priors(
  hyper = "auto",
  mn = bv_minnesota(lambda = bv_lambda(), alpha = bv_alpha(), var = 1e7),
  soc = bv_soc()
)
mh <- bv_metropolis(scale_hess = 0.005, adjust_acc = TRUE, acc_lower = 0.25,
                    acc_upper = 0.45)

cat("================ M1  BVAR hierarquico (GLP 2015) ================\n\n")
fit <- bvar(Y, lags = lags, n_draw = 60000, n_burn = 20000, n_thin = 5,
            priors = pr, mh = mh, verbose = FALSE)

# Hiperparametros posteriores (lambda = tightness; soc = sum-of-coefficients)
hyper_med <- apply(fit$hyper, 2, median)
hyper_q   <- apply(fit$hyper, 2, quantile, c(0.025, 0.5, 0.975))
cat("Hiperparametros posteriores (mediana e banda 95%):\n")
print(round(t(hyper_q), 4))
ml_med <- median(as.numeric(fit$ml))
cat(sprintf("\nlog-verossimilhanca marginal (mediana da cadeia): %.2f\n", ml_med))

# ---- IRF/FEVD ortogonalizadas (Cholesky) ----
fit$irf <- irf(fit, horizon = 20, identification = TRUE, fevd = TRUE)

# Indices das variaveis
iy <- which(VARS_SISTEMA == "ygap"); iu <- which(VARS_SISTEMA == "ugap")

# Resposta de ugap a choque em ygap: array [draw, horizon, response, shock]
arr <- fit$irf$irf                                  # dims: draws x vars(resp) x horizon x vars(shock)
dn <- dim(arr)
# Em BVAR, irf$irf tem dim [n_draw, M(resp), horizon+1, M(shock)]
resp_uy <- arr[, iu, , iy]                          # [draws, horizon+1]
q_uy <- t(apply(resp_uy, 2, quantile, c(0.025, 0.5, 0.975)))
pico <- which.max(q_uy[, "50%"])
cat(sprintf("\nIRF ugap <- choque ygap: pico mediana = %.3f no h=%d\n",
            q_uy[pico, "50%"], pico - 1))
cat(sprintf("  banda 95%% no pico: [%.3f, %.3f]  (largura %.3f)\n",
            q_uy[pico, "2.5%"], q_uy[pico, "97.5%"],
            q_uy[pico, "97.5%"] - q_uy[pico, "2.5%"]))

# ---- FEVD de ugap explicada por ygap em h=20, com banda ----
fev <- fit$irf$fevd$fevd                            # [draws, resp, horizon, shock]
fevd_uy <- fev[, iu, 20, iy]
q_fevd_uy <- quantile(fevd_uy, c(0.025, 0.5, 0.975))
cat(sprintf("\nFEVD ugap<-ygap em h=20: mediana = %.1f%%  banda95 = [%.1f, %.1f]%%\n",
            100*q_fevd_uy[2], 100*q_fevd_uy[1], 100*q_fevd_uy[3]))

fevd_yu <- fev[, iy, 20, iu]                         # canal reverso
q_fevd_yu <- quantile(fevd_yu, c(0.025, 0.5, 0.975))
cat(sprintf("FEVD ygap<-ugap em h=20 (reverso): mediana = %.1f%%  banda95 = [%.1f, %.1f]%%\n",
            100*q_fevd_yu[2], 100*q_fevd_yu[1], 100*q_fevd_yu[3]))

# Prob posterior de que canal direto > reverso (forca da unidirecionalidade)
p_unidir <- mean(fevd_uy > fevd_yu)
cat(sprintf("P(canal ygap->ugap > ugap->ygap | dados) = %.3f\n", p_unidir))

res_M1 <- list(
  hyper = hyper_q, ml_med = ml_med,
  irf_uy = q_uy, pico_h = pico - 1,
  fevd_uy_h20 = q_fevd_uy, fevd_yu_h20 = q_fevd_yu,
  p_unidir = p_unidir,
  ml = as.numeric(fit$ml)   # log marginal likelihood (cadeia)
)
saveRDS(res_M1, file.path(DIR_MOD, "M1_bvar.rds"))
saveRDS(fit,    file.path(DIR_MOD, "M1_bvar_fit.rds"))
cat("\n-> salvo: saida/modelos/M1_bvar.rds\n")
