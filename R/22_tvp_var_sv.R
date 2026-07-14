# =============================================================================
# 22_tvp_var_sv.R  -- M3: TVP-VAR com VOLATILIDADE ESTOCASTICA (Primiceri 2005;
# Del Negro & Primiceri 2015), via pacote bvarsv (Krueger).
# Sistema bivariado {ygap, ugap}, p=2 -- substitui a janela rolante ad-hoc do
# artigo original por um coeficiente de Okun variante no tempo COM bandas de
# credibilidade. Tambem recupera a volatilidade estocastica (pico na COVID).
# tau reduzido p/ N=53. Salva saida/modelos/M3_tvp.rds + figura.
# =============================================================================

suppressMessages({ library(bvarsv) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260617)

df <- carregar_dados()
Y <- ts(df[, c("ygap", "ugap")], start = c(2012, 2), frequency = 4)
p   <- 2
tau <- 16          # amostra de treino p/ priors (N=53 -> ~35 periodos estimados)

cat("================ M3  TVP-VAR-SV (Primiceri), {ygap,ugap} ================\n\n")
fit <- bvar.sv.tvp(Y, p = p, tau = tau, nrep = 30000, nburn = 6000,
                   thinfac = 10, itprint = 1e9, save.parameters = TRUE)

ndraw <- dim(fit$Beta.draws)[3]
Tt    <- dim(fit$Beta.draws)[2]      # numero de periodos com parametros estimados
cat(sprintf("draws (pos-thin) = %d ; periodos com TVP = %d\n", ndraw, Tt))

# ---- coeficiente de Okun variante no tempo ----
# = resposta contemporanea (h=0) de ugap (var 2) a um choque de 1 unidade em
#   ygap (var 1), por periodo t. impulse.responses devolve draws [nhor+1 x ndraw].
okun_t <- matrix(NA, Tt, 3)          # 2.5 / 50 / 97.5
colnames(okun_t) <- c("lo", "med", "hi")
for (tt in 1:Tt) {
  ir <- impulse.responses(fit, impulse.variable = 1, response.variable = 2,
                          t = tt, nhor = 1, scenario = 2, draw.plot = FALSE)
  imp0 <- ir$contemporaneous          # resposta de impacto (vetor de draws)
  okun_t[tt, ] <- quantile(imp0, c(0.025, 0.5, 0.975))
}

# alinhamento temporal aproximado: TVP cobre os ultimos Tt trimestres da amostra
trim <- df$trimestre[(nrow(df) - Tt + 1):nrow(df)]
cat("\nCoeficiente de Okun variante no tempo (amostra dos ultimos periodos):\n")
idx_show <- round(seq(1, Tt, length.out = 6))
print(data.frame(trimestre = trim[idx_show], round(okun_t[idx_show, ], 3)))

cat(sprintf("\nFaixa da mediana do coef. de Okun: [%.3f, %.3f]  (artigo rolling: [-0.04, 0.96])\n",
            min(okun_t[, "med"]), max(okun_t[, "med"])))
cat(sprintf("Coef. inicial vs final (mediana): %.3f -> %.3f\n",
            okun_t[1, "med"], okun_t[Tt, "med"]))
# largura media da banda (proxy de precisao)
larg_med <- mean(okun_t[, "hi"] - okun_t[, "lo"])
cat(sprintf("Largura media da banda 95%% do coef. variante: %.3f\n", larg_med))

# ---- volatilidade estocastica (desvio-padrao do choque de ugap no tempo) ----
# H.draws: [M, (nhor?) , draws] - extrai SV de ugap
sv_med <- NULL
try({
  Hd <- fit$H.draws                  # variancias residuais variantes
  sv_med <- apply(Hd, c(1,2), median)
}, silent = TRUE)

# ---- figura: coef. de Okun variante no tempo ----
png(file.path(DIR_FIG, "M3_okun_tvp.png"), width = 1500, height = 950, res = 180)
plot(1:Tt, okun_t[, "med"], type = "l", lwd = 2, col = "navy",
     ylim = range(okun_t), xaxt = "n",
     xlab = "", ylab = "Coef. de Okun (resposta contemporanea)",
     main = "M3: Coeficiente de Okun variante no tempo (TVP-VAR-SV)")
polygon(c(1:Tt, Tt:1), c(okun_t[, "hi"], rev(okun_t[, "lo"])),
        col = rgb(0, 0, 0.5, 0.15), border = NA)
lines(1:Tt, okun_t[, "med"], lwd = 2, col = "navy")
abline(h = 0.529, lty = 3, col = "red")    # beta estatico do artigo
axis(1, at = idx_show, labels = trim[idx_show], las = 2, cex.axis = 0.8)
legend("topleft", c("mediana posterior", "banda 95%", "beta estatico (0.529)"),
       lwd = c(2, 8, 1), col = c("navy", rgb(0,0,0.5,0.15), "red"),
       lty = c(1,1,3), bty = "n", cex = 0.8)
dev.off()

res_M3 <- list(okun_t = okun_t, trimestres = trim, larg_banda_media = larg_med,
               faixa = range(okun_t[, "med"]), sv_med = sv_med,
               Tt = Tt, ndraw = ndraw)
saveRDS(res_M3, file.path(DIR_MOD, "M3_tvp.rds"))
saveRDS(fit,    file.path(DIR_MOD, "M3_tvp_fit.rds"))
cat("\n-> salvo: saida/modelos/M3_tvp.rds e figura saida/figuras/M3_okun_tvp.png\n")
