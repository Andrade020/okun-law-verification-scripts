# =============================================================================
# 32_refazer_figs_labels.R -- regenera fig3, fig4 e fig6 sem os codigos internos
# de modelo (M1/M4) nos titulos, a partir dos objetos salvos (sem reestimar).
# Corrige tambem o alinhamento do eixo do fig6 (smoProb tem N-1 = 52 obs).
# =============================================================================

source(file.path(".",
                 "R", "lib_dados.R"))

df <- carregar_dados()
iy <- which(VARS_SISTEMA == "ygap"); iu <- which(VARS_SISTEMA == "ugap")

# ---------- fig3 e fig4: IRF e FEVD do BVAR hierarquico ----------
fit <- readRDS(file.path(DIR_MOD, "M1_bvar_fit.rds"))
arr <- fit$irf$irf                    # [draws, resp, horizon, shock]
H <- dim(arr)[3]
resp_uy <- arr[, iu, , iy]
q_uy <- t(apply(resp_uy, 2, quantile, c(0.025, 0.5, 0.975)))

png(file.path(DIR_FIG, "fig3_m1_irf.png"), width = 1300, height = 950, res = 165)
plot(0:(H-1), q_uy[, 2], type = "n", ylim = range(q_uy),
     xlab = "Quarters after shock", ylab = "Response of labour gap",
     main = "Labour-gap response to an output-gap shock")
polygon(c(0:(H-1), (H-1):0), c(q_uy[, 3], rev(q_uy[, 1])),
        col = rgb(0,0,0.5,0.15), border = NA)
lines(0:(H-1), q_uy[, 2], lwd = 2, col = "navy"); abline(h = 0, lty = 2)
legend("topright", c("posterior median", "95% credible band"),
       lwd = c(2, 8), col = c("navy", rgb(0,0,0.5,0.15)), bty = "n")
dev.off()

fev <- fit$irf$fevd$fevd              # [draws, resp, horizon, shock]
fevd_ugap_med <- apply(fev[, iu, , ], c(2,3), median)   # [horizon, shock]
colnames(fevd_ugap_med) <- VARS_SISTEMA
png(file.path(DIR_FIG, "fig4_m1_fevd.png"), width = 1300, height = 950, res = 165)
cols <- c("grey70","orange","gold","navy","firebrick")
barplot(t(fevd_ugap_med), col = cols, border = NA, names.arg = 1:H,
        xlab = "Horizon (quarters)", ylab = "Share of labour-gap FEV",
        main = "FEVD of the labour gap")
legend("topright", rev(VARS_SISTEMA), fill = rev(cols), bty = "n", cex = 0.8)
dev.off()

# ---------- fig6: probabilidade de regime (Markov switching) ----------
M4 <- readRDS(file.path(DIR_MOD, "M4_ms_okun.rds"))
reg_baixo <- order(M4$betas)[1]
prob_low <- M4$smoProb[, reg_baixo]
m <- length(prob_low)                              # 52 (probs comecam em t=2)
trim_p <- df$trimestre[(nrow(df) - m + 1):nrow(df)]
rec_p  <- df$recessao_codace[(nrow(df) - m + 1):nrow(df)] == 1
at_x <- seq(1, m, by = 8)

png(file.path(DIR_FIG, "fig6_m4_regime.png"), width = 1400, height = 850, res = 165)
plot(1:m, prob_low, type = "n", ylim = c(0,1), xaxt = "n", xlab = "",
     ylab = "P(flat-Okun regime)",
     main = "Smoothed probability of the flat-Okun regime")
ri <- which(rec_p)
if (length(ri)) { d <- diff(ri); brk <- c(0, which(d > 1), length(ri))
  for (i in seq_len(length(brk) - 1)) {
    a <- ri[brk[i] + 1]; b <- ri[brk[i + 1]]
    rect(a - 0.5, par("usr")[3], b + 0.5, par("usr")[4],
         col = rgb(0.6,0.6,0.6,0.25), border = NA) } }
lines(1:m, prob_low, lwd = 2, col = "darkred")
axis(1, at = at_x, labels = trim_p[at_x], las = 2, cex.axis = 0.7)
dev.off()

cat("fig3, fig4 e fig6 regeneradas sem codigos de modelo\n")
