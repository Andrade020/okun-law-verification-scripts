# =============================================================================
# 30_saidas_artigo.R  -- gera FIGURAS (png) e TABELAS (LaTeX) do artigo,
# a partir dos modelos salvos. Todo numero do texto sai daqui.
# =============================================================================

suppressMessages({ library(BVAR) })
source(file.path(".",
                 "R", "lib_dados.R"))
set.seed(20260617)

df <- carregar_dados()
iy <- which(VARS_SISTEMA == "ygap"); iu <- which(VARS_SISTEMA == "ugap")
rec <- df$recessao_codace == 1
# indices de inicio/fim de faixas recessivas para sombrear
rec_idx <- which(rec);

shade_rec <- function() {
  if (!length(rec_idx)) return(invisible())
  d <- diff(rec_idx); brk <- c(0, which(d > 1), length(rec_idx))
  for (i in seq_len(length(brk) - 1)) {
    a <- rec_idx[brk[i] + 1]; b <- rec_idx[brk[i + 1]]
    rect(a - 0.5, par("usr")[3], b + 0.5, par("usr")[4],
         col = rgb(0.6, 0.6, 0.6, 0.25), border = NA)
  }
}
qq <- df$trimestre; n <- nrow(df)
at_x <- seq(1, n, by = 8)

# ---------- FIG 1: series temporais ----------
png(file.path(DIR_FIG, "fig1_series.png"), width = 1700, height = 1100, res = 165)
op <- par(mfrow = c(3, 2), mar = c(2.5, 4, 2, 1))
vlab <- c(Cambio = "Exchange rate (BRL/USD)", IPCA = "CPI (q/q, %)",
          Selic = "Selic (% p.a.)", ygap = "Output gap (%)", ugap = "Labour gap (%)")
for (v in c("ygap","ugap","Cambio","IPCA","Selic")) {
  plot(1:n, df[[v]], type = "n", xaxt = "n", xlab = "", ylab = vlab[v], main = vlab[v])
  shade_rec(); lines(1:n, df[[v]], lwd = 1.8, col = "navy")
  axis(1, at = at_x, labels = qq[at_x], las = 2, cex.axis = 0.7)
  abline(h = 0, lty = 3, col = "grey40")
}
plot.new()
legend("center", c("series", "CODACE recession"), lwd = c(2, 8),
       col = c("navy", rgb(0.6,0.6,0.6,0.4)), bty = "n")
par(op); dev.off()

# ---------- FIG 2: dispersao de Okun ----------
png(file.path(DIR_FIG, "fig2_okun_scatter.png"), width = 1200, height = 950, res = 165)
plot(df$ygap, df$ugap, pch = ifelse(rec, 17, 19),
     col = ifelse(rec, "firebrick", "navy"),
     xlab = "Output gap (%)", ylab = "Labour gap (%)",
     main = "Okun relationship (levels)")
ab <- lm(ugap ~ ygap, df); abline(ab, lwd = 2, col = "black")
legend("topleft", c("expansion", "recession (CODACE)", "OLS fit"),
       pch = c(19, 17, NA), lty = c(NA, NA, 1), lwd = c(NA, NA, 2),
       col = c("navy", "firebrick", "black"), bty = "n")
dev.off()

# ---------- M1: recarrega fit p/ IRF e FEVD com bandas ----------
fit <- readRDS(file.path(DIR_MOD, "M1_bvar_fit.rds"))
ir  <- fit$irf
arr <- ir$irf                 # [draws, resp, horizon, shock]
H   <- dim(arr)[3]
resp_uy <- arr[, iu, , iy]
q_uy <- t(apply(resp_uy, 2, quantile, c(0.025, 0.5, 0.975)))

png(file.path(DIR_FIG, "fig3_m1_irf.png"), width = 1300, height = 950, res = 165)
plot(0:(H-1), q_uy[, 2], type = "n", ylim = range(q_uy),
     xlab = "Quarters after shock", ylab = "Response of labour gap",
     main = "M1 (BVAR): labour gap response to an output-gap shock")
polygon(c(0:(H-1), (H-1):0), c(q_uy[, 3], rev(q_uy[, 1])),
        col = rgb(0,0,0.5,0.15), border = NA)
lines(0:(H-1), q_uy[, 2], lwd = 2, col = "navy"); abline(h = 0, lty = 2)
legend("topright", c("posterior median", "95% credible band"),
       lwd = c(2, 8), col = c("navy", rgb(0,0,0.5,0.15)), bty = "n")
dev.off()

# FEVD de ugap por horizonte (mediana das contribuicoes)
fev <- ir$fevd$fevd          # [draws, resp, horizon, shock]
fevd_ugap_med <- t(apply(fev[, iu, , ], c(2,3), median))  # shock x horizon? -> fix
fevd_ugap_med <- apply(fev[, iu, , ], c(2,3), median)      # [horizon, shock]
colnames(fevd_ugap_med) <- VARS_SISTEMA
png(file.path(DIR_FIG, "fig4_m1_fevd.png"), width = 1300, height = 950, res = 165)
cols <- c("grey70","orange","gold","navy","firebrick")
barplot(t(fevd_ugap_med), col = cols, border = NA, names.arg = 1:H,
        xlab = "Horizon (quarters)", ylab = "Share of labour-gap FEV",
        main = "M1 (BVAR): FEVD of the labour gap")
legend("topright", rev(VARS_SISTEMA), fill = rev(cols), bty = "n", cex = 0.8)
dev.off()

# ---------- M4: probabilidade de regime ----------
M4 <- readRDS(file.path(DIR_MOD, "M4_ms_okun.rds"))
reg_baixo <- order(M4$betas)[1]
prob_low <- M4$smoProb[, reg_baixo]
png(file.path(DIR_FIG, "fig6_m4_regime.png"), width = 1400, height = 850, res = 165)
plot(1:length(prob_low), prob_low, type = "n", ylim = c(0,1), xaxt = "n",
     xlab = "", ylab = "P(low-beta regime)",
     main = "M4 (Markov-switching): smoothed probability of the flat-Okun regime")
shade_rec(); lines(1:length(prob_low), prob_low, lwd = 2, col = "darkred")
axis(1, at = at_x, labels = qq[at_x], las = 2, cex.axis = 0.7)
dev.off()

# ---------- M6: recomputa draws da assimetria p/ densidades ----------
gibbs_reg <- function(y, X, b0, V0, a0=0.02, c0=0.02, ndraw=40000, nburn=10000) {
  n <- length(y); k <- ncol(X); V0i <- solve(V0); V0ib0 <- V0i %*% b0
  XtX <- crossprod(X); Xty <- crossprod(X, y); s2 <- var(y)
  B <- matrix(NA, ndraw-nburn, k)
  for (it in 1:ndraw) {
    Vn <- solve(V0i + XtX/s2); bn <- Vn %*% (V0ib0 + Xty/s2)
    b <- as.numeric(bn + t(chol(Vn)) %*% rnorm(k))
    resid <- y - X %*% b; s2 <- 1/rgamma(1,(a0+n)/2,(c0+sum(resid^2))/2)
    if (it > nburn) B[it-nburn,] <- b
  }
  colnames(B) <- colnames(X); B
}
y <- df$ugap; D <- df$recessao_codace
Xb <- cbind(1, df$ygap, D, df$ygap*D); colnames(Xb) <- c("const","ygap","D","ygapD")
B <- gibbs_reg(y, Xb, b0=rep(0,4), V0=diag(c(1e4,1e2,1e4,1e2)))
b_exp <- B[,"ygap"]; b_rec <- B[,"ygap"] + B[,"ygapD"]
png(file.path(DIR_FIG, "fig5_m6_asym.png"), width = 1300, height = 900, res = 165)
de <- density(b_exp); dr <- density(b_rec)
plot(de, xlim = range(c(de$x, dr$x)), ylim = c(0, max(de$y, dr$y)*1.05),
     lwd = 2, col = "navy", main = "M6: posterior of the Okun coefficient by regime",
     xlab = "Okun coefficient")
polygon(de, col = rgb(0,0,0.5,0.2), border = "navy")
polygon(dr, col = rgb(0.7,0,0,0.2), border = "firebrick")
lines(dr, lwd = 2, col = "firebrick"); abline(v = 0, lty = 3)
legend("topright", c(sprintf("expansion (med %.2f)", median(b_exp)),
                     sprintf("recession (med %.2f)", median(b_rec))),
       fill = c(rgb(0,0,0.5,0.2), rgb(0.7,0,0,0.2)), border = c("navy","firebrick"), bty="n")
dev.off()

cat("Figuras geradas em saida/figuras/\n")

# =============================== TABELAS LaTeX ===============================
fmt <- function(x, d=3) formatC(x, format="f", digits=d, big.mark="")

# ---- Tab descritiva ----
vv <- c("ygap","ugap","Cambio","IPCA","Selic")
lab <- c("Output gap (\\%)","Labour gap (\\%)","Exchange rate (BRL/USD)",
         "CPI (q/q, \\%)","Selic (\\% p.a.)")
desc <- sapply(vv, function(v) c(mean(df[[v]]), sd(df[[v]]), min(df[[v]]),
                                 median(df[[v]]), max(df[[v]])))
tab <- "\\begin{tabular}{lrrrrr}\n\\toprule\nVariable & Mean & S.D. & Min & Median & Max \\\\\n\\midrule\n"
for (j in seq_along(vv))
  tab <- paste0(tab, lab[j], " & ", paste(fmt(desc[,j],2), collapse=" & "), " \\\\\n")
tab <- paste0(tab, "\\bottomrule\n\\end{tabular}\n")
writeLines(tab, file.path(DIR_TAB, "tab_desc.tex"))

# ---- Tab comparacao de modelos (resumo) ----
B0 <- readRDS(file.path(DIR_MOD,"B0_okun_ols.rds"))
M6 <- readRDS(file.path(DIR_MOD,"M6_okun_bayes.rds"))
cmp <- paste0(
"\\begin{tabular}{lcc}\n\\toprule\n",
"Quantity & Frequentist (OLS/VECM) & Bayesian \\\\\n\\midrule\n",
"Okun $\\beta$ (level) & ", fmt(B0$niveis$beta,3), " & ", fmt(M6$niveis$beta_post[2],3), " \\\\\n",
"95\\% interval width for $\\beta$ & ", fmt(B0$niveis$largura_ic,3), " & ", fmt(M6$niveis$largura_ic,3), " \\\\\n",
"Asymmetry evidence & $p=", fmt(B0$asym$p_delta,3), "$ & $P(\\delta<0)=", fmt(M6$asym$p_assimetria,3), "$ \\\\\n",
"\\bottomrule\n\\end{tabular}\n")
writeLines(cmp, file.path(DIR_TAB, "tab_compare.tex"))

# ---- Tab M6 (Okun bayesiana detalhada) ----
t6 <- paste0(
"\\begin{tabular}{lccc}\n\\toprule\n",
"Parameter & Median & 95\\% credible interval & \\\\\n\\midrule\n",
"$\\beta$ (levels) & ", fmt(M6$niveis$beta_post[2],3), " & [", fmt(M6$niveis$beta_post[1],3), ", ", fmt(M6$niveis$beta_post[3],3), "] & $P(\\beta>0)=", fmt(M6$niveis$p_pos,3), "$ \\\\\n",
"$\\beta_{\\text{exp}}$ & ", fmt(M6$asym$beta_exp[2],3), " & [", fmt(M6$asym$beta_exp[1],3), ", ", fmt(M6$asym$beta_exp[3],3), "] & \\\\\n",
"$\\beta_{\\text{rec}}$ & ", fmt(M6$asym$beta_rec[2],3), " & [", fmt(M6$asym$beta_rec[1],3), ", ", fmt(M6$asym$beta_rec[3],3), "] & \\\\\n",
"$\\delta=\\beta_{\\text{rec}}-\\beta_{\\text{exp}}$ & ", fmt(M6$asym$delta[2],3), " & [", fmt(M6$asym$delta[1],3), ", ", fmt(M6$asym$delta[3],3), "] & $P(\\delta<0)=", fmt(M6$asym$p_assimetria,3), "$ \\\\\n",
"\\bottomrule\n\\end{tabular}\n")
writeLines(t6, file.path(DIR_TAB, "tab_m6.tex"))

# ---- Tab M1 FEVD com bandas (h=1,4,8,12,20) ----
hs <- c(1,4,8,12,20)
linhas <- ""
for (h in hs) {
  med <- apply(fev[, iu, h, ], 2, median);
  linhas <- paste0(linhas, h, " & ", paste(fmt(100*med,1), collapse=" & "), " \\\\\n")
}
t1 <- paste0(
"\\begin{tabular}{lccccc}\n\\toprule\n",
"Horizon & Exch. & CPI & Selic & Output gap & Labour gap \\\\\n\\midrule\n",
linhas, "\\bottomrule\n\\end{tabular}\n")
writeLines(t1, file.path(DIR_TAB, "tab_m1_fevd.tex"))

cat("Tabelas LaTeX geradas em saida/tabelas/\n")
cat(sprintf("\nCHECKS p/ texto:\n  Okun OLS beta=%.3f larg=%.3f ; Bayes larg=%.3f\n",
            B0$niveis$beta, B0$niveis$largura_ic, M6$niveis$largura_ic))
cat(sprintf("  Assimetria: OLS p=%.3f ; Bayes P(delta<0)=%.3f\n",
            B0$asym$p_delta, M6$asym$p_assimetria))
