# Regenera a figura do M3 (coef. de Okun variante no tempo) em INGLES,
# a partir do objeto salvo M3_tvp.rds (sem reestimar o MCMC).
source(file.path(".",
                 "R", "lib_dados.R"))
res <- readRDS(file.path(DIR_MOD, "M3_tvp.rds"))
okun_t <- res$okun_t; trim <- res$trimestres; Tt <- res$Tt
idx <- round(seq(1, Tt, length.out = 6))

png(file.path(DIR_FIG, "M3_okun_tvp.png"), width = 1500, height = 950, res = 180)
plot(1:Tt, okun_t[, "med"], type = "n", ylim = range(okun_t), xaxt = "n",
     xlab = "", ylab = "Okun coefficient (contemporaneous response)",
     main = "Time-varying Okun coefficient (TVP-VAR-SV)")
polygon(c(1:Tt, Tt:1), c(okun_t[, "hi"], rev(okun_t[, "lo"])),
        col = rgb(0, 0, 0.5, 0.15), border = NA)
lines(1:Tt, okun_t[, "med"], lwd = 2, col = "navy")
abline(h = 0.529, lty = 3, col = "red")
axis(1, at = idx, labels = trim[idx], las = 2, cex.axis = 0.8)
legend("topleft", c("posterior median", "95% band", "static slope (0.529)"),
       lwd = c(2, 8, 1), col = c("navy", rgb(0,0,0.5,0.15), "red"),
       lty = c(1,1,3), bty = "n", cex = 0.8)
dev.off()
cat("M3_okun_tvp.png regenerada em ingles\n")
