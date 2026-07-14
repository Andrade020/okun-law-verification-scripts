# =============================================================================
# 10_benchmark_okun_ols.R  -- BENCHMARK FREQUENTISTA (B0)
# Lei de Okun por MQO: niveis, primeiras diferencas, e especificacao assimetrica
# (dummy CODACE de recessao). Erros HC3. Reproduz os numeros do artigo original.
# Salva resultados em saida/modelos/B0_okun_ols.rds
# =============================================================================

suppressMessages({ library(sandwich); library(lmtest) })
source(file.path(".",
                 "R", "lib_dados.R"))

df <- carregar_dados()

ic_hc3 <- function(mod) {
  V <- vcovHC(mod, type = "HC3")
  ct <- coeftest(mod, vcov. = V)
  list(coef = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4],
       ci = confint.default(mod)[, , drop = FALSE],
       ci_hc3 = cbind(ct[,1] - 1.96*ct[,2], ct[,1] + 1.96*ct[,2]))
}

# ---- (a) niveis: ugap = a + b ygap ----
m_lvl <- lm(ugap ~ ygap, data = df)
r_lvl <- ic_hc3(m_lvl)
b_lvl   <- unname(r_lvl$coef["ygap"])
ci_lvl  <- r_lvl$ci_hc3["ygap", ]
larg_lvl <- diff(ci_lvl)

# ---- (b) primeiras diferencas ----
dd <- data.frame(dugap = diff(df$ugap), dygap = diff(df$ygap))
m_dif <- lm(dugap ~ dygap, data = dd)
r_dif <- ic_hc3(m_dif)

# ---- (c) assimetrico: interacao com dummy de recessao ----
m_asym <- lm(ugap ~ ygap + recessao_codace + ygap:recessao_codace, data = df)
r_asym <- ic_hc3(m_asym)
b_exp <- unname(r_asym$coef["ygap"])
delta <- unname(r_asym$coef["ygap:recessao_codace"])
b_rec <- b_exp + delta
p_delta <- unname(r_asym$p["ygap:recessao_codace"])

cat("================ B0  Lei de Okun (MQO, HC3) ================\n\n")
cat("(a) NIVEIS:  ugap = a + b*ygap\n")
cat(sprintf("    beta = %.3f   IC95%% HC3 = [%.3f, %.3f]   largura = %.3f\n",
            b_lvl, ci_lvl[1], ci_lvl[2], larg_lvl))
cat(sprintf("    R2 = %.3f   p(beta) = %.2g\n\n", summary(m_lvl)$r.squared, r_lvl$p["ygap"]))

cat("(b) DIFERENCAS:  d.ugap = a + b*d.ygap\n")
cat(sprintf("    beta = %.3f   p = %.3f   R2 = %.3f\n\n",
            r_dif$coef["dygap"], r_dif$p["dygap"], summary(m_dif)$r.squared))

cat("(c) ASSIMETRICO (dummy CODACE):\n")
cat(sprintf("    beta_exp = %.3f   beta_rec = %.3f   delta = %.3f   p(delta) = %.3f\n",
            b_exp, b_rec, delta, p_delta))
cat(sprintf("    R2 = %.3f\n", summary(m_asym)$r.squared))

res_B0 <- list(
  niveis = list(beta = b_lvl, ci = ci_lvl, largura_ic = larg_lvl,
                r2 = summary(m_lvl)$r.squared, p = unname(r_lvl$p["ygap"])),
  dif = list(beta = unname(r_dif$coef["dygap"]), p = unname(r_dif$p["dygap"]),
             r2 = summary(m_dif)$r.squared),
  asym = list(beta_exp = b_exp, beta_rec = b_rec, delta = delta,
              p_delta = p_delta, r2 = summary(m_asym)$r.squared)
)
saveRDS(res_B0, file.path(DIR_MOD, "B0_okun_ols.rds"))
cat("\n-> salvo: saida/modelos/B0_okun_ols.rds\n")
