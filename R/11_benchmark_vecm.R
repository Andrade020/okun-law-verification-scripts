# =============================================================================
# 11_benchmark_vecm.R  -- BENCHMARK FREQUENTISTA (B1)
# Replica o VECM/SVAR do artigo original: Johansen (r=2), VAR de ordem 4 em
# niveis, identificacao de Cholesky na ordem Cambio->IPCA->Selic->ygap->ugap.
# Objetivo: reproduzir FEVD(ygap -> ugap) ~ 55% em h=20.
# Salva saida/modelos/B1_vecm.rds
# =============================================================================

suppressMessages({ library(urca); library(vars) })
source(file.path(".",
                 "R", "lib_dados.R"))

Y <- ts_sistema()          # ordem recursiva ja definida em VARS_SISTEMA
K <- 4                     # ordem do VAR em niveis (p=4 no artigo)
r <- 2                     # posto de cointegracao

# ---- Johansen (traco) ----
jo <- ca.jo(Y, type = "trace", ecdet = "const", K = K, spec = "transitory")
cat("================ B1  VECM/SVAR (benchmark) ================\n\n")
cat("Teste do traco de Johansen (estatistica vs criticos):\n")
print(cbind(trace = jo@teststat, jo@cval))

# ---- VECM com r=2 -> representacao VAR para IRF/FEVD ----
vecm <- cajorls(jo, r = r)
varrep <- vec2var(jo, r = r)

# ---- FEVD em h=20 (Cholesky usa a ordem das colunas de Y) ----
fe <- fevd(varrep, n.ahead = 20)
fevd_ugap_h20 <- fe$ugap[20, ]          # decomposicao da variancia de ugap
fevd_ygap_h20 <- fe$ygap[20, ]

cat("\nFEVD de ugap em h=20 (linhas somam 1):\n"); print(round(fevd_ugap_h20, 3))
cat("\nFEVD de ygap em h=20:\n"); print(round(fevd_ygap_h20, 3))

cat(sprintf("\n>> ygap explica %.1f%% da variancia de ugap em h=20 (artigo: ~55.2%%)\n",
            100 * fevd_ugap_h20["ygap"]))
cat(sprintf(">> ugap explica %.1f%% da variancia de ygap em h=20 (artigo: ~4.5%%)\n",
            100 * fevd_ygap_h20["ugap"]))

res_B1 <- list(
  johansen = cbind(trace = jo@teststat, jo@cval),
  fevd_ugap_h20 = fevd_ugap_h20,
  fevd_ygap_h20 = fevd_ygap_h20,
  fevd_full = fe
)
saveRDS(res_B1, file.path(DIR_MOD, "B1_vecm.rds"))
cat("\n-> salvo: saida/modelos/B1_vecm.rds\n")
