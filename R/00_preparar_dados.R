# =============================================================================
# 00_preparar_dados.R
# Le o dataset processado (dados_macro_brasil.xlsx, 5 series + Brent),
# adiciona a dummy de recessao CODACE e exporta um CSV limpo para os modelos.
#
# Saida: dados/dados.csv  (colunas: trimestre, ano, tri, ygap, ugap, Cambio,
#                          IPCA, Selic, Brent, recessao_codace)
# =============================================================================

suppressMessages({
  library(readxl)
  library(writexl)
})

BASE <- "."
infile <- file.path(BASE, "dados", "dados_macro_brasil.xlsx")

df <- read_excel(infile)
names(df)[1] <- "data"             # primeira coluna = indice (data inicio do trimestre)
df$data <- as.Date(df$data)

# ---- derivar trimestre/ano a partir da data de inicio do trimestre ----
df$ano <- as.integer(format(df$data, "%Y"))
mes    <- as.integer(format(df$data, "%m"))
df$tri <- (mes - 1L) %/% 3L + 1L     # 1,4,7,10 -> 1,2,3,4
df$trimestre <- sprintf("%dT%d", df$ano, df$tri)

# ---- dummy de recessao CODACE ----
# Datacao OFICIAL do CODACE/FGV: pico 2014T1 -> recessao 2014T2-2016T4 (vale
# 2016T4); pico 2019T4 -> recessao 2020T1-2020T2 (vale 2020T2).
ano_tri <- df$ano * 10L + df$tri
rec1 <- (ano_tri >= 20142L & ano_tri <= 20164L)   # 2014T2 .. 2016T4
rec2 <- (ano_tri >= 20201L & ano_tri <= 20202L)   # 2020T1 .. 2020T2
df$recessao_codace <- as.integer(rec1 | rec2)

# ---- ordenar colunas e exportar ----
cols <- c("trimestre", "ano", "tri", "ygap", "ugap", "Cambio", "IPCA",
          "Selic", "Brent", "recessao_codace")
df <- df[, cols]

outcsv <- file.path(BASE, "dados", "dados.csv")
write.csv(df, outcsv, row.names = FALSE, fileEncoding = "UTF-8")

# ---- validacao ----
cat("=== dados.csv exportado ===\n")
cat("N =", nrow(df), "\n")
cat("periodo:", df$trimestre[1], "a", df$trimestre[nrow(df)], "\n")
cat("trimestres em recessao CODACE:", sum(df$recessao_codace),
    "(", paste(df$trimestre[df$recessao_codace == 1], collapse = ", "), ")\n\n")

cat("Medias (devem bater com o artigo):\n")
medias <- sapply(df[, c("ygap","ugap","Cambio","IPCA","Selic")], mean)
print(round(medias, 3))
cat("\nEsperado: ygap=2.745  ugap=-7.022  Cambio=3.986  IPCA=1.425  Selic=9.572\n")
