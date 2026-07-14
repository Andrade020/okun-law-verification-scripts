# =============================================================================
# lib_dados.R  -- utilitarios compartilhados de carregamento de dados
# =============================================================================

BASE <- "."   # rodar os scripts a partir da raiz do repositorio
DIR_DADOS <- file.path(BASE, "dados")
DIR_MOD   <- file.path(BASE, "saida", "modelos")
DIR_FIG   <- file.path(BASE, "saida", "figuras")
DIR_TAB   <- file.path(BASE, "saida", "tabelas")
DIR_CMP   <- file.path(BASE, "saida", "comparacao")
for (d in c(DIR_MOD, DIR_FIG, DIR_TAB, DIR_CMP))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Ordem recursiva (Cholesky) usada no artigo original:
# Cambio -> IPCA -> Selic -> ygap -> ugap   (mais exogeno -> mais endogeno)
VARS_SISTEMA <- c("Cambio", "IPCA", "Selic", "ygap", "ugap")

carregar_dados <- function() {
  df <- read.csv(file.path(DIR_DADOS, "dados.csv"), stringsAsFactors = FALSE,
                 fileEncoding = "UTF-8")
  df
}

# Matriz do sistema de 5 variaveis (ordem recursiva), como matrix numerica
matriz_sistema <- function(df = NULL) {
  if (is.null(df)) df <- carregar_dados()
  Y <- as.matrix(df[, VARS_SISTEMA])
  colnames(Y) <- VARS_SISTEMA
  Y
}

# Objeto ts trimestral
ts_sistema <- function(df = NULL) {
  if (is.null(df)) df <- carregar_dados()
  ts(df[, VARS_SISTEMA], start = c(2012, 2), frequency = 4)
}
