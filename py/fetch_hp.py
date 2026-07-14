"""
fetch_hp.py -- baixa PIB dessazonalizado (SGS 22099, trimestral) e taxa de
desocupacao PNADC (SGS 24369, mensal->trimestral) para construir hiatos
ALTERNATIVOS via filtro HP (robustez a metodo de estimacao do hiato).
Salva dados/dados_hp_raw.csv (PIB log e desemprego, trimestral, maxima amostra).
O filtro HP e a montagem do sistema sao feitos no R (60_robustez_hp.R).
"""
import requests, pandas as pd, numpy as np, os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "dados", "dados_hp_raw.csv")
SGS = "https://api.bcb.gov.br/dados/serie/bcdata.sgs.{}/dados?formato=json&dataInicial=01/01/2011&dataFinal=31/12/2025"

def fetch(code):
    j = requests.get(SGS.format(code), timeout=30).json()
    df = pd.DataFrame(j)
    df["data"] = pd.to_datetime(df["data"], format="%d/%m/%Y")
    df["valor"] = pd.to_numeric(df["valor"], errors="coerce")
    return df.set_index("data")["valor"]

# PIB 22099: indice dessazonalizado, ja trimestral
pib = fetch(22099)
pib_q = pib.resample("QE").mean().dropna()
pib_q.index = pib_q.index.to_period("Q")

# Desemprego 24369: mensal -> media trimestral
des = fetch(24369)
des_q = des.resample("QE").mean().dropna()
des_q.index = des_q.index.to_period("Q")

df = pd.DataFrame({"log_pib": np.log(pib_q), "desemprego": des_q})
df = df.dropna()
df.index.name = "trimestre"
df.to_csv(OUT)
print(f"salvo {OUT}: {df.index[0]} a {df.index[-1]}, {len(df)} obs")
print(df.head(3)); print(df.tail(3))
