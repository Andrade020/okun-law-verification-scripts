# okun-law-verification-scripts

Replication scripts for the paper "Bayesian Inference on Okun's Law and Output-Labour Gap Dynamics in Brazil: Evidence from Hierarchical and Time-Varying VARs", by Lucas Rafael de Andrade, Elcyon Caiado Rocha Lima and Daiane Rodrigues dos Santos (PPGCE/UERJ).

## Data

Quarterly Brazilian data, 2012Q2 to 2025Q2 (N = 53). Output and labour gaps come from FGV IBRE; the exchange rate, IPCA inflation and the Selic rate come from the Central Bank of Brazil (SGS system). The processed dataset is included in `dados/`:

- `dados_macro_brasil.xlsx`: source dataset (5 series plus Brent)
- `dados.csv`: clean dataset used by all models, built by `R/00_preparar_dados.R`, including the CODACE recession dummy (2014Q2-2016Q4 and 2020Q1-2020Q2)
- `dados_hp_raw.csv`: raw GDP and unemployment series used to build alternative HP-filter gaps for the robustness appendix (downloaded by `py/fetch_hp.py`)

## Requirements

R (tested on 4.5.1) with the packages: BVAR, bvarsv, MSwM, vars, urca, coda, lmtest, sandwich, readxl, writexl.

Python 3 with requests, pandas and numpy is only needed if you want to re-download the HP robustness data.

## Running

Run everything from the repository root, for example:

```
Rscript R/00_preparar_dados.R
Rscript R/10_benchmark_okun_ols.R
```

Outputs (fitted model objects, figures and LaTeX tables) are written to `saida/`, which is created automatically and not versioned.

Suggested order:

1. `00_preparar_dados.R`: builds `dados/dados.csv` (already included, so this step is optional)
2. `10_benchmark_okun_ols.R` and `11_benchmark_vecm.R`: frequentist benchmarks (OLS Okun regressions and the VECM)
3. `20_bvar_hier.R`, `21_ms_okun.R`, `22_tvp_var_sv.R`, `23_okun_bayes.R`: the Bayesian models (hierarchical BVAR with Giannone-Lenza-Primiceri prior selection, Markov-switching Okun regression, TVP-VAR with stochastic volatility, and the Bayesian Okun regression)
4. `30_saidas_artigo.R`, then `31_refazer_fig_m3.R` and `32_refazer_figs_labels.R`: figures and tables for the paper (32 must run after 30)
5. `40_convergencia.R`: MCMC convergence diagnostics (R-hat, ESS)
6. `50_prior_sensibilidade.R` to `56_bayes_factor.R`: prior sensitivity, posterior predictive checks, AR(1) errors, the asymmetric error-correction models with full residual diagnostics, and the Bayes factor for asymmetry
7. `60_robustez_hp.R`: robustness with HP-filter gaps (run `py/fetch_hp.py` first if you want fresh data)
8. `91_oos.R` and `92_oos_robusto.R`: out-of-sample forecasting exercises

Shared paths and data loaders are in `R/lib_dados.R`. Comments in the scripts are in Portuguese.

## Citation

If you use these scripts or data, please cite the paper above.
