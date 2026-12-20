# tumor-immune-evasion

Code for the article *Immune evasion upstream and downstream of T-cell priming: a model of tumor control, remission and time-limited immunotherapy* (L.P. Lombardi Jr).

Requirements: MATLAB (no toolboxes needed) and Python 3 with NumPy and Matplotlib. All parameter values (Table 2 of the article) are defined inside each script, so the scripts can be run independently.

| Figure | Script |
|---|---|
| Fig. 2 | `figura2_curva_equilibrio_evasao.m` |
| Figs. 3–4 | `mapa_existencia_estabilidade_com_evasao.m` |
| Figs. 5 and 7 | `bifurcacao_beta_com_evasao.m` |
| Fig. 6 | `mapa_comparativo_curvas_dobra_evasao.m` |
| Fig. 8 | `sensibilidade_global_final.py` |
| Fig. 9 | `secao4_bacias.m` |
| Fig. 10 | `secao5_ilustracao.m` |
| Fig. 11 | `secao5_eficacia_Tmin.m` |

`checagem_autovalores.m` checks the stability of the intermediate equilibria reported in Section 4.1.

Numerical settings: `ode15s` with relative tolerance 1e-9, tumor equation integrated in log A; LHS sample of 2×10⁴ points with random seed 20261209.

License: MIT.
