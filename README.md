# satellite-spares-weibull-availability

Code and data for the paper **"Infant Mortality and the Sizing of Satellite Spares: Quantifying the Bias of the Constant-Failure-Rate Assumption"** (C. C. Revueltas-Correa, submitted to the *International Journal of Satellite Communications and Networking*).

The code compares the availability, launch rate and number of in-orbit spares obtained with a constant failure rate (exponential model) against Weibull models fitted to on-orbit failure data of 1584 satellites (Castet and Saleh, 2009–2010).

## Contents

| Path | Content |
|---|---|
| `sim/sim_core.py` | Renewal model of an orbital slot; discrete-event Monte Carlo simulator; classical closed-form expressions |
| `sim/validate_table62.py` | Validation against the classical model (paper Table 3) |
| `sim/e1_geo.py` | Scenario E1, single GEO slot with 0 and 1 in-orbit spare (paper Table 4) |
| `sim/e3_leo.py` | Scenario E3, LEO plane with N = 22 active satellites and k = 0–3 spares (paper Fig. 4) |
| `sim/e3_decision_map.py` | Minimum spares per plane over replacement time and design life (paper Fig. 5) |
| `sim/rq3_sensitivity.py` | One-at-a-time sensitivity analysis (paper Fig. 6) |
| `sim/e4_smallsat.py` | Scenario E4, small LEO satellites calibrated to Starlink survival data (paper Table 5) |
| `sim/fig_system_model.py`, `sim/make_figures.py`, `sim/fig_decision_map.py` | Figures 1–6 (TIFF 800 dpi and PNG) |
| `sim/weibull_parameters.json` | Lifetime model parameters (single Weibull and 2-Weibull mixture) |
| `sim/km_castet_saleh_2010.csv` | Kaplan–Meier reliability points transcribed from Table A1 of Castet and Saleh (2010) |
| `results/` | Outputs of the runs used in the paper |
| `figs/` | Figures of the paper |

## Reproducing the results

```bash
pip install -r requirements.txt
./run_all.sh
```

All simulations use a fixed random seed (20261129), so the published numbers are reproduced exactly. Tested with Python 3.13, NumPy 2.5, SciPy 1.18 and Matplotlib 3.11. Total run time is about 7 minutes on a laptop.

## Model summary

* An orbital slot is served by successive satellites with lifetime X ~ R(t), operated up to the design life U.
* End of design life (X ≥ U): planned replacement, no outage.
* Random failure (X < U): outage D = t_r·G, with G ~ Geometric(p) launch attempts.
* LEO plane: N active satellites plus k spares that age in orbit; outage when more than k units are down at the same time.
* Lifetime models: M1 single Weibull (β = 0.4521, θ = 2607 y); M2 2-Weibull mixture; M0a exponential with the same truncated mean life as M1; M0b textbook exponential (T = 10 or 20 y).

## Data sources

The Weibull parameters and the Kaplan–Meier points come from:

* Castet JF, Saleh JH. Satellite reliability: statistical data analysis and modeling. *Journal of Spacecraft and Rockets* 2009; 46(5): 1065–1076. https://doi.org/10.2514/1.42243
* Ali M, Upadhyay U, McCormick S, Hill J, Zhang B. Starlink constellation: deployment, configuration, and dynamics. arXiv:2603.25835, 2026 (survival point S(1395 d) = 0.83 used in scenario E4).
* Castet JF, Saleh JH. Single versus mixture Weibull distributions for nonparametric satellite reliability. *Reliability Engineering & System Safety* 2010; 95(3): 295–300. https://doi.org/10.1016/j.ress.2009.10.001

## License

Code: MIT License. If you use this code, please cite the paper and this repository (see `CITATION.cff`).
