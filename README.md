# Bayesian Disease Mapping of COVID-19 in Minnesota

**[▶ View the project site](https://ethanjohlsmith.github.io/bayesian-covid-risk-mapping/)**

BCom (Hons) Mathematical Statistics research project · University of Pretoria · 2024
**Ethan-Jöhl Smith**. Supervised by Prof J.T. Ferreira, Prof A. Bekker and Dr A. Otto.

![Clusters of COVID-19 risk in Minnesota: raw counts vs standardised incidence ratio](docs/figures/lisa_compare.png)

## In one paragraph

I built Bayesian spatial models to find where COVID-19 infection risk was unusually high or low across Minnesota's 87 counties in 2020, and to measure how social vulnerability, political alignment and temperature related to that risk. I compared an established model (BYM2, fitted with INLA) against a more flexible skew-normal model. I implemented the skew-normal model from scratch as a custom MCMC sampler.

## Key results

- **Risk clusters spatially.** Moran's I = 0.375 (p < 0.0001). The highest-risk cluster was in rural south-western Minnesota, not the Twin Cities. Mapping raw case counts instead of rates would have pointed to the wrong places.
- **Social vulnerability raises risk.** Each 1-SD increase in the CDC Social Vulnerability Index is associated with about 7% higher relative risk (95% credible interval 3–11%).
- **Simpler beat more complex.** BYM2 with INLA recovered the simulated parameters in seconds. My hand-built skew-normal sampler passed the standard convergence checks but converged to the wrong values, so I diagnosed why and documented it rather than using it on the real data.

## What this project demonstrates

| Area | Details |
|---|---|
| **Bayesian modelling** | Hierarchical Poisson GLMMs, spatial random effects (BYM2 / intrinsic CAR), multivariate skew-normal priors |
| **Computational statistics** | Derived full conditional distributions. Implemented a Gibbs sampler with Metropolis–Hastings steps (600,000 iterations × 2 chains). Diagnosed it with PSRF, effective sample size, trace and ACF plots |
| **Spatial analysis** | Global and local Moran's I (LISA), permutation tests, empirical-Bayes Moran index, standardised incidence ratios |
| **Model evaluation** | Simulation studies with known truth. DIC, WAIC and LPML model comparison |
| **Data work** | Merged county-level case, census, election, climate and CDC vulnerability data with shapefiles |
| **Communication** | Wrote up the findings as a public web page with reproducible figures |

## Tools

**R**: INLA, spdep, sf, coda, ggplot2, patchwork · **HTML/CSS** · **GitHub Pages**

## Repository contents

```
docs/                          Project website (served by GitHub Pages)
  index.html                   Abridged write-up
  figures/                     All figures
  data/results.json            Every number quoted on the site
analysis/
  build_site_figures.R         Regenerates every figure and number from the saved data
```

The raw data and MCMC output (over 1 GB) are not included in the repository.
