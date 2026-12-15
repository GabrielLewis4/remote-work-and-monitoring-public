# Remote work and monitoring: a Bayesian mixture logit, tested on simulated data

This repository shows how to fit a novel Bayesian mixture model that estimates respondents' willingness-to-pay for kinds of attributes at once; unlike most standard methods, it can handle skewed and multimodal distributions. 

This repository is a companion to the paper *Remote Working and Shirking in the Age of Digital Monitoring: Results from a Survey Experiment* (Gabriel Lewis, BI Norwegian Business School). The paper estimates how much workers are willing to pay for remote work and how much they need to be paid to accept intensive digital monitoring (IDM). It also estimates how much these preferences vary across workers.

The repository contains the paper's main model, a simulator that reproduces the survey design, and a fit to simulated data that checks the model recovers the parameters it was simulated from.

**All data here are simulated.** The survey data are confidential and are not in this repository.

## Results of the demonstration run

The rendered report is [`model_test-demo.html`](model_test-demo.html). It's also available at <https://gabriellewis4.github.io/remote-work-and-monitoring-public/>.

The run uses 1,307 simulated respondents, half the real sample, and 11,161 choices. It fits a 6-component mixture to a population that has 3 components, with 8 chains of 1,000 warmup and 1,500 sampling iterations. Sampling took 50 minutes.

- **Sampler health.** There were no divergent transitions and 2 hits of the maximum tree depth in 12,000 iterations. R-hat is at most 1.02 for every label-invariant quantity, and bulk ESS is at least 371. E-BFMI is low, at 0.02 to 0.07 per chain, as is common for a centred hierarchical model.
- **Recovery.** All 18 true values lie inside their 95% posterior intervals. They are the wage coefficient, the common willingness to pay (WTP) for union, HR and ERG, and population quantities such as mean WTP, the shares of workers with strong preferences, and the correlation of WTP for remote work and for IDM. For individual respondents, 95% intervals cover the true WTP for 95% to 100% of respondents.
- **The paper's main figure**, the joint population density of WTP for remote work and IDM, is drawn for the true population and the estimate, side by side.

## The model

Respondent $i = 1,\dots,n$ makes binary choices between two hypothetical jobs, A and B, in scenarios $j \in \mathcal J_i \subseteq \lbrace 1,\dots,9 \rbrace$. Let $y_{i,j} = 1$ if they choose Job A. Each job has an hourly wage $w$ and binary attributes:
- $x$, for remote work, IDM and their product;
- $z$, for a union, an HR department and an employee resource group.

Define $x_{i,j} := x^A_{i,j} - x^B_{i,j}$, $z_{i,j} := z^A_{i,j} - z^B_{i,j}$ and $\Phi(t) := (1+e^{-t})^{-1}$. Then

```math
\begin{aligned}
\Pr(y_{i,j} = 1 \mid \beta_i, \lambda, \gamma) &= \Phi\big(x_{i,j}^\top \beta_i + z_{i,j}^\top \lambda + \gamma\,(\ln w^A_{i,j} - \ln w^B_{i,j})\big) \\
\beta_i &\overset{iid}{\sim} \sum_{m=1}^{M} \theta_m\, \mathcal N(\mu_m, \Sigma_m) \\
\Delta_i &:= \beta_i / \gamma
\end{aligned}
```

Here $\Sigma_m := S_m R_m S_m^\top$ with $S_m := \mathrm{diag}(\sigma_m)$ and $R_m$ a correlation matrix. $\Delta_i$ is respondent $i$'s WTP for $x$, in log-wage units. The coefficients $\lambda$ on $z$ are common to all respondents.

The mixture of Gaussians allows the population of preferences to be skewed or multimodal. With $M = 6$, surplus components get small weights. Component labels are not identified, so the report summarises only quantities that do not depend on the labels: mean WTP, the sorted weights, and functions of the population distribution.

[`model_test.qmd`](model_test.qmd) states the priors and the mapping to Stan's variable names.

## Contents

| Path | What it is |
|---|---|
| `stan/mix_logit.stan` | The paper's model. The only change from the published code is that prior hyperparameters are data inputs. |
| `R/simulate_hyp_dat.R` | Simulator. It reproduces the survey design and the schema of the estimation data, `hyp_dat`. The true population of WTP is a 3-component mixture tuned to match the paper's published aggregates. |
| `R/make_stan_data.R` | Builds the Stan data list from `hyp_dat`. |
| `R/postprocess.R` | Label-invariant diagnostics, the paper's population estimands, respondent-level WTP, and highest-density regions for the heat map. |
| `R/config.R` | Run configurations (`small`, `demo`) and prior hyperparameters (`published`, `test`). |
| `model_test.qmd` | The report: simulate, fit, check recovery. |
| `model_test-demo.html` | The rendered demonstration run. |
| `Data/Simulated/sim_demo_hyp_dat.csv` | The simulated data of the demonstration run (`simulated = TRUE` in every row). |
| `Models/model_test_demo/` | Saved output of the demonstration fit: population-level draws, respondent-level summaries, sampler diagnostics, the sampler's progress log, and a fingerprint of the fit's inputs. |

Some inputs to the simulator are placeholders: the wage coefficient $\gamma = 5$, the common WTPs for union, HR and ERG, and the share of respondents reporting usable pay.

## Running it

You need R (tested with 4.2.2), [Quarto](https://quarto.org) and [CmdStan](https://mc-stan.org/cmdstanr/) (tested with 2.40.0, installed through `cmdstanr::install_cmdstan()`). The R packages are `tidyverse`, `here`, `posterior`, `cmdstanr`, `knitr`, `ks`, `MASS` and `rlang`.

```sh
# Quick check: 300 respondents, 4 chains, a few minutes
quarto render model_test.qmd -P config:small --output model_test-small.html

# Demonstration run: reuses the saved fit in Models/model_test_demo/
quarto render model_test.qmd -P config:demo --output model_test-demo.html
```

The report refits only when the fingerprint of the config, the Stan data and the Stan code differs from that of the saved fit. Otherwise it reuses the saved draws. CmdStan's own output files (about 500 MB for the demonstration run) are not in the repository and are not needed to render. A refit of the demonstration run takes about 50 minutes on 8 cores.

## Citation and license

The contents of this repository are licensed under [CC BY 4.0](LICENSE). You may reuse and adapt them if you give appropriate credit: cite the paper above and this repository. [`CITATION.cff`](CITATION.cff) has the citation details, and GitHub's "Cite this repository" button formats them.
