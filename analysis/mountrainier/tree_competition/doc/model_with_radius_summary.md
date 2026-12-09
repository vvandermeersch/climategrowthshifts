Delta Model Extension Summary
================

# Extension of the $\delta$ Model

## Overview

This Bayesian hierarchical model studies neighboring competition’s
effect on focal tree growth and how this effect varies across species
and focal tree sizes. The extension introduces a power parameter $\eta$
to estimate how neighboring tree radius scales with competition, rather
than assuming that the size-dependent contribution is proportional to
basal area. Competition contributions are calculated separately for each
neighboring species and combined on the log-growth scale.

## Ecological Assumptions

- We assume that the strength of competition from neighboring trees
  depends on their sizes and their phylogenetic relatedness to the focal
  tree. Phylogenetically close species may share similar traits and
  compete for similar resources.
- We assume that focal species differ in their baseline growth rates and
  responses to available resources, while these species-specific
  parameters share underlying common distributions.

## Current Model Specification

### Parameters

#### Shared Parameters

- $\sigma$: standard deviation of log growth.
- $\kappa$: exponent controlling how strongly phylogenetic similarity
  affects competition.
- $\eta$: exponent controlling how neighboring tree radius contributes
  to competition.

#### Species-specific Parameters

For each species $s$:

- $y_{0,s}$: baseline growth rate (conditional median at the reference
  conditions).
- $\gamma_s$: scaling factor controlling the effect of focal tree radius
  on growth.

#### Hyperparameters

- $\mu_{y0}$: mean baseline growth on a log scale among species.
- $\tau_{y0}$: standard deviation of baseline growth on a log scale
  among species.
- $\mu_{\gamma}$: mean log odds of $\gamma$ among species.
- $\tau_{\gamma}$: standard deviation of the log odds of $\gamma$ among
  species.

### Likelihood

For each focal tree $i=1,\ldots,N_f$, with species $s_i$ and observed
growth $y_i$ (mm):

$$
\log(y_i) \sim \text{Normal}(\mu_i,\sigma)
$$

where the expected log-growth is

$$
\mu_i = \log(y_{0,s_i}) + A_i - C_i.
$$

Observations are conditionally independent given the model parameters
and covariates.

### Available Resource Term

For each focal tree $i$ of species $s_i$:

$$
A_i = \gamma_{s_i}\left(\log(ra_i)-\log(ra_0)\right)
= \gamma_{s_i}\log\left(\frac{ra_i}{ra_0}\right).
$$

#### Input

- $ra_i$: basal radius of focal tree $i$ (in units of 10 cm).
- $ra_0=2.5$: baseline basal radius.

The available resource term is zero when $ra_i=ra_0$.

### Neighboring Competition Term

Let $\mathcal{S}_i$ denote the set of unique neighboring species
surrounding focal tree $i$, and let $\mathcal{N}_{it}$ denote the set of
neighboring trees of species $t$ surrounding focal tree $i$.

#### Radius-based Neighborhood Size

For each neighboring species $t\in\mathcal{S}_i$:

$$
R_{it}=\sum_{j\in\mathcal{N}_{it}}ra_j^{\eta}.
$$

#### Phylogenetically Weighted Competition Contribution

$$
B_{it}=\frac{R_{it}}{N_0ra_0^{\eta}}
\left(\frac{corr_{s_i,t}}{corr_0}\right)^{\kappa}.
$$

#### Total Neighboring Competition

$$
C_i=\sum_{t\in\mathcal{S}_i}\log(B_{it}).
$$

Substituting the expression for $B_{it}$ gives

$$
C_i=\sum_{t\in\mathcal{S}_i}\log\left(
\frac{\displaystyle\sum_{j\in\mathcal{N}_{it}}ra_j^{\eta}}{N_0ra_0^{\eta}}
\left(\frac{corr_{s_i,t}}{corr_0}\right)^{\kappa}
\right).
$$

#### Input

- $\mathcal{S}_i$: set of unique neighboring species.
- $\mathcal{N}_{it}$: set of neighboring trees of species $t$.
- $ra_j$: basal radius of neighboring tree $j$ (in units of 10 cm).
- $corr_{s_i,t}$: phylogenetic correlation between focal species $s_i$
  and neighboring species $t$.
- $ra_0=2.5$: baseline neighboring tree radius.
- $N_0=20$: reference number of neighboring trees, applied separately to
  each neighboring species.
- $corr_0=0.1$: baseline phylogenetic correlation.

#### Decomposition of the Competition Term

$$
C_i=C_i^{\text{size}}+C_i^{\text{phylo}},
$$

where

$$
C_i^{\text{size}}=\sum_{t\in\mathcal{S}_i}\log\left(
\frac{\displaystyle\sum_{j\in\mathcal{N}_{it}}ra_j^{\eta}}{N_0ra_0^{\eta}}
\right)
$$

and

$$
C_i^{\text{phylo}}=\kappa\sum_{t\in\mathcal{S}_i}\log\left(\frac{corr_{s_i,t}}{corr_0}\right).
$$

#### Interpretation of $\eta$

In the previous model, neighboring tree size was represented by basal
area, $BA_j=\pi ra_j^2$. When $\eta=2$,

$$
\frac{\sum_{j\in\mathcal{N}_{it}}ra_j^2}{N_0ra_0^2}
=\frac{\sum_{j\in\mathcal{N}_{it}}BA_j}{N_0BA_0},
\qquad BA_0=\pi ra_0^2.
$$

- $\eta=1$: size-dependent contribution is proportional to radius.
- $\eta=2$: size-dependent contribution is proportional to basal area.
- $0<\eta<2$: size-dependent contribution increases less rapidly with
  radius than basal area.
- $\eta>2$: size-dependent contribution increases more rapidly with
  radius than basal area.
- As $\eta$ approaches zero, $R_{it}$ approaches the number of
  neighboring trees of species $t$, assuming positive radii.

Setting $\eta=2$ recovers the size-scaling assumption of the previous
model, but not its entire competition formulation.

#### Interpretation of $\kappa$

As $\kappa$ approaches zero, the phylogenetic component approaches zero,
assuming positive phylogenetic correlations. Larger values of $\kappa$
increase the contrast in competition contributions between
phylogenetically close and distant neighboring species.

#### Interpretation of the Reference Neighborhood

For a given neighboring species $t$, if there are $N_0$ trees each with
radius $ra_0$ and phylogenetic correlation $corr_0$, then
$R_{it}=N_0ra_0^\eta$, $B_{it}=1$, and $\log(B_{it})=0$.

### Full Model Expression

$$
\begin{aligned}
\mu_i={}&\log(y_{0,s_i})+\gamma_{s_i}\log\left(\frac{ra_i}{ra_0}\right)\\
&-\sum_{t\in\mathcal{S}_i}\log\left(
\frac{\displaystyle\sum_{j\in\mathcal{N}_{it}}ra_j^{\eta}}{N_0ra_0^{\eta}}
\right)\\
&-\kappa\sum_{t\in\mathcal{S}_i}\log\left(\frac{corr_{s_i,t}}{corr_0}\right).
\end{aligned}
$$

On the original growth scale, the conditional median is

$$
\exp(\mu_i)=y_{0,s_i}\left(\frac{ra_i}{ra_0}\right)^{\gamma_{s_i}}
\prod_{t\in\mathcal{S}_i}B_{it}^{-1}.
$$

The conditional mean is

$$
\mathbb{E}[y_i\mid\theta,X_i]=\exp\left(\mu_i+\frac{\sigma^2}{2}\right),
$$

where $\theta$ denotes the model parameters and $X_i$ denotes the focal
tree and neighborhood covariates.

### Priors

#### Shared Parameters

$$
\sigma\sim\text{Normal}^{+}\left(0,\frac{0.095}{2.57}\right)
$$

$$
\kappa\sim\text{Beta}(2,2)
$$

$$
\eta\sim\text{Normal}^{+}(2,0.5)
$$

Here, $\text{Normal}^{+}$ denotes a Normal distribution truncated to the
positive real numbers, and the second argument of Normal and LogNormal
distributions denotes the standard deviation on the corresponding normal
scale.

#### Justification of the Prior for $\eta$

We center the prior for $\eta$ at 2 to incorporate the basal-area-based
size-scaling assumption of the previous model while allowing the data to
inform potential deviations from quadratic scaling. The prior standard
deviation of 0.5 is an initial specification that places approximately
95% of the prior probability between 1 and 3.

#### Species-specific Parameters

For each species $s=1,\ldots,S$:

$$
y_{0,s}\sim\text{LogNormal}(\mu_{y0},\tau_{y0})
$$

$$
\text{logit}(\gamma_s)\sim\text{Normal}(\mu_{\gamma},\tau_{\gamma}).
$$

#### Hyperparameters

$$
\mu_{y0}\sim\text{Normal}(0.9,0.4)
$$

$$
\tau_{y0}\sim\text{Normal}^{+}(0,0.4)
$$

$$
\mu_{\gamma}\sim\text{Normal}(0.67,0.9)
$$

$$
\tau_{\gamma}\sim\text{Normal}^{+}(0,0.1)
$$

### Non-centered Parameterization

For each species $s$, the independent standard Normal auxiliary
parameters are

$$
z_{y0,s}\sim\text{Normal}(0,1),\qquad z_{\gamma,s}\sim\text{Normal}(0,1).
$$

The species-specific parameters are constructed as

$$
y_{0,s}=\exp(\mu_{y0}+\tau_{y0}z_{y0,s})
$$

$$
\gamma_s=\text{logit}^{-1}(\mu_{\gamma}+\tau_{\gamma}z_{\gamma,s}),
$$

where $\text{logit}^{-1}(x)=1/(1+\exp(-x))$.

### Posterior Predictive Distribution

For each posterior draw and focal tree $i$:

$$
y_i^{\text{rep}}\sim\text{LogNormal}(\mu_i,\sigma).
$$

These replicated observations can be used for retrodictive checks.

## Comparison with the Previous Model

| Component | Previous model | Extended model |
|----|----|----|
| Neighboring tree size | $BA_j=\pi ra_j^2$ | $ra_j^\eta$ |
| Size-scaling exponent | Fixed at 2 | Estimated from data |
| Phylogenetic weighting | $corr_{s_i,t}^{\kappa}$ | $(corr_{s_i,t}/corr_0)^\kappa$ |
| Competition aggregation | Weighted sum of basal areas | Sum of log-transformed species contributions |
| Competition coefficient | Species-specific $\beta_s$ | Removed |
| Species-specific parameters | $y_{0,s},\gamma_s,\beta_s$ | $y_{0,s},\gamma_s$ |
| Shared parameters | $\sigma,\kappa$ | $\sigma,\kappa,\eta$ |

## Current Limitation and Next Step

The model requires positive focal radii and strictly positive
species-specific competition contributions $B_{it}$. Each neighboring
species is standardized separately relative to the same reference
neighborhood. Consequently, adding a neighboring species with $B_{it}<1$
increases predicted growth when other contributions are held fixed. This
is a property of the current functional form that warrants ecological
evaluation.

Prior predictive checks, parameter recovery using simulated data, prior
sensitivity analysis for $\eta$, and retrodictive checks can be used to
assess the extended model.
