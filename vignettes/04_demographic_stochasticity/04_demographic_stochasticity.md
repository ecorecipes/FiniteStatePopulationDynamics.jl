# Demographic stochasticity with Gillespie jump processes
Simon Frost

- [Overview](#overview)
- [Setup](#setup)
- [1. Generator problem: deterministic ODE vs. stochastic
  ensemble](#1-generator-problem-deterministic-ode-vs-stochastic-ensemble)
- [2. Explicit reaction systems and direct
  `gillespie`](#2-explicit-reaction-systems-and-direct-gillespie)
- [3. Ensemble quasi-extinction risk](#3-ensemble-quasi-extinction-risk)
- [Summary](#summary)

## Overview

When population sizes are small, discrete integer birth, maturation, and
death events introduce **demographic stochasticity** that deterministic
ODEs cannot capture — including finite-time extinction of populations
whose deterministic growth rate is positive.

`FiniteStatePopulationDynamics.jl` provides exact continuous-time Markov
jump process (CTMC) realizations via Gillespie’s direct method, built on
the shared reaction intermediate representation in
`StructuredPopulationCore.jl`:

- `solve(prob::FiniteStateGeneratorProblem, Demographic(); rng, saveat)`
  — automatic reaction decomposition via `generator_reactions` whose
  conditional mean reproduces
  $\frac{d\mathbf{n}}{dt} = \mathbf{G}\mathbf{n} + \mathbf{s}$;
- `DemographicReaction`, `DemographicReactionSystem`,
  `FiniteStateReactionProblem`, and direct `gillespie` calls — explicit
  stoichiometry for nonlinear or density-dependent rates;
- `demographic_ensemble(prob; n_reps, saveat, rng)` — replicate
  trajectories returned as `(totals, sols)`, directly consumable by
  `StructuredPopulationCore.quasi_extinction`.

## Setup

``` julia
using FiniteStatePopulationDynamics
using StructuredPopulationCore
using OrdinaryDiffEq
using Plots
using Random
using Statistics
```

## 1. Generator problem: deterministic ODE vs. stochastic ensemble

Consider a two-stage juvenile–adult population with maturation
($J \to A$), adult reproduction ($A \to A + J$), and stage-specific
mortality:

- juvenile mortality $\mu_J = 0.25$, maturation $g = 0.35$;
- adult mortality $\mu_A = 0.20$, fecundity $f = 0.40$ (yielding a
  modest positive deterministic growth rate).

We first construct a `FiniteStateGeneratorProblem` and compare its
deterministic ODE solution with an ensemble of exact `Demographic()`
jump realizations.

``` julia
domain = DiscreteDomain([:juvenile, :adult])
mu_J, g = 0.25, 0.35
mu_A, f = 0.20, 0.40

# Generator matrix G: dn/dt = G * n
G = [-(mu_J + g)   f;
     g            -mu_A]

u0 = [12.0, 8.0]
tspan = (0.0, 15.0)
prob_gen = FiniteStateGeneratorProblem(G, domain, u0, tspan)

# Deterministic ODE solution
sol_ode = solve(prob_gen, Tsit5(); saveat = 0.5)
det_totals = [sum(u) for u in sol_ode.u]

# Exact CTMC ensemble (200 replicates)
rng = MersenneTwister(2026)
totals, sols = demographic_ensemble(prob_gen; n_reps = 200, saveat = 0.5, rng = rng)
ens_mean = vec(mean(totals; dims = 2))
ens_sd   = vec(std(totals; dims = 2))

println("Final total at t = ", tspan[2], ":")
println("  Deterministic ODE: ", round(det_totals[end]; digits = 2))
println("  CTMC ensemble mean: ", round(ens_mean[end]; digits = 2),
        " (SD = ", round(ens_sd[end]; digits = 2), ")")
```

    Final total at t = 15.0:
      Deterministic ODE: 25.58
      CTMC ensemble mean: 26.8 (SD = 10.99)

Notice that the ensemble mean tracks the deterministic ODE closely,
while individual realizations fluctuate widely and some go extinct
despite positive expected growth.

``` julia
tgrid = sols[1].t
p = plot(tgrid, totals[:, 1:25]; color = :steelblue, alpha = 0.22,
         label = false, xlabel = "Time", ylabel = "Total abundance",
         title = "Generator CTMC trajectories vs. deterministic ODE")
plot!(p, tgrid, ens_mean; color = :navy, lw = 2.5, label = "CTMC mean (200 reps)")
plot!(p, sol_ode.t, det_totals; color = :crimson, lw = 2.5, ls = :dash,
      label = "Deterministic ODE")
p
```

![](04_demographic_stochasticity_files/figure-commonmark/cell-4-output-1.svg)

## 2. Explicit reaction systems and direct `gillespie`

When events have non-linear propensities (such as logistic crowding) or
require exact stoichiometry that cannot be inferred from a linear
generator matrix (for example, distinguishing birth `+e₁` from migration
`-e₂ + e₁`), build a `DemographicReactionSystem` directly and wrap it in
a `FiniteStateReactionProblem`.

``` julia
K_cap = 40.0  # juvenile carrying capacity

rxns = [
    # Density-dependent juvenile birth produced by adults
    DemographicReaction((n, p, t) -> max(0.0, f * n[2] * (1.0 - n[1] / K_cap)), 2, 1 => +1),
    # Maturation: juvenile -> adult (-e1 + e2)
    DemographicReaction((n, p, t) -> g * n[1], 2, 1 => -1, 2 => +1),
    # Stage-specific deaths
    DemographicReaction((n, p, t) -> mu_J * n[1], 2, 1 => -1),
    DemographicReaction((n, p, t) -> mu_A * n[2], 2, 2 => -1),
]
sys = DemographicReactionSystem(2, rxns)

# Low-level direct Gillespie call returns raw jump event times and integer states
ts_raw, us_raw = gillespie(MersenneTwister(7), sys, [10, 6], (0.0, 20.0))
println("Direct gillespie call recorded ", length(ts_raw) - 1, " jump events; ",
        "final counts = ", us_raw[end])

# High-level FiniteStateReactionProblem solved via CommonSolve.solve
rprob = FiniteStateReactionProblem(sys, [10, 6], (0.0, 20.0))
rsol = solve(rprob, Demographic(); rng = MersenneTwister(7), saveat = 0.5)
println("Reaction problem solution: ", rsol)
```

    Direct gillespie call recorded 230 jump events; final counts = [4, 9]
    Reaction problem solution: FiniteStateDemographicSolution(41 points, retcode=Success)

## 3. Ensemble quasi-extinction risk

Because `demographic_ensemble` returns a `(n_time × n_reps)` matrix of
total population sizes, it plugs directly into
`StructuredPopulationCore.quasi_extinction` to estimate cumulative
extinction or quasi-extinction probability over time.

``` julia
dd_totals, dd_sols = demographic_ensemble(
    rprob; n_reps = 300, saveat = 0.5, rng = MersenneTwister(99)
)

t_dd = dd_sols[1].t
qe_ext = quasi_extinction(dd_totals; threshold = 1.0, times = t_dd)   # exact extinction (N < 1 ⇔ N == 0)
qe_5   = quasi_extinction(dd_totals; threshold = 5.0, times = t_dd)   # quasi-extinction (N < 5)

println("Over t ∈ [0, 20] (300 replicates, u₀ = [10, 6], K = 40):")
println("  P(extinction, N = 0):      ", round(qe_ext.prob_extinct; digits = 3))
println("  P(quasi-extinction, N < 5): ", round(qe_5.prob_extinct; digits = 3))
```

    Over t ∈ [0, 20] (300 replicates, u₀ = [10, 6], K = 40):
      P(extinction, N = 0):      0.023
      P(quasi-extinction, N < 5): 0.19

``` julia
plot(t_dd, qe_5.cumulative_risk; lw = 2.5, color = :darkorange,
     label = "Quasi-extinction (N < 5)",
     xlabel = "Time", ylabel = "Cumulative probability",
     ylim = (0, 1), title = "Cumulative extinction risk in a small population")
plot!(t_dd, qe_ext.cumulative_risk; lw = 2.5, color = :crimson, ls = :dash,
      label = "Extinction (N = 0)")
```

![](04_demographic_stochasticity_files/figure-commonmark/cell-7-output-1.svg)

## Summary

- `solve(prob::FiniteStateGeneratorProblem, Demographic())` builds a
  CTMC via `generator_reactions` whose mean matches the deterministic
  generator ODE.
- `DemographicReaction`, `DemographicReactionSystem`, `gillespie`, and
  `FiniteStateReactionProblem` handle arbitrary nonlinear propensities
  and explicit event stoichiometries.
- `demographic_ensemble` runs replicate realizations on a common grid
  and feeds directly into `quasi_extinction`.
