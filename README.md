# FiniteStatePopulationDynamics.jl

Finite-state, continuous-time population dynamics in Julia. This package is the
continuous-time sibling of
[MatrixProjectionModels.jl](https://github.com/ecorecipes/MatrixProjectionModels.jl):
it takes the same discrete-stage state space and lifts it into continuous time
via infinitesimal generator matrices, delay generator terms, and exact
continuous-time Markov jump processes for demographic stochasticity.

Environmental and broader continuous-time stochastic semantics remain out of
core scope and are intended to layer on top as downstream packages.

## Features

- **Generator problems**: `FiniteStateGeneratorProblem` — deterministic
  infinitesimal generator (Q-matrix) dynamics, lowered to ODEs.
- **Delay generator terms**: `DelayGeneratorTerm` + `DelayFiniteStateProblem`
  for finite-state continuous-time systems with maturation delays, lowered to
  DDEs.
- **Demographic stochasticity**: exact continuous-time Markov jump processes via
  `FiniteStateReactionProblem`, `Demographic()`, `generator_reactions`,
  `gillespie`, and `demographic_ensemble` (compatible with
  `StructuredPopulationCore.quasi_extinction`).
- **SciML lowering**: `to_ode_problem`, `to_dde_problem`, and
  `CommonSolve.solve` dispatch into the SciML solver stack.
- **Events and callbacks**: domain-aware state mutators (`set_state!`,
  `add_to_state!`, `scale_state!`, `transfer_state!`) and convenience builders
  (`scheduled_event`, `periodic_event`, `threshold_event`,
  `combine_callbacks`).
- **Categorical lowering target**: integrates with
  [CategoricalPopulationDynamics.jl](https://github.com/ecorecipes/CategoricalPopulationDynamics.jl)
  via a dedicated weakdep extension so valued/labelled categorical nets can
  lower directly to a finite-state continuous-time problem.
- **Resilience operators**: `linearise` (from
  [ResilienceCore.jl](https://github.com/ecorecipes/ResilienceCore.jl)) gives the
  generator, the Jacobian at an equilibrium, or the periodic operator of a
  problem, for ResilienceCore's stability and transient metrics.

## Vignettes

- [`01_introduction`](vignettes/01_introduction/01_introduction.md) — finite-state generator problems and ODE lowering.
- [`02_events_and_callbacks`](vignettes/02_events_and_callbacks/02_events_and_callbacks.md) — domain-aware state mutators and scheduled/threshold events.
- [`03_delay_dynamics`](vignettes/03_delay_dynamics/03_delay_dynamics.md) — delay-generator terms and DDE lowering.
- [`04_demographic_stochasticity`](vignettes/04_demographic_stochasticity/04_demographic_stochasticity.md) — exact Gillespie jump processes, explicit reaction systems, and ensemble quasi-extinction risk.

## Installation

This package is not yet registered in the Julia General registry. Install
directly from GitHub:

```julia
using Pkg
Pkg.add(url="https://github.com/ecorecipes/FiniteStatePopulationDynamics.jl")
```

## Quick start

```julia
using FiniteStatePopulationDynamics, OrdinaryDiffEq

# 3-state generator: state 1 -> 2 -> 3 at rates 0.5 and 0.3
Q = [-0.5  0.0  0.0;
      0.5 -0.3  0.0;
      0.0  0.3  0.0]
u0 = [100.0, 0.0, 0.0]

prob = FiniteStateGeneratorProblem(Q, u0, (0.0, 20.0))
sol  = solve(prob, Tsit5())
```

## Related

- [StructuredPopulationCore.jl](https://github.com/ecorecipes/StructuredPopulationCore.jl)
  — shared abstractions (domains, state/time semantics, analysis primitives)
- [MatrixProjectionModels.jl](https://github.com/ecorecipes/MatrixProjectionModels.jl)
  — discrete-state, discrete-time matrix projection models
- [IntegralProjectionModels.jl](https://github.com/ecorecipes/IntegralProjectionModels.jl)
  — continuous-state, discrete-time integral projection models
- [ContinuousStatePopulationDynamics.jl](https://github.com/ecorecipes/ContinuousStatePopulationDynamics.jl)
  — continuous-state, continuous-time dynamics
- [CategoricalPopulationDynamics.jl](https://github.com/ecorecipes/CategoricalPopulationDynamics.jl)
  — compositional categorical front-end that lowers to the finite-state backend
- [PhysiologicallyBasedDemographicModels.jl](https://github.com/ecorecipes/PhysiologicallyBasedDemographicModels.jl)
  — application-level PBDM reference suite
