# Problems and solutions

```@docs
Aeolis
AeolisProblem
init(::AeolisProblem, ::AbstractAeolisAlgorithm)
solve(::AeolisProblem, ::AbstractAeolisAlgorithm)
step!(::AeolisIntegrator, ::Integer)
solve!(::AeolisIntegrator)
remake(::AeolisProblem)
reinit!(::AeolisIntegrator)
AeolisIntegrator
AeolisSolution
transect
statistic
save_restart
AbstractAeolisAlgorithm
EulerBackward
CrankNicolson
EulerForward
default_algorithm
AbstractTransportSolver
Trunk
Pieter
SteadyState
SteadyStatePieter
SciMLSteadyState
read_config
write_config
run_config
write_netcdf
load_array
```

## Decision analysis

`Aeolis.jl` implements the `EcologicalInterfaces.jl` adapter verbs (`with_parameters`,
`apply_action`, `simulate`, `outcome`) and provides an optional weak-dependency extension for
`DecisionAnalysis.jl` (MIT). Because `Aeolis.jl` (GPLv3+) consumes the MIT-licensed interface
and decision packages without either MIT package referencing `Aeolis.jl`, the GPLv3+ / MIT
licence boundary is preserved.

```@docs
AbstractCoastalAction
BeachNourishment
SandFenceAction
VegetationPlanting
CoastalManagementAction
ManagedAeolisProblem
aeolis_utility
aeolis_decision_problem
aeolis_monitoring_study
```

## Exceptions

```@docs
AeolisError
ConfigurationError
UnknownOptionError
UnsupportedOptionError
```
