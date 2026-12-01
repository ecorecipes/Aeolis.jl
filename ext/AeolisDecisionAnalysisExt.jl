"""
    AeolisDecisionAnalysisExt

Weak-dependency extension bridging `Aeolis.jl` (GPLv3+) with `DecisionAnalysis.jl` (MIT).
The core `EcologicalInterfaces` adapter verbs (`with_parameters`, `apply_action`, `simulate`,
`outcome`) are implemented in `Aeolis.jl`; this extension adds coastal utility and decision
problem builders (`aeolis_utility`, `aeolis_decision_problem`) and Gaussian topographic/LiDAR
monitoring study designs (`aeolis_monitoring_study` / `AeolisSurveyStudy <: AbstractStudyDesign`)
for EVSI computation.

Licence boundary: `Aeolis.jl` (GPLv3+) consumes the MIT-licensed `DecisionAnalysis.jl` strictly
as an optional weak dependency; `DecisionAnalysis.jl` carries no reference to `Aeolis.jl`.
"""
module AeolisDecisionAnalysisExt

using Aeolis: Aeolis, AbstractAeolisAlgorithm, AbstractCoastalAction, AeolisProblem,
              ManagedAeolisProblem, default_algorithm, solve
using DecisionAnalysis: DecisionAnalysis, AbstractRegression, AbstractStudyDesign,
                        DecisionProblem, FunctionUtility, SampleBelief, SplineRegression,
                        SummaryStatistics, outcomes, payoff_table
using EcologicalInterfaces: AbstractUtility, NoIntervention, outcome, simulate,
                            with_parameters
using Random: AbstractRNG, Xoshiro

# ─── Utility & DecisionProblem builders ───────────────────────────────────────

function _aeolis_utility(; metric::Symbol=:dune_volume, benefit_weight::Real=1.0,
                         erosion_penalty::Real=0.0, vegetation_weight::Real=0.0,
                         cost_weight::Real=1.0, fn=nothing)
    bw = Float64(benefit_weight)
    ep = Float64(erosion_penalty)
    vw = Float64(vegetation_weight)
    cw = Float64(cost_weight)
    isfinite(bw) ||
        throw(ArgumentError("benefit_weight must be finite, got $benefit_weight"))
    (isfinite(ep) && ep >= 0.0) ||
        throw(ArgumentError("erosion_penalty must be finite and nonnegative, got $erosion_penalty"))
    isfinite(vw) ||
        throw(ArgumentError("vegetation_weight must be finite, got $vegetation_weight"))
    (isfinite(cw) && cw >= 0.0) ||
        throw(ArgumentError("cost_weight must be finite and nonnegative, got $cost_weight"))
    if fn !== nothing
        return FunctionUtility(o -> Float64(fn(o)); name=:aeolis_custom)
    end
    return FunctionUtility(; name=metric) do o
        haskey(o, metric) ||
            throw(ArgumentError("outcome $(keys(o)) has no field :$metric"))
        er = haskey(o, :erosion_volume) ? Float64(o.erosion_volume) : 0.0
        va = haskey(o, :vegetated_area) ? Float64(o.vegetated_area) : 0.0
        cost = haskey(o, :management_cost) ? Float64(o.management_cost) : 0.0
        return bw * Float64(getproperty(o, metric)) - ep * er + vw * va - cw * cost
    end
end

function _normalise_actions(actions)
    if actions isa NamedTuple
        return Pair{Symbol,Any}[Symbol(k) => v for (k, v) in pairs(actions)]
    elseif actions isa AbstractDict
        return Pair{Symbol,Any}[Symbol(k) => v for (k, v) in pairs(actions)]
    end
    out = Pair{Symbol,Any}[]
    for (i, item) in enumerate(actions)
        if item isa Pair
            push!(out, Symbol(first(item)) => last(item))
        elseif item isa NoIntervention
            push!(out, :no_intervention => item)
        elseif item isa AbstractCoastalAction
            push!(out, item.name => item)
        else
            push!(out, Symbol(:action_, i) => item)
        end
    end
    return out
end

function _aeolis_decision_problem(prob, actions, draws; utility=nothing,
                                  metric::Symbol=:dune_volume, benefit_weight::Real=1.0,
                                  erosion_penalty::Real=0.0, vegetation_weight::Real=0.0,
                                  cost_weight::Real=1.0, replicates::Integer=1,
                                  seed::Integer=1, baseline=nothing, feasible=nothing,
                                  belief=nothing)
    act_pairs = _normalise_actions(actions)
    isempty(act_pairs) && throw(ArgumentError("actions must be non-empty"))
    sample_bel = draws isa SampleBelief ? draws : SampleBelief(draws)
    tbl = outcomes(prob, act_pairs, sample_bel; replicates=Int(replicates), seed=Int(seed),
                   on_error=:throw)
    u = if utility === nothing
        _aeolis_utility(; metric, benefit_weight, erosion_penalty, vegetation_weight,
                        cost_weight)
    elseif utility isa AbstractUtility
        utility
    else
        FunctionUtility(o -> Float64(utility(o)); name=:aeolis_custom)
    end
    pt = payoff_table(tbl, u)
    bel = belief === nothing ? SampleBelief(tbl) : belief
    base_sym = baseline === nothing ? nothing : Symbol(baseline)
    return DecisionProblem(pt, bel; feasible, baseline=base_sym)
end

# ─── Gaussian topographic / LiDAR monitoring study (EVSI) ─────────────────────

struct AeolisSurveyStudy{P,A} <: AbstractStudyDesign
    prob::P
    metric::Symbol
    sd::Float64
    n::Int
    alg::A
end

function _aeolis_monitoring_study(prob; metric::Symbol=:dune_volume, sd::Real=1.0,
                                  n::Integer=1, alg=nothing)
    prob isa Union{AeolisProblem,ManagedAeolisProblem} ||
        throw(ArgumentError("prob must be an AeolisProblem or ManagedAeolisProblem, got $(typeof(prob))"))
    sdf = Float64(sd)
    (isfinite(sdf) && sdf > 0.0) ||
        throw(ArgumentError("sd must be finite and positive, got $sd"))
    n >= 1 || throw(ArgumentError("n must be at least 1, got $n"))
    alg === nothing || alg isa AbstractAeolisAlgorithm ||
        throw(ArgumentError("alg must be nothing or an AbstractAeolisAlgorithm, got $(typeof(alg))"))
    return AeolisSurveyStudy(prob, metric, sdf, Int(n), alg)
end

function _survey_mean(s::AeolisSurveyStudy, θ, rng::AbstractRNG)
    p_θ = with_parameters(s.prob, θ)
    sol = if s.alg === nothing
        simulate(p_θ; rng)
    else
        p_raw = p_θ isa ManagedAeolisProblem ? p_θ.prob : p_θ
        solve(p_raw, s.alg; rng)
    end
    o = outcome(p_θ, sol)
    haskey(o, s.metric) ||
        throw(ArgumentError("outcome $(keys(o)) has no field :$(s.metric)"))
    return Float64(getproperty(o, s.metric))
end

function DecisionAnalysis.simulate_study(rng::AbstractRNG, s::AeolisSurveyStudy, θ)
    μ = _survey_mean(s, θ, Xoshiro(rand(rng, UInt64)))
    return (; xbar=μ + s.sd / sqrt(s.n) * randn(rng))
end

function DecisionAnalysis.study_loglikelihood(s::AeolisSurveyStudy, data, θ)
    μ = _survey_mean(s, θ, Xoshiro(0))
    return -s.n * (Float64(data.xbar) - μ)^2 / (2.0 * s.sd^2)
end

function DecisionAnalysis.study_posterior(::AbstractRNG, ::AeolisSurveyStudy, data, prior;
                                          draws::Integer=1000)
    return throw(ArgumentError("AeolisSurveyStudy has no closed-form conjugate posterior; use " *
                               "SummaryStatistics or ImportanceSampling"))
end

end # module AeolisDecisionAnalysisExt
