# Coastal management actions and DecisionAnalysis.jl weak-dependency extension entry points.
#
# Licence boundary: Aeolis.jl is distributed under GPLv3+. It consumes the MIT-licensed
# EcologicalInterfaces.jl (direct dependency) and DecisionAnalysis.jl (optional weak dependency);
# neither MIT package references Aeolis.jl.

"""
    AbstractCoastalAction <: EcologicalInterfaces.AbstractEcologicalAction

Supertype of typed coastal management interventions for [`AeolisProblem`](@ref):
[`BeachNourishment`](@ref), [`SandFenceAction`](@ref), [`VegetationPlanting`](@ref), and
[`CoastalManagementAction`](@ref).
"""
abstract type AbstractCoastalAction <: AbstractEcologicalAction end

"""
    BeachNourishment(; thickness, x_range=nothing, mask=nothing, time=nothing,
                     unit_cost=0.0, fixed_cost=0.0, name=:beach_nourishment)

Coastal nourishment intervention adding `thickness` (m) of sand to the bed.

- `x_range`: optional `(xmin, xmax)` cross-shore interval (m) receiving sand (`nothing`
  applies across the full domain unless `mask` is given).
- `mask`: optional boolean vector (for a transect) or matrix (for a 2-D grid) selecting cells
  to nourish.
- `time`: optional nourishment time (s). When `nothing`, raises the initial bed `bed_file`
  before simulation; when a nonnegative time `t`, schedules a `DiscreteCallback` that raises
  `zb` at `t` (adding `t` to integrator `tstops`).
- `unit_cost`: variable cost per cubic metre of sand placed.
- `fixed_cost`: fixed mobilisation cost.
"""
struct BeachNourishment <: AbstractCoastalAction
    name::Symbol
    thickness::Float64
    x_range::Union{Nothing,Tuple{Float64,Float64}}
    mask::Union{Nothing,BitArray}
    time::Union{Nothing,Float64}
    unit_cost::Float64
    fixed_cost::Float64
    function BeachNourishment(name::Symbol, thickness::Real, x_range, mask, time,
                              unit_cost::Real, fixed_cost::Real)
        th = Float64(thickness)
        (isfinite(th) && th > 0.0) ||
            throw(ArgumentError("thickness must be finite and positive, got $thickness"))
        xr = if x_range === nothing
            nothing
        else
            lo, hi = Float64(x_range[1]), Float64(x_range[2])
            (isfinite(lo) && isfinite(hi) && lo <= hi) ||
                throw(ArgumentError("x_range must be ordered finite bounds, got $x_range"))
            (lo, hi)
        end
        m = mask === nothing ? nothing : BitArray(mask)
        tm = if time === nothing
            nothing
        else
            tf = Float64(time)
            (isfinite(tf) && tf >= 0.0) ||
                throw(ArgumentError("time must be finite and nonnegative, got $time"))
            tf
        end
        uc = Float64(unit_cost)
        fc = Float64(fixed_cost)
        (isfinite(uc) && uc >= 0.0) ||
            throw(ArgumentError("unit_cost must be finite and nonnegative, got $unit_cost"))
        (isfinite(fc) && fc >= 0.0) ||
            throw(ArgumentError("fixed_cost must be finite and nonnegative, got $fixed_cost"))
        return new(name, th, xr, m, tm, uc, fc)
    end
end

function BeachNourishment(; thickness::Real, x_range=nothing, mask=nothing, time=nothing,
                          unit_cost::Real=0.0, fixed_cost::Real=0.0,
                          name::Symbol=:beach_nourishment)
    return BeachNourishment(name, thickness, x_range, mask, time, unit_cost, fixed_cost)
end

"""
    SandFenceAction(; height=1.0, x_positions=nothing, x_range=nothing, mask=nothing,
                    unit_cost=0.0, fixed_cost=0.0, name=:sand_fence)

Sand-fence installation intervention enabling `process_fences = true` with fence height
`height` (m, in `[0.1, 1.5]` per AeoLiS exposed-fence limits) placed at `x_positions`
(nearest grid columns), across `x_range`, or at `mask`.

- `unit_cost`: cost per metre of fence (or per fenced cell when `dy = 1`).
- `fixed_cost`: fixed installation cost.
"""
struct SandFenceAction <: AbstractCoastalAction
    name::Symbol
    height::Float64
    x_positions::Union{Nothing,Vector{Float64}}
    x_range::Union{Nothing,Tuple{Float64,Float64}}
    mask::Union{Nothing,BitArray}
    unit_cost::Float64
    fixed_cost::Float64
    function SandFenceAction(name::Symbol, height::Real, x_positions, x_range, mask,
                             unit_cost::Real, fixed_cost::Real)
        h = Float64(height)
        (isfinite(h) && 0.1 <= h <= 1.5) ||
            throw(ArgumentError("sand fence height must lie in [0.1, 1.5] m, got $height"))
        xp = if x_positions === nothing
            nothing
        else
            v = Float64[Float64(x) for x in x_positions]
            (isempty(v) || !all(isfinite, v)) &&
                throw(ArgumentError("x_positions must be non-empty finite coordinates"))
            v
        end
        xr = if x_range === nothing
            nothing
        else
            lo, hi = Float64(x_range[1]), Float64(x_range[2])
            (isfinite(lo) && isfinite(hi) && lo <= hi) ||
                throw(ArgumentError("x_range must be ordered finite bounds, got $x_range"))
            (lo, hi)
        end
        m = mask === nothing ? nothing : BitArray(mask)
        uc = Float64(unit_cost)
        fc = Float64(fixed_cost)
        (isfinite(uc) && uc >= 0.0) ||
            throw(ArgumentError("unit_cost must be finite and nonnegative, got $unit_cost"))
        (isfinite(fc) && fc >= 0.0) ||
            throw(ArgumentError("fixed_cost must be finite and nonnegative, got $fixed_cost"))
        return new(name, h, xp, xr, m, uc, fc)
    end
end

function SandFenceAction(; height::Real=1.0, x_positions=nothing, x_range=nothing,
                         mask=nothing, unit_cost::Real=0.0, fixed_cost::Real=0.0,
                         name::Symbol=:sand_fence)
    return SandFenceAction(name, height, x_positions, x_range, mask, unit_cost, fixed_cost)
end

"""
    VegetationPlanting(; cover=0.5, x_range=nothing, mask=nothing, veg_model=nothing,
                       traits=nothing, unit_cost=0.0, fixed_cost=0.0,
                       name=:vegetation_planting)

Coastal dune vegetation / marram-grass planting intervention enabling
`process_vegetation = true` and setting initial cover to at least `cover ∈ (0, 1]` on
targeted cells (`x_range`, `mask`, or the full domain).

- `veg_model`: optional `:legacy` or `:marram` override.
- `traits`: optional [`MarramTraits`](@ref) override (for marram-grass plantings).
- `unit_cost`: cost per square metre planted.
- `fixed_cost`: fixed planting setup cost.
"""
struct VegetationPlanting <: AbstractCoastalAction
    name::Symbol
    cover::Float64
    x_range::Union{Nothing,Tuple{Float64,Float64}}
    mask::Union{Nothing,BitArray}
    veg_model::Union{Nothing,Symbol}
    traits::Union{Nothing,MarramTraits}
    unit_cost::Float64
    fixed_cost::Float64
    function VegetationPlanting(name::Symbol, cover::Real, x_range, mask,
                                veg_model::Union{Nothing,Symbol},
                                traits::Union{Nothing,MarramTraits},
                                unit_cost::Real, fixed_cost::Real)
        cv = Float64(cover)
        (isfinite(cv) && 0.0 < cv <= 1.0) ||
            throw(ArgumentError("vegetation cover must lie in (0, 1], got $cover"))
        xr = if x_range === nothing
            nothing
        else
            lo, hi = Float64(x_range[1]), Float64(x_range[2])
            (isfinite(lo) && isfinite(hi) && lo <= hi) ||
                throw(ArgumentError("x_range must be ordered finite bounds, got $x_range"))
            (lo, hi)
        end
        m = mask === nothing ? nothing : BitArray(mask)
        if veg_model !== nothing
            veg_model in (:legacy, :marram) ||
                throw(ArgumentError("veg_model must be :legacy or :marram, got :$veg_model"))
        end
        uc = Float64(unit_cost)
        fc = Float64(fixed_cost)
        (isfinite(uc) && uc >= 0.0) ||
            throw(ArgumentError("unit_cost must be finite and nonnegative, got $unit_cost"))
        (isfinite(fc) && fc >= 0.0) ||
            throw(ArgumentError("fixed_cost must be finite and nonnegative, got $fixed_cost"))
        return new(name, cv, xr, m, veg_model, traits, uc, fc)
    end
end

function VegetationPlanting(; cover::Real=0.5, x_range=nothing, mask=nothing,
                            veg_model::Union{Nothing,Symbol}=nothing,
                            traits::Union{Nothing,MarramTraits}=nothing,
                            unit_cost::Real=0.0, fixed_cost::Real=0.0,
                            name::Symbol=:vegetation_planting)
    return VegetationPlanting(name, cover, x_range, mask, veg_model, traits, unit_cost,
                              fixed_cost)
end

"""
    CoastalManagementAction(name, actions; fixed_cost=0.0)
    CoastalManagementAction(actions; name=:coastal_management, fixed_cost=0.0)

Composite coastal management portfolio applying a sequence of [`AbstractCoastalAction`](@ref)s
(for example, [`BeachNourishment`](@ref) combined with [`SandFenceAction`](@ref) and
[`VegetationPlanting`](@ref)) and summing their management costs plus any portfolio-level
`fixed_cost`.
"""
struct CoastalManagementAction <: AbstractCoastalAction
    name::Symbol
    actions::Vector{AbstractCoastalAction}
    fixed_cost::Float64
    function CoastalManagementAction(name::Symbol,
                                     actions::AbstractVector{<:AbstractCoastalAction},
                                     fixed_cost::Real)
        fc = Float64(fixed_cost)
        (isfinite(fc) && fc >= 0.0) ||
            throw(ArgumentError("fixed_cost must be finite and nonnegative, got $fixed_cost"))
        return new(name, collect(AbstractCoastalAction, actions), fc)
    end
end

function CoastalManagementAction(name::Symbol,
                                 actions::AbstractVector{<:AbstractCoastalAction};
                                 fixed_cost::Real=0.0)
    return CoastalManagementAction(name, actions, fixed_cost)
end

function CoastalManagementAction(actions::AbstractVector{<:AbstractCoastalAction};
                                 name::Symbol=:coastal_management, fixed_cost::Real=0.0)
    return CoastalManagementAction(name, actions, fixed_cost)
end

"""
    ManagedAeolisProblem(prob::AeolisProblem; management_cost=0.0)

An [`AeolisProblem`](@ref) annotated with coastal management cost. Returned by
`EcologicalInterfaces.apply_action` when applying an [`AbstractCoastalAction`](@ref). Calling
`EcologicalInterfaces.outcome` records `management_cost` alongside all standard
[`AeolisSolution`](@ref) geomorphological and vegetation outcomes.
"""
struct ManagedAeolisProblem{P<:AeolisProblem}
    prob::P
    management_cost::Float64
    function ManagedAeolisProblem(prob::P, management_cost::Real) where {P<:AeolisProblem}
        mc = Float64(management_cost)
        (isfinite(mc) && mc >= 0.0) ||
            throw(ArgumentError("management_cost must be finite and nonnegative, got $management_cost"))
        return new{P}(prob, mc)
    end
end

function ManagedAeolisProblem(prob::AeolisProblem; management_cost::Real=0.0)
    return ManagedAeolisProblem(prob,
                                management_cost)
end

# ─── DecisionAnalysis weak-dependency extension entry points ──────────────────

const _NEEDS_DA = "requires DecisionAnalysis.jl: load it first with `using DecisionAnalysis`"

function _require_da_ext(fn::Symbol)
    ext = Base.get_extension(Aeolis, :AeolisDecisionAnalysisExt)
    ext === nothing && throw(ArgumentError("$fn $_NEEDS_DA"))
    return ext
end

"""
    aeolis_utility(; metric=:dune_volume, benefit_weight=1.0, erosion_penalty=0.0,
                   vegetation_weight=0.0, cost_weight=1.0, fn=nothing)

Construct a `DecisionAnalysis.FunctionUtility` (subtyping `EcologicalInterfaces.AbstractUtility`)
for coastal dune management outcomes:

    benefit_weight * outcome[metric] - erosion_penalty * outcome.erosion_volume +
        vegetation_weight * outcome.vegetated_area - cost_weight * outcome.management_cost

Pass `fn = o -> ...` for a custom scalar utility. Requires `using DecisionAnalysis`.
"""
function aeolis_utility(; metric::Symbol=:dune_volume, benefit_weight::Real=1.0,
                        erosion_penalty::Real=0.0, vegetation_weight::Real=0.0,
                        cost_weight::Real=1.0, fn=nothing)
    ext = _require_da_ext(:aeolis_utility)
    return ext._aeolis_utility(; metric, benefit_weight, erosion_penalty, vegetation_weight,
                               cost_weight, fn)
end

"""
    aeolis_decision_problem(prob, actions, draws; utility=nothing, metric=:dune_volume,
                            benefit_weight=1.0, erosion_penalty=0.0, vegetation_weight=0.0,
                            cost_weight=1.0, replicates=1, seed=1, baseline=nothing,
                            feasible=nothing, belief=nothing)

Build a `DecisionAnalysis.DecisionProblem` for an [`AeolisProblem`](@ref) or
[`ManagedAeolisProblem`](@ref) by running `DecisionAnalysis.outcomes` across coastal
management `actions` and uncertain parameter/forcing `draws` with seeded common random
numbers (CRN). Requires `using DecisionAnalysis`.
"""
function aeolis_decision_problem(prob, actions, draws; utility=nothing,
                                 metric::Symbol=:dune_volume, benefit_weight::Real=1.0,
                                 erosion_penalty::Real=0.0, vegetation_weight::Real=0.0,
                                 cost_weight::Real=1.0, replicates::Integer=1,
                                 seed::Integer=1, baseline=nothing, feasible=nothing,
                                 belief=nothing)
    ext = _require_da_ext(:aeolis_decision_problem)
    return ext._aeolis_decision_problem(prob, actions, draws; utility, metric,
                                        benefit_weight, erosion_penalty, vegetation_weight,
                                        cost_weight, replicates, seed, baseline, feasible,
                                        belief)
end

"""
    aeolis_monitoring_study(prob; metric=:dune_volume, sd=1.0, n=1, alg=nothing)

Construct an `AeolisSurveyStudy <: DecisionAnalysis.AbstractStudyDesign` modelling `n`
independent Gaussian topographic/LiDAR measurements of `metric` (an outcome field of
[`AeolisSolution`](@ref), such as `:dune_volume`, `:mean_bed_elevation`, or
`:vegetated_area`) with measurement standard deviation `sd`.

Supports `DecisionAnalysis.simulate_study`, exact Gaussian
`DecisionAnalysis.study_loglikelihood`, and `DecisionAnalysis.SummaryStatistics` for EVSI.
Requires `using DecisionAnalysis`.
"""
function aeolis_monitoring_study(prob; metric::Symbol=:dune_volume, sd::Real=1.0,
                                 n::Integer=1, alg=nothing)
    ext = _require_da_ext(:aeolis_monitoring_study)
    return ext._aeolis_monitoring_study(prob; metric, sd, n, alg)
end
