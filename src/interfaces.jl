# EcologicalInterfaces.jl adapter verbs for AeolisProblem and AeolisSolution.

function _update_aeolis_problem(prob::AeolisProblem, nt::NamedTuple)
    base_p = (hasproperty(nt, :p) && nt.p isa AeolisParameters) ? nt.p : prob.p
    param_kw = Dict{Symbol,Any}()
    trait_kw = Dict{Symbol,Any}()

    for (k, v) in pairs(nt)
        if k === :p || k === :tspan || k === :u0 || k === :traits || k === :marram_traits
            continue
        elseif k === :callback
            v isa AbstractString && (param_kw[k] = v)
        elseif haskey(PARAMETER_INDEX, k)
            param_kw[k] = v
        elseif k in MARRAM_TRAIT_NAMES
            trait_kw[k] = v
        end
    end

    p_new = isempty(param_kw) ? base_p : remake_parameters(base_p; param_kw...)

    base_tr = if hasproperty(nt, :marram_traits) && nt.marram_traits isa MarramTraits
        nt.marram_traits
    elseif hasproperty(nt, :traits) && nt.traits isa MarramTraits
        nt.traits
    else
        prob.traits
    end

    if hasproperty(nt, :marram_traits) && nt.marram_traits isa NamedTuple
        for (k, v) in pairs(nt.marram_traits)
            trait_kw[k] = v
        end
    end
    if hasproperty(nt, :traits) && nt.traits isa NamedTuple
        for (k, v) in pairs(nt.traits)
            trait_kw[k] = v
        end
    end

    tr_new = if isempty(trait_kw)
        base_tr
    else
        tr0 = base_tr === nothing ? marram_traits(p_new) : base_tr
        MarramTraits(tr0; trait_kw...)
    end

    tspan_new = if hasproperty(nt, :tspan)
        nt.tspan
    elseif haskey(param_kw, :tstart) || haskey(param_kw, :tstop)
        (p_new.tstart, p_new.tstop)
    else
        prob.tspan
    end

    u0_new = hasproperty(nt, :u0) ? nt.u0 : prob.u0

    cb_new = if hasproperty(nt, :callback) && !(nt.callback isa AbstractString)
        _combine_callbacks(prob.callback, nt.callback)
    else
        prob.callback
    end

    return AeolisProblem(p_new; tspan=tspan_new, u0=u0_new, callback=cb_new, traits=tr_new)
end

# ─── with_parameters ──────────────────────────────────────────────────────────

function EcologicalInterfaces.with_parameters(prob::AeolisProblem, θ::NamedTuple)
    return _update_aeolis_problem(prob, θ)
end

function EcologicalInterfaces.with_parameters(prob::AeolisProblem, p::AeolisParameters)
    return remake(prob; p=p)
end

function EcologicalInterfaces.with_parameters(prob::AeolisProblem, tr::MarramTraits)
    return remake(prob; traits=tr)
end

# ─── apply_action ─────────────────────────────────────────────────────────────

EcologicalInterfaces.apply_action(prob::AeolisProblem, ::Nothing) = prob
EcologicalInterfaces.apply_action(prob::AeolisProblem, ::NoIntervention) = prob

function EcologicalInterfaces.apply_action(prob::AeolisProblem,
                                           cb::Union{SciMLBase.DiscreteCallback,
                                                     SciMLBase.CallbackSet})
    return remake(prob; callback=_combine_callbacks(prob.callback, cb))
end

function EcologicalInterfaces.apply_action(prob::AeolisProblem, tr::MarramTraits)
    return remake(prob; traits=tr)
end

function EcologicalInterfaces.apply_action(prob::AeolisProblem, action::NamedTuple)
    return _update_aeolis_problem(prob, action)
end

function EcologicalInterfaces.apply_action(prob::AeolisProblem, action::Function)
    return action(prob)
end

function EcologicalInterfaces.apply_action(prob::AeolisProblem, action)
    applicable(action, prob) && return action(prob)
    return throw(ArgumentError("unsupported action of type $(typeof(action)) for AeolisProblem"))
end

# ─── simulate ─────────────────────────────────────────────────────────────────

function EcologicalInterfaces.simulate(prob::AeolisProblem;
                                       rng::Random.AbstractRNG=Random.Xoshiro(0),
                                       alg::AbstractAeolisAlgorithm=default_algorithm(prob.p),
                                       kwargs...)
    return solve(prob, alg; rng, kwargs...)
end

# ─── outcome ──────────────────────────────────────────────────────────────────

function EcologicalInterfaces.outcome(sol::AeolisSolution)
    zb = sol.u.zb
    zb0 = sol.u.zb0
    area = sol.u.dsdn
    rhoveg = sol.u.rhoveg
    hveg = sol.u.hveg

    dune_volume = 0.0
    net_volume_change = 0.0
    erosion_volume = 0.0
    accretion_volume = 0.0
    vegetated_area = 0.0
    for i in eachindex(zb)
        a = Float64(area[i])
        z = Float64(zb[i])
        dz = z - Float64(zb0[i])
        dune_volume += max(z, 0.0) * a
        net_volume_change += dz * a
        if dz < 0.0
            erosion_volume += -dz * a
        else
            accretion_volume += dz * a
        end
        vegetated_area += Float64(rhoveg[i]) * a
    end

    return (; mean_bed_elevation=Float64(mean(zb)),
            max_bed_elevation=Float64(maximum(zb)), dune_volume, net_volume_change,
            erosion_volume, accretion_volume,
            mean_vegetation_cover=Float64(mean(rhoveg)),
            mean_vegetation_height=Float64(mean(hveg)), vegetated_area)
end

function EcologicalInterfaces.outcome(::AeolisProblem, sol::AeolisSolution)
    return EcologicalInterfaces.outcome(sol)
end
