# EcologicalInterfaces.jl adapter verbs for AeolisProblem and AeolisSolution.

function _update_aeolis_problem(prob::AeolisProblem, nt::NamedTuple)
    base_p = (hasproperty(nt, :p) && nt.p isa AeolisParameters) ? nt.p : prob.p
    param_kw = Dict{Symbol,Any}()
    trait_kw = Dict{Symbol,Any}()

    for (k, v) in pairs(nt)
        if k === :p || k === :tspan || k === :u0 || k === :traits || k === :marram_traits ||
           k === :wind_speed || k === :wind_scale
            continue
        elseif k === :callback
            v isa AbstractString && (param_kw[k] = v)
        elseif haskey(PARAMETER_INDEX, k)
            param_kw[k] = v
        elseif k in MARRAM_TRAIT_NAMES
            trait_kw[k] = v
        end
    end

    if hasproperty(nt, :wind_speed) || hasproperty(nt, :wind_scale)
        wf_base = get(param_kw, :wind_file, base_p.wind_file)
        t0 = haskey(param_kw, :tstart) ? Float64(param_kw[:tstart]) : base_p.tstart
        t1 = haskey(param_kw, :tstop) ? Float64(param_kw[:tstop]) : base_p.tstop
        w = if wf_base === nothing
            [t0 0.0 270.0; max(t1, t0 + 1.0) 0.0 270.0]
        else
            copy(Float64.(wf_base))
        end
        if hasproperty(nt, :wind_speed)
            ws = Float64(nt.wind_speed)
            (isfinite(ws) && ws >= 0.0) ||
                throw(ArgumentError("wind_speed must be finite and nonnegative, got $(nt.wind_speed)"))
            w[:, 2] .= ws
        end
        if hasproperty(nt, :wind_scale)
            sc = Float64(nt.wind_scale)
            (isfinite(sc) && sc >= 0.0) ||
                throw(ArgumentError("wind_scale must be finite and nonnegative, got $(nt.wind_scale)"))
            w[:, 2] .*= sc
        end
        param_kw[:wind_file] = w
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

# ─── Coastal action helpers ───────────────────────────────────────────────────

function _grid_geometry(p::AeolisParameters)
    xg = p.xgrid_file
    xg === nothing && throw(ConfigurationError("no grid: xgrid_file is not set"))
    if ndims(xg) == 1
        xv = Float64.(xg)
        nxp = length(xv)
        dx = Vector{Float64}(undef, nxp)
        if nxp == 1
            dx[1] = 1.0
        else
            dx[1] = abs(xv[2] - xv[1])
            for i in 2:(nxp - 1)
                dx[i] = 0.5 * abs(xv[i + 1] - xv[i - 1])
            end
            dx[nxp] = abs(xv[nxp] - xv[nxp - 1])
        end
        dy = nxp >= 3 ? abs(xv[3] - xv[2]) : (nxp == 2 ? abs(xv[2] - xv[1]) : 1.0)
        area_2d = repeat(dx .* dy, 1, 3)
        return xv, size(xv), (nxp, 3), area_2d
    else
        xm = Float64.(xg)
        nxp, nyp = size(xm)
        ym = Float64.(p.ygrid_file)
        area_2d = Matrix{Float64}(undef, nxp, nyp)
        for j in 1:nyp, i in 1:nxp
            dx = if nxp == 1
                1.0
            elseif i == 1
                abs(xm[2, j] - xm[1, j])
            elseif i == nxp
                abs(xm[nxp, j] - xm[nxp - 1, j])
            else
                0.5 * abs(xm[i + 1, j] - xm[i - 1, j])
            end
            dy = if nyp == 1
                1.0
            elseif j == 1
                abs(ym[i, 2] - ym[i, 1])
            elseif j == nyp
                abs(ym[i, nyp] - ym[i, nyp - 1])
            else
                0.5 * abs(ym[i, j + 1] - ym[i, j - 1])
            end
            area_2d[i, j] = dx * dy
        end
        return xm, size(xm), (nxp, nyp), area_2d
    end
end

function _resolve_coastal_mask(xarr, mask, x_range)
    if mask !== nothing
        size(mask) == size(xarr) ||
            throw(ArgumentError("action mask has size $(size(mask)), expected $(size(xarr))"))
        return BitArray(mask)
    elseif x_range !== nothing
        lo, hi = x_range
        return BitArray((x >= lo && x <= hi) for x in xarr)
    else
        return trues(size(xarr))
    end
end

function _mask_2d(m, sz2d)
    return ndims(m) == 1 ? repeat(BitVector(m), 1, sz2d[2]) : BitMatrix(m)
end

function _apply_coastal(prob::AeolisProblem, act::BeachNourishment)
    xarr, _, sz2d, area_2d = _grid_geometry(prob.p)
    m = _resolve_coastal_mask(xarr, act.mask, act.x_range)
    m2d = _mask_2d(m, sz2d)
    vol = sum(m2d[k] ? act.thickness * area_2d[k] : 0.0 for k in eachindex(m2d))
    cost = act.fixed_cost + act.unit_cost * vol
    if act.time === nothing
        bed0 = prob.p.bed_file
        bed0 === nothing && throw(ConfigurationError("no bed: bed_file is not set"))
        bed_new = copy(Float64.(bed0))
        if size(bed_new) == size(m)
            bed_new[m] .+= act.thickness
        else
            bed_new[m2d] .+= act.thickness
        end
        return ManagedAeolisProblem(remake(prob; bed_file=bed_new), cost)
    else
        t_event = act.time
        delta = zeros(Float64, sz2d)
        delta[m2d] .= act.thickness
        init_fn = (cb, u, t, integ) -> (add_tstop!(integ, t_event); nothing)
        cond_fn = function (u, t, integ)
            t_prev = t - integ.dt * integ.model.p.accfac
            return isapprox(t, t_event; atol=1e-6) ||
                   (t > t_event && t_prev < t_event - 1e-6)
        end
        aff_fn = function (integ)
            integ[:zb] = integ[:zb] .+ delta
            return nothing
        end
        cb = DiscreteCallback(cond_fn, aff_fn; initialize=init_fn)
        prob_new = remake(prob; callback=_combine_callbacks(prob.callback, cb))
        return ManagedAeolisProblem(prob_new, cost)
    end
end

function _apply_coastal(prob::AeolisProblem, act::SandFenceAction)
    xarr, sz_in, sz2d, area_2d = _grid_geometry(prob.p)
    fence = zeros(Float64, sz_in)
    if act.mask !== nothing
        size(act.mask) == sz_in ||
            throw(ArgumentError("fence mask has size $(size(act.mask)), expected $sz_in"))
        fence[act.mask] .= act.height
    elseif act.x_positions !== nothing
        xcol = ndims(xarr) == 1 ? xarr : vec(xarr[:, 1])
        for xp in act.x_positions
            i = argmin(abs.(xcol .- xp))
            if ndims(fence) == 1
                fence[i] = act.height
            else
                fence[i, :] .= act.height
            end
        end
    elseif act.x_range !== nothing
        lo, hi = act.x_range
        for k in eachindex(xarr)
            if lo <= xarr[k] <= hi
                fence[k] = act.height
            end
        end
    else
        i = cld(size(xarr, 1), 2)
        if ndims(fence) == 1
            fence[i] = act.height
        else
            fence[i, :] .= act.height
        end
    end
    n_fenced = count(>(0.0), fence)
    cost = act.fixed_cost + act.unit_cost * Float64(n_fenced)
    prob_new = remake(prob; process_fences=true, fence_file=fence)
    return ManagedAeolisProblem(prob_new, cost)
end

function _apply_coastal(prob::AeolisProblem, act::VegetationPlanting)
    xarr, sz_in, sz2d, area_2d = _grid_geometry(prob.p)
    m = _resolve_coastal_mask(xarr, act.mask, act.x_range)
    m2d = _mask_2d(m, sz2d)
    veg0 = prob.p.veg_file
    veg = if veg0 === nothing
        zeros(Float64, sz_in)
    elseif size(veg0) == sz_in
        copy(Float64.(veg0))
    else
        zeros(Float64, sz_in)
    end
    for k in eachindex(m)
        if m[k]
            veg[k] = max(veg[k], act.cover)
        end
    end
    planted_area = sum(m2d[k] ? area_2d[k] : 0.0 for k in eachindex(m2d))
    cost = act.fixed_cost + act.unit_cost * planted_area
    kw = Dict{Symbol,Any}(:process_vegetation => true, :veg_file => veg)
    act.veg_model === nothing || (kw[:veg_model] = act.veg_model)
    tr_new = act.traits === nothing ? prob.traits : act.traits
    prob_new = remake(prob; traits=tr_new, kw...)
    return ManagedAeolisProblem(prob_new, cost)
end

function _apply_coastal(prob::AeolisProblem, act::CoastalManagementAction)
    mp = ManagedAeolisProblem(prob, act.fixed_cost)
    for sub in act.actions
        mp = EcologicalInterfaces.apply_action(mp, sub)
    end
    return mp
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

function EcologicalInterfaces.with_parameters(mp::ManagedAeolisProblem, θ)
    return ManagedAeolisProblem(EcologicalInterfaces.with_parameters(mp.prob, θ),
                                mp.management_cost)
end

# ─── apply_action ─────────────────────────────────────────────────────────────

EcologicalInterfaces.apply_action(prob::AeolisProblem, ::Nothing) = prob
EcologicalInterfaces.apply_action(prob::AeolisProblem, ::NoIntervention) = prob

function EcologicalInterfaces.apply_action(prob::AeolisProblem,
                                           action::AbstractCoastalAction)
    return _apply_coastal(prob, action)
end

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

EcologicalInterfaces.apply_action(mp::ManagedAeolisProblem, ::Nothing) = mp
EcologicalInterfaces.apply_action(mp::ManagedAeolisProblem, ::NoIntervention) = mp

function EcologicalInterfaces.apply_action(mp::ManagedAeolisProblem,
                                           action::AbstractCoastalAction)
    mp2 = _apply_coastal(mp.prob, action)
    return ManagedAeolisProblem(mp2.prob, mp.management_cost + mp2.management_cost)
end

function EcologicalInterfaces.apply_action(mp::ManagedAeolisProblem, action)
    p_new = EcologicalInterfaces.apply_action(mp.prob, action)
    p_new isa ManagedAeolisProblem &&
        return ManagedAeolisProblem(p_new.prob, mp.management_cost + p_new.management_cost)
    return ManagedAeolisProblem(p_new, mp.management_cost)
end

# ─── simulate ─────────────────────────────────────────────────────────────────

function EcologicalInterfaces.simulate(prob::AeolisProblem;
                                       rng::Random.AbstractRNG=Random.Xoshiro(0),
                                       alg::AbstractAeolisAlgorithm=default_algorithm(prob.p),
                                       kwargs...)
    return solve(prob, alg; rng, kwargs...)
end

function EcologicalInterfaces.simulate(mp::ManagedAeolisProblem;
                                       rng::Random.AbstractRNG=Random.Xoshiro(0),
                                       alg::AbstractAeolisAlgorithm=default_algorithm(mp.prob.p),
                                       kwargs...)
    return solve(mp.prob, alg; rng, kwargs...)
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
            mean_vegetation_height=Float64(mean(hveg)), vegetated_area,
            management_cost=0.0)
end

function EcologicalInterfaces.outcome(::AeolisProblem, sol::AeolisSolution)
    return EcologicalInterfaces.outcome(sol)
end

function EcologicalInterfaces.outcome(mp::ManagedAeolisProblem, sol::AeolisSolution)
    base = EcologicalInterfaces.outcome(sol)
    return merge(base, (; management_cost=mp.management_cost))
end
