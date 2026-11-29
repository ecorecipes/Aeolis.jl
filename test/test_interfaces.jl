using EcologicalInterfaces: NoIntervention, no_intervention, with_parameters, apply_action,
                            simulate, outcome

@testset "EcologicalInterfaces adapter" begin
    p = beach_parameters(; tstop=1800.0, output_times=1800.0)
    prob = AeolisProblem(p)

    @testset "with_parameters" begin
        p2 = with_parameters(prob, (grain_size=0.0004, tstop=1200.0))
        @test p2.p.grain_size == [0.0004]
        @test p2.tspan == (0.0, 1200.0)
        # Original problem must not be mutated
        @test prob.p.grain_size == p.grain_size
        @test prob.tspan == (0.0, 1800.0)

        # Marram traits update (individual trait and NamedTuple)
        p_tr = with_parameters(prob, (burial_opt=0.35,))
        @test p_tr.traits isa MarramTraits
        @test p_tr.traits.burial_opt == 0.35
        @test prob.traits === nothing

        p_tr2 = with_parameters(prob, (marram_traits=(; porosity=0.4, r=5.0),))
        @test p_tr2.traits.porosity == 0.4
        @test p_tr2.traits.r == 5.0
    end

    @testset "apply_action, simulate, outcome" begin
        @test apply_action(prob, nothing) === prob
        @test apply_action(prob, no_intervention) === prob
        @test apply_action(prob, NoIntervention()) === prob

        # Callable action
        p_fn = apply_action(prob, pr -> remake(pr; grain_size=0.0005))
        @test p_fn.p.grain_size == [0.0005]

        # NamedTuple action with callback (e.g. beach nourishment raising bed)
        nourish = DiscreteCallback((u, t, integ) -> t == 600.0,
                                   integ -> (integ[:zb] = integ[:zb] .+ 0.5))
        p_nourish = apply_action(prob, (callback=nourish,))
        @test p_nourish.callback === nourish
        @test prob.callback === nothing

        # Direct callback action
        p_cb = apply_action(prob, nourish)
        @test p_cb.callback === nourish

        # Simulate & outcome
        sol_base = simulate(prob; rng=Random.Xoshiro(1))
        sol_nourish = simulate(p_nourish; rng=Random.Xoshiro(1))
        @test sol_base isa AeolisSolution
        @test sol_nourish isa AeolisSolution

        out_base = outcome(prob, sol_base)
        out_nourish = outcome(p_nourish, sol_nourish)
        @test out_base == outcome(sol_base)
        @test out_base isa NamedTuple
        @test all(isfinite, values(out_base))
        @test all(isfinite, values(out_nourish))
        @test out_nourish.mean_bed_elevation > out_base.mean_bed_elevation
        @test out_nourish.dune_volume > out_base.dune_volume
        @test out_nourish.net_volume_change ≈
              out_nourish.accretion_volume - out_nourish.erosion_volume
        @test out_base.mean_vegetation_cover == 0.0

        @test_throws ArgumentError apply_action(prob, :unknown_action)
    end

    @testset "marram traits flow into simulation" begin
        x = collect(0.0:5.0:50.0)
        zb = fill(2.0, length(x))
        veg = fill(0.5, length(x))
        pm = AeolisParameters(; xgrid_file=x, bed_file=zb, veg_file=veg,
                              wind_file=[0.0 8.0 270.0; 86400.0 8.0 270.0],
                              process_vegetation=true, veg_model=:marram, dt=3600.0,
                              tstop=7200.0, output_times=7200.0)
        prob_m = AeolisProblem(pm)
        prob_m2 = apply_action(prob_m, (marram_traits=(; N_max=600.0),))
        sol_m = simulate(prob_m2; rng=Random.Xoshiro(7))
        @test sol_m.model.veg.traits.N_max == 600.0
        out_m = outcome(prob_m2, sol_m)
        @test all(isfinite, values(out_m))
        @test out_m.mean_vegetation_cover > 0.0
        @test out_m.vegetated_area > 0.0
    end
end
