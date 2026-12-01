using DecisionAnalysis: DecisionAnalysis, CredalSet, DecisionProblem, GammaMaximin,
                        ImportanceSampling, MaxExpectedUtility, Maximin, MinimaxRegret,
                        OutcomeTable, SampleAverage, SampleBelief, ScenarioSet,
                        SummaryStatistics, VOIEstimate, action_labels, decide, evpi, evsi,
                        expected_utility_estimates, no_intervention, outcomes,
                        outcome_names, payoff_table, robust_evpi, run_counts,
                        simulate_study, study_loglikelihood, study_posterior

@testset "DecisionAnalysis extension" begin
    x = collect(0.0:10.0:100.0)
    zb = collect(range(0.0, 4.0; length=length(x)))
    p = AeolisParameters(; xgrid_file=x, bed_file=zb,
                         wind_file=[0.0 10.0 270.0; 7200.0 10.0 270.0],
                         dt=600.0, tstop=3600.0, output_times=3600.0)
    prob = AeolisProblem(p)

    @testset "Coastal management actions (nourishment, fences, vegetation, composite)" begin
        bn = BeachNourishment(; thickness=0.4, x_range=(20.0, 60.0), time=1200.0,
                              unit_cost=0.05, fixed_cost=20.0)
        mp_bn = DecisionAnalysis.apply_action(prob, bn)
        @test mp_bn isa ManagedAeolisProblem
        @test mp_bn.management_cost > 20.0
        sol_base = DecisionAnalysis.simulate(prob; rng=Random.Xoshiro(1))
        sol_bn = DecisionAnalysis.simulate(mp_bn; rng=Random.Xoshiro(1))
        o_base = DecisionAnalysis.outcome(prob, sol_base)
        o_bn = DecisionAnalysis.outcome(mp_bn, sol_bn)
        @test o_bn.dune_volume > o_base.dune_volume
        @test o_bn.management_cost == mp_bn.management_cost
        @test o_base.management_cost == 0.0

        # Sand fence action enables process_fences and sets fence_file
        sf = SandFenceAction(; height=1.0, x_positions=[50.0], unit_cost=5.0,
                             fixed_cost=10.0)
        mp_sf = DecisionAnalysis.apply_action(prob, sf)
        @test mp_sf.prob.p.process_fences
        @test maximum(mp_sf.prob.p.fence_file) == 1.0
        sol_sf = DecisionAnalysis.simulate(mp_sf; rng=Random.Xoshiro(1))
        o_sf = DecisionAnalysis.outcome(mp_sf, sol_sf)
        @test all(isfinite, values(o_sf))
        @test o_sf.management_cost == 15.0

        # Marram vegetation planting enables process_vegetation with marram traits
        vp = VegetationPlanting(; cover=0.6, x_range=(50.0, 100.0), veg_model=:marram,
                                traits=marram_traits(p), unit_cost=0.02, fixed_cost=12.0)
        mp_vp = DecisionAnalysis.apply_action(prob, vp)
        @test mp_vp.prob.p.process_vegetation
        @test mp_vp.prob.p.veg_model == :marram
        sol_vp = DecisionAnalysis.simulate(mp_vp; rng=Random.Xoshiro(1))
        o_vp = DecisionAnalysis.outcome(mp_vp, sol_vp)
        @test o_vp.vegetated_area > 0.0
        @test o_vp.mean_vegetation_cover > 0.0

        # Composite coastal portfolio combines actions and sums costs
        combo = CoastalManagementAction(:integrated, [bn, vp]; fixed_cost=5.0)
        mp_combo = DecisionAnalysis.apply_action(prob, combo)
        @test mp_combo.management_cost ≈ mp_bn.management_cost + mp_vp.management_cost + 5.0

        @test_throws ArgumentError BeachNourishment(; thickness=-0.1)
        @test_throws ArgumentError SandFenceAction(; height=2.5)
        @test_throws ArgumentError VegetationPlanting(; cover=0.0)
        @test_throws ArgumentError VegetationPlanting(; cover=0.5, veg_model=:unknown)
    end

    @testset "DecisionAnalysis.outcomes, CRN, expected utility, EVPI, and robust rules" begin
        # Stochastic vegetation germination ensures CRN alignment across actions & replicates
        day = 86400.0
        p_stoch = AeolisParameters(; xgrid_file=x, bed_file=zb,
                                   veg_file=zeros(length(x)),
                                   wind_file=[0.0 10.0 270.0; 100*day 10.0 270.0],
                                   process_vegetation=true, veg_model=:legacy,
                                   germinate=0.85, V_ver=1.5, hveg_max=1.0,
                                   veg_min_elevation=0.0,
                                   dt=30 * day, tstop=90 * day, output_times=90 * day)
        prob_s = AeolisProblem(p_stoch)

        actions = [:bau => no_intervention,
                   :nourish => BeachNourishment(; thickness=0.35, x_range=(30.0, 80.0),
                                                time=30 * day, unit_cost=0.8,
                                                fixed_cost=150.0,
                                                name=:nourish),
                   :plant => VegetationPlanting(; cover=0.5, x_range=(50.0, 100.0),
                                                unit_cost=0.1, fixed_cost=100.0,
                                                name=:plant),
                   :fence => SandFenceAction(; height=0.8, x_positions=[60.0],
                                             unit_cost=40.0, fixed_cost=80.0, name=:fence)]

        draws = (wind_speed=[7.0, 10.0, 13.0, 16.0, 19.0],
                 grain_size=[0.00020, 0.00025, 0.00030, 0.00035, 0.00040])

        tbl1 = outcomes(prob_s, actions, draws; replicates=3, seed=2026, on_error=:throw)
        tbl2 = outcomes(prob_s, actions, draws; replicates=3, seed=2026, on_error=:throw)
        tbl3 = outcomes(prob_s, actions, draws; replicates=3, seed=2027, on_error=:throw)
        @test tbl1 isa OutcomeTable
        @test run_counts(tbl1) == (runs=60, ok=60, failed=0, absent=0)
        @test action_labels(tbl1) == [:bau, :nourish, :plant, :fence]
        @test tbl1.values == tbl2.values   # deterministic CRN reproducibility
        @test tbl1.values != tbl3.values   # genuinely stochastic across seeds

        u = aeolis_utility(; metric=:dune_volume, benefit_weight=1.0, erosion_penalty=2.0,
                           vegetation_weight=0.5, cost_weight=1.0)
        pt = payoff_table(tbl1, u)
        dp = DecisionProblem(pt, SampleBelief(tbl1); baseline=:bau)
        @test dp isa DecisionProblem

        eu_res = decide(dp, MaxExpectedUtility())
        @test !isempty(eu_res.chosen)
        @test all(isfinite, eu_res.scores)
        eu_est = expected_utility_estimates(dp)
        @test length(eu_est) == 4
        @test [e.value for e in eu_est] ≈ eu_res.scores rtol = 1e-12

        v_evpi = evpi(dp)
        @test isfinite(v_evpi) && v_evpi >= 0.0
        v_evpi_sa = evpi(dp, SampleAverage())
        @test v_evpi_sa isa VOIEstimate
        @test v_evpi_sa.value ≈ v_evpi atol = 1e-10

        # Robust rules: Maximin, MinimaxRegret, GammaMaximin over CredalSet
        st = DecisionAnalysis.state_labels(tbl1)
        dp_scen = DecisionProblem(pt, ScenarioSet(st); baseline=:bau)
        mm = decide(dp_scen, Maximin())
        mr = decide(dp_scen, MinimaxRegret())
        @test !isempty(mm.chosen)
        @test !isempty(mr.chosen)
        @test all(isfinite, mr.scores)

        cred = CredalSet(st, [[0.5, 0.2, 0.1, 0.1, 0.1], [0.1, 0.1, 0.1, 0.2, 0.5]])
        dp_cred = DecisionProblem(pt, cred; baseline=:bau)
        gm = decide(dp_cred, GammaMaximin())
        @test !isempty(gm.chosen)
        @test isfinite(robust_evpi(dp_cred).lower)

        # Convenience builder matches direct pipeline
        dp_conv = aeolis_decision_problem(prob_s, actions, draws; utility=u, replicates=3,
                                          seed=2026, baseline=:bau)
        @test dp_conv.payoff.Q ≈ dp.payoff.Q atol = 1e-12
    end

    @testset "aeolis_monitoring_study EVSI" begin
        n_draws = 16
        draws = (wind_speed=collect(range(7.0, 20.0; length=n_draws)),
                 grain_size=collect(range(0.00018, 0.00042; length=n_draws)))
        actions = [:bau => no_intervention,
                   :nourish => BeachNourishment(; thickness=0.3, x_range=(20.0, 80.0),
                                                time=1200.0, unit_cost=1.2,
                                                fixed_cost=200.0,
                                                name=:nourish)]
        dp = aeolis_decision_problem(prob, actions, draws; metric=:dune_volume,
                                     erosion_penalty=3.0, cost_weight=1.0, seed=19,
                                     baseline=:bau)
        study = aeolis_monitoring_study(prob; metric=:dune_volume, sd=50.0, n=4)
        θ1 = (; wind_speed=draws.wind_speed[4], grain_size=draws.grain_size[4])
        d1 = simulate_study(Random.Xoshiro(3), study, θ1)
        d2 = simulate_study(Random.Xoshiro(3), study, θ1)
        @test d1.xbar == d2.xbar
        ll = study_loglikelihood(study, d1, θ1)
        @test isfinite(ll) && ll <= 0.0

        ss = SummaryStatistics(dp, study; seed=23)
        e_ss = evsi(dp, ss)
        @test e_ss isa VOIEstimate
        @test isfinite(e_ss.value) && e_ss.value >= -1e-6

        is_s = ImportanceSampling(dp, study; seed=23, datasets=10)
        e_is = evsi(dp, is_s)
        @test e_is isa VOIEstimate
        @test isfinite(e_is.value) && e_is.value >= -1e-6

        @test_throws ArgumentError study_posterior(Random.Xoshiro(1), study, d1, (;))
    end
end
