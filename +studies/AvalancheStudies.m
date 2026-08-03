classdef AvalancheStudies
    methods (Static)
        function run_afterpulsing()
            ap = avalanche.AfterpulsingModel();
            holdoff_pts = logspace(-9, -4, 100);
            P_ap = zeros(size(holdoff_pts));
            for k = 1:length(holdoff_pts)
                P_ap(k) = ap.compute(holdoff_pts(k));
            end
            P_1us = ap.compute(1e-6);
            fprintf("  Afterpulsing: P_ap(1us)=%.1f%%\n", P_1us * 100);
        end

        function run_excess_noise()
            en = avalanche.ExcessNoiseModel();
            M_vals = linspace(2, 20, 20);
            F_vals = zeros(size(M_vals));
            for k = 1:length(M_vals)
                F_vals(k) = en.compute(M_vals(k));
            end
            fprintf("  Excess noise: M_max=%.1f  F_max=%.2f  k_eff=%.3f\n", ...
                max(M_vals), max(F_vals), en.k);
        end

        function run_jitter()
            jm = transport.JitterModel();
            sigma = jm.compute(1310e-9);
            fprintf("  Jitter: sigma=%.1f ps\n", sigma * 1e12);
        end

        function run_breakdown_prob_vs_vex(sim, Vbr)
            Vex_arr = linspace(-10, 10, 41);
            BrP = NaN(size(Vex_arr));
            for j = 1:length(Vex_arr)
                Vbias = Vbr + Vex_arr(j);
                if Vbias <= 0, continue; end
                try
                    [~, E, ~, ~, ~, ~] = sim.get_fields(Vbias);
                    BrP(j) = studies.Config.absorption_weighted_trigger(sim, E);
                catch
                end
            end
            valid = isfinite(BrP);
            if any(valid)
                fprintf("  Breakdown prob range: %.4f – %.4f\n", ...
                    min(BrP(valid)), max(BrP(valid)));
            end
        end

        function run_current_pulse(sim, Vbr)
            Vex = 3.0;
            try
                loop = sim.build_self_consistent(Vbr + Vex, "Rq", 1e5, "Cspad", 1e-15, "Vbr", Vbr);
                [xl, xr, ~] = sim.depletion_width(Vbr + Vex);
                x_inject = (xl + xr) / 2.0;
                loop.inject_carrier(x_inject, "electron");
                history = loop.run(2000);
                fprintf("  Current pulse: simulation ran %d steps\n", length(history));
            catch ME
                fprintf("  Current pulse failed: %s\n", ME.message);
            end
        end

        function run_quenching_waveform(sim, Vbr)
            Vex = 3.0;
            try
                loop = sim.build_self_consistent(Vbr + Vex, "Rq", 1e5, "Cspad", 1e-15, "Vbr", Vbr);
                [xl, xr, ~] = sim.depletion_width(Vbr + Vex);
                x_inject = (xl + xr) / 2.0;
                loop.inject_carrier(x_inject, "electron");
                history = loop.run(3000);
                fprintf("  Quenching: simulation ran %d steps\n", length(history));
            catch ME
                fprintf("  Quenching waveform failed: %s\n", ME.message);
            end
        end
    end
end
