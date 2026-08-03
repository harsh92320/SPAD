classdef TriggerBackCalculate
    methods (Static)
        function run(sim, Vbr)
            alpha_opt = sim.materials("InGaAs").absorption_coefficient(1550e-9);
            vex_spatial = [1.0, 3.0, 5.0];

            for k = 1:length(vex_spatial)
                Vex = vex_spatial(k);
                try
                    [Pe, Ph, E] = sim.solve_trigger(Vbr + Vex);
                    Ptr = Pe + Ph - Pe .* Ph;
                    fprintf("  Spatial Vex=%.0fV: Pe_max=%.4f, Ph_max=%.4f, Ptr_max=%.4f\n", ...
                        Vex, max(Pe), max(Ph), max(Ptr));
                catch ME
                    fprintf("  Spatial Vex=%.0fV failed: %s\n", Vex, ME.message);
                end
            end

            vex_arr = linspace(-10, 10, 41);
            Ptr_mean = NaN(size(vex_arr));
            x = sim.grid.x;
            for j = 1:length(vex_arr)
                Vbias = Vbr + vex_arr(j);
                if Vbias <= 0, continue; end
                try
                    [Pe, Ph, E] = sim.solve_trigger(Vbias);
                    Ptr = Pe + Ph - Pe .* Ph;
                    mult_mask = (abs(E) > studies.Config.FIELD_THRESHOLD) & (x < studies.Config.X_MULT_MAX);
                    if any(mult_mask)
                        w = alpha_opt * exp(-alpha_opt * x(mult_mask));
                        w_sum = sum(w);
                        Ptr_mean(j) = sum(Ptr(mult_mask) .* w) / w_sum;
                    end
                catch
                end
            end
            fprintf("  Ptr_mean range: %.4f – %.4f\n", ...
                min(Ptr_mean, [], "omitnan"), max(Ptr_mean, [], "omitnan"));
        end
    end
end
