classdef OptimizationStudies
    methods (Static)
        function result = run_optimize_device(sim, Vbr, opts)
            arguments
                sim (1,1) simulator.SPADSimulator
                Vbr (1,1) double
                opts.layer_indices (:,1) double = []
                opts.bounds_cm3 (1,2) double = [1e16, 1e18]
                opts.n_particles (1,1) double = 8
                opts.max_iter (1,1) double = 20
                opts.BV_target (1,1) double = NaN
            end

            if isnan(opts.BV_target)
                opts.BV_target = Vbr;
            end

            layer_indices = opts.layer_indices;
            if isempty(layer_indices)
                layer_indices = [];
                for i = 1:length(sim.device.layers)
                    lyr = sim.device.layers{i};
                    if lyr.material == "InP" && lyr.doping_type == "donor" && lyr.doping_A > 1e16
                        layer_indices(end+1) = i;
                    elseif lyr.material == "InGaAs"
                        layer_indices(end+1) = i;
                    end
                end
            end

            if isempty(layer_indices)
                fprintf("No optimizable layers found\n");
                result = struct("best_doping", struct(), "best_Vbr", Vbr, "history", []);
                return;
            end

            n_dims = length(layer_indices);
            bounds = repmat(opts.bounds_cm3, n_dims, 1);

            cost_fn = optimization.CostFunction("BV_target", opts.BV_target);
            pso = optimization.PSOOptimizer(n_dims, n_dims, bounds, ...
                "n_particles", opts.n_particles, "max_iter", opts.max_iter);
            [g_best, g_best_val, history] = pso.optimize(@(x) cost_fn.evaluate(sim, x, layer_indices));

            best_doping = struct();
            for d = 1:length(layer_indices)
                key = sprintf("idx%d", layer_indices(d));
                best_doping.(key) = g_best(d);
            end

            fprintf("  Optimization complete: J=%.4e\n", g_best_val);
            for d = 1:length(layer_indices)
                fprintf("    Layer %d (%s): %.2e cm^{-3}\n", ...
                    layer_indices(d), sim.device.layers{layer_indices(d)}.material, g_best(d));
            end

            result.best_doping = best_doping;
            result.best_Vbr = g_best_val;
            result.history = history;
            result.layer_indices = layer_indices;
        end
    end
end
