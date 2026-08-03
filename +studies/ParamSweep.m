classdef ParamSweep
    methods (Static)
        function result = run_iv_sweep(sim, Vbr, opts)
            arguments
                sim (1,1) simulator.SPADSimulator
                Vbr (1,1) double
                opts.V_start (1,1) double = 0.0
                opts.V_stop (1,1) double = NaN
                opts.V_step (1,1) double = 1.0
            end
            if isnan(opts.V_stop)
                opts.V_stop = Vbr + 30.0;
            end
            V_range = opts.V_start:opts.V_step:opts.V_stop;
            I_dark = NaN(size(V_range));
            M_vals = NaN(size(V_range));
            for k = 1:length(V_range)
                V = V_range(k);
                try
                    dc = sim.compute_dark_current(V);
                    I_dark(k) = dc.I_dark;
                    if V >= Vbr
                        I_dark(k) = I_dark(k) + (V - Vbr) / studies.Config.R_Q;
                    end
                    M_vals(k) = dc.M;
                catch
                end
            end
            result.V = V_range;
            result.I_dark = I_dark;
            result.M = M_vals;
        end

        function result = sweep_absorption_thickness(sim)
            idx = studies.Config.layer_index_by_material(sim.device.layers, "InGaAs");
            if isempty(idx)
                fprintf("No InGaAs layer found\n");
                return;
            end
            widths = linspace(1.0, 5.0, 9) * 1e-4;
            Vbr_vals = NaN(size(widths));
            orig_layers = sim.device.layers;
            for k = 1:length(widths)
                try
                    layers = studies.Config.mutate_thickness(orig_layers, idx, widths(k));
                    sim.set_layers(layers);
                    Vbr = sim.find_breakdown("V_start", 40, "V_max", 150, "V_step", 1.0);
                    Vbr_vals(k) = Vbr;
                catch
                end
            end
            sim.set_layers(orig_layers);
            result.values = widths * 1e4;
            result.Vbr = Vbr_vals;
            fprintf("  Absorption thickness sweep: %d widths\n", length(widths));
        end

        function result = sweep_multiplication_thickness(sim)
            idx = studies.Config.layer_index_by_material_and_doping( ...
                sim.device.layers, "InP", "donor", 0, 1e16);
            if isempty(idx)
                fprintf("No intrinsic InP multiplication layer found\n");
                return;
            end
            widths = linspace(0.2, 2.0, 10) * 1e-4;
            Vbr_vals = NaN(size(widths));
            orig_layers = sim.device.layers;
            for k = 1:length(widths)
                try
                    layers = studies.Config.mutate_thickness(orig_layers, idx, widths(k));
                    sim.set_layers(layers);
                    Vbr = sim.find_breakdown("V_start", 40, "V_max", 150, "V_step", 0.1);
                    Vbr_vals(k) = Vbr;
                catch
                end
            end
            sim.set_layers(orig_layers);
            result.values = widths * 1e4;
            result.Vbr = Vbr_vals;
            fprintf("  Multiplication thickness sweep: %d widths\n", length(widths));
        end

        function result = sweep_charge_density(sim)
            idx = studies.Config.layer_index_by_material_and_doping( ...
                sim.device.layers, "InP", "donor", 1e16, inf);
            if isempty(idx)
                fprintf("No charge layer found\n");
                return;
            end
            densities = logspace(16, 18, 9);
            Vbr_vals = NaN(size(densities));
            orig_layers = sim.device.layers;
            for k = 1:length(densities)
                try
                    layers = studies.Config.mutate_doping(orig_layers, idx, densities(k));
                    sim.set_layers(layers);
                    Vbr = sim.find_breakdown("V_start", 40, "V_max", 150, "V_step", 1.0);
                    Vbr_vals(k) = Vbr;
                catch
                end
            end
            sim.set_layers(orig_layers);
            result.values = densities;
            result.Vbr = Vbr_vals;
            fprintf("  Charge density sweep: %d densities\n", length(densities));
        end
    end
end
