classdef PunchBreakdownStudies
    methods (Static)
        function run_punch_breakdown_sweep(sim)
            fprintf("Punch-through / breakdown voltage sweeps\n");
            panels = {};

            panels{end+1} = studies.PunchBreakdownStudies.panel_absorption(sim);
            panels{end+1} = studies.PunchBreakdownStudies.panel_multiplication(sim);
            panels{end+1} = studies.PunchBreakdownStudies.panel_pdop(sim);
            panels{end+1} = studies.PunchBreakdownStudies.panel_charge(sim);
            panels{end+1} = studies.PunchBreakdownStudies.panel_muldop(sim);

            for i = 1:length(panels)
                p = panels{i};
                n_ok = sum(isfinite(p.V_pt) & isfinite(p.V_br));
                fprintf("  %s: %d/%d ok\n", p.label, n_ok, length(p.values));
            end
        end
    end

    methods (Static, Access = private)
        function r = panel_absorption(sim)
            idx = studies.Config.layer_index_by_material(sim.device.layers, "InGaAs");
            vals = linspace(1.0, 5.0, 9) * 1e-4;
            [V_pt, V_br] = studies.PunchBreakdownStudies.sweep_param(sim, vals, ...
                @(layers, v) studies.Config.mutate_thickness(layers, idx, v));
            r.values = vals * 1e4;
            r.V_pt = V_pt; r.V_br = V_br;
            r.xlabel = "Absorption thickness (um)";
            r.label = "(a) Absorption thickness";
        end

        function r = panel_multiplication(sim)
            idx = studies.Config.layer_index_by_material_and_doping( ...
                sim.device.layers, "InP", "donor", 0, 1e16);
            vals = linspace(0.2, 2.0, 10) * 1e-4;
            [V_pt, V_br] = studies.PunchBreakdownStudies.sweep_param(sim, vals, ...
                @(layers, v) studies.Config.mutate_thickness(layers, idx, v));
            r.values = vals * 1e4;
            r.V_pt = V_pt; r.V_br = V_br;
            r.xlabel = "Multiplication thickness (um)";
            r.label = "(b) Multiplication thickness";
        end

        function r = panel_pdop(sim)
            idx = studies.Config.layer_index_by_doping_type(sim.device.layers, "acceptor");
            vals = logspace(17, 19, 9);
            [V_pt, V_br] = studies.PunchBreakdownStudies.sweep_param(sim, vals, ...
                @(layers, v) studies.Config.mutate_doping(layers, idx, v));
            r.values = vals;
            r.V_pt = V_pt; r.V_br = V_br;
            r.xlabel = "P-InP doping (cm^{-3})";
            r.label = "(d) P-InP doping";
        end

        function r = panel_charge(sim)
            idx = studies.Config.layer_index_by_material_and_doping( ...
                sim.device.layers, "InP", "donor", 1e16, inf);
            charge_layer = sim.device.layers{idx};
            t_charge = charge_layer.thickness;
            sigma_vals = linspace(2.0, 3.5, 9) * 1e12;
            n_vals = sigma_vals / t_charge;
            [V_pt, V_br] = studies.PunchBreakdownStudies.sweep_param(sim, n_vals, ...
                @(layers, v) studies.Config.mutate_doping(layers, idx, v));
            r.values = sigma_vals;
            r.V_pt = V_pt; r.V_br = V_br;
            r.xlabel = "Sheet charge density (cm^{-2})";
            r.label = "(e) Surface charge density";
        end

        function r = panel_muldop(sim)
            idx = studies.Config.layer_index_by_material_and_doping( ...
                sim.device.layers, "InP", "donor", 0, 1e16);
            vals = logspace(14, 16, 9);
            [V_pt, V_br] = studies.PunchBreakdownStudies.sweep_param(sim, vals, ...
                @(layers, v) studies.Config.mutate_doping(layers, idx, v));
            r.values = vals;
            r.V_pt = V_pt; r.V_br = V_br;
            r.xlabel = "Mul. doping (cm^{-3})";
            r.label = "(f) Multiplication doping";
        end

        function [V_pt, V_br] = sweep_param(sim, param_values, mutate_fn)
            orig_layers = sim.device.layers;
            V_pt_list = NaN(size(param_values));
            V_br_list = NaN(size(param_values));
            for k = 1:length(param_values)
                try
                    layers = mutate_fn(orig_layers, param_values(k));
                    sim.set_layers(layers);
                    vpt = studies.PunchBreakdownStudies.find_punchthrough(sim);
                    vbr = sim.find_breakdown("V_start", 40, "V_max", 150, "V_step", 1.0);
                    V_pt_list(k) = vpt;
                    V_br_list(k) = vbr;
                catch
                end
            end
            sim.set_layers(orig_layers);
            V_pt = V_pt_list;
            V_br = V_br_list;
        end

        function Vpt = find_punchthrough(sim)
            x_target = 0.0;
            for i = 1:length(sim.device.layers)
                if sim.device.layers{i}.material == "InGaAs"
                    break;
                end
                x_target = x_target + sim.device.layers{i}.thickness;
            end
            for V = 0:1:150
                try
                    [~, xr, ~] = sim.depletion_width(V);
                    if xr >= x_target
                        Vpt = V; return;
                    end
                catch
                end
            end
            Vpt = 150;
        end
    end
end
