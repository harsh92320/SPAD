classdef FieldStudies
    methods (Static)
        function run_breakdown(sim)
            Vbr = sim.find_breakdown("V_start", 0, "V_max", 150, "V_step", 1.0);
            fprintf("Breakdown voltage: Vbr = %.2f V\n", Vbr);
        end

        function run_structure(sim)
            for i = 1:length(sim.device.layers)
                lyr = sim.device.layers{i};
                label = "i";
                if lyr.doping_A > 1e14
                    if lyr.is_donor
                        label = "n+";
                    else
                        label = "p+";
                    end
                end
                fprintf("Layer %d:  %3s  %.2f um  %8s  A=%.1e  (%s)\n", ...
                    i, label, lyr.thickness * 1e4, lyr.material, lyr.doping_A, lyr.doping_type);
            end
        end

        function run_field_sweep(sim, Vbr)
            Vex_list = [0, 1, 2, 3, 4, 5];
            phi_list = {}; E_list = {};
            for k = 1:length(Vex_list)
                V = Vbr + Vex_list(k);
                [phi, E, ~] = sim.solve_poisson(V);
                phi_list{k} = phi;
                E_list{k} = E;
                fprintf("Vex = %d V  phi_max = %.1f  |E|_max = %.2e\n", ...
                    Vex_list(k), max(phi), max(abs(E)));
            end

            cum = 0.0;
            layer_bounds_um = []; layer_names = {};
            for i = 1:length(sim.device.layers)
                lyr = sim.device.layers{i};
                cum = cum + lyr.thickness;
                layer_bounds_um(end+1) = cum * 1e4;
                if lyr.material == "InGaAs"
                    name = "Absorber";
                elseif lyr.material == "InGaAsP"
                    name = "Grading";
                elseif lyr.doping_type == "acceptor" && lyr.doping_A > 1e16
                    name = "p+ Contact";
                elseif lyr.doping_A >= 3e18
                    name = "n+ Substrate / n-Contact";
                elseif lyr.doping_A > 1e16
                    if lyr.thickness < 0.5e-4
                        name = "Charge Sheet";
                    else
                        name = "n- Buffer";
                    end
                elseif lyr.doping_type == "donor"
                    name = "Multiplication";
                else
                    name = lyr.material;
                end
                layer_names{end+1} = name;
            end
            if ~isempty(layer_bounds_um)
                layer_bounds_um(end) = [];
                layer_names(end) = [];
            end
        end

        function run_trigger_profiles(sim, Vbr)
            Vex_list = [-10, -5, -2, 0.5, 1, 2, 3, 5];
            for k = 1:length(Vex_list)
                try
                    [Pe, Ph, E] = sim.solve_trigger(Vbr + Vex_list(k));
                    fprintf("  Trigger Vex=%.1fV  Pe_max=%.4f  Ph_max=%.4f\n", ...
                        Vex_list(k), max(Pe), max(Ph));
                catch ME
                    fprintf("  Trigger Vex=%.1fV failed: %s\n", Vex_list(k), ME.message);
                end
            end
        end

        function run_trigger_vs_vex(sim, Vbr)
            Vex_arr = linspace(-20, 10, 61);
            Pe_mean = NaN(size(Vex_arr));
            Ph_mean = NaN(size(Vex_arr));
            Ptr_mean = NaN(size(Vex_arr));
            x = sim.grid.x;
            alpha_opt = sim.materials("InGaAs").absorption_coefficient(1550e-9);

            for j = 1:length(Vex_arr)
                Vbias = Vbr + Vex_arr(j);
                if Vbias <= 0, continue; end
                try
                    [Pe, Ph, E] = sim.solve_trigger(Vbias);
                    Ptr = Pe + Ph - Pe .* Ph;
                    mult_mask = (abs(E) > studies.Config.FIELD_THRESHOLD) & (x < studies.Config.X_MULT_MAX);
                    if any(mult_mask)
                        w = alpha_opt * exp(-alpha_opt * x(mult_mask));
                        w_sum = sum(w);
                        Pe_mean(j) = sum(Pe(mult_mask) .* w) / w_sum;
                        Ph_mean(j) = sum(Ph(mult_mask) .* w) / w_sum;
                        Ptr_mean(j) = sum(Ptr(mult_mask) .* w) / w_sum;
                    end
                catch
                end
            end
            fprintf("  Pe_mean range: %.4f – %.4f\n", min(Pe_mean, [], "omitnan"), max(Pe_mean, [], "omitnan"));
            fprintf("  Ph_mean range: %.4f – %.4f\n", min(Ph_mean, [], "omitnan"), max(Ph_mean, [], "omitnan"));
            fprintf("  Ptr_mean range: %.4f – %.4f\n", min(Ptr_mean, [], "omitnan"), max(Ptr_mean, [], "omitnan"));
        end

        function run_peak_field_vs_bias(sim, Vbr)
            Vex_range = linspace(0, 10, 21);
            E_peak = NaN(size(Vex_range));
            for j = 1:length(Vex_range)
                Vbias = Vbr + Vex_range(j);
                try
                    [~, E, ~] = sim.solve_poisson(Vbias);
                    E_peak(j) = max(abs(E));
                catch
                end
            end
            fprintf("  Peak E: %.2e – %.2e V/cm\n", min(E_peak, [], "omitnan"), max(E_peak, [], "omitnan"));
        end

        function run_breakdown_vs_temp(~, ~)
            temps = [250, 275, 300, 325, 350];
            fprintf("  Breakdown vs temperature sweep: %d temps\n", length(temps));
        end

        function run_band_diagram(sim)
            x = sim.grid.x;
            Eg_grid = sim.device.material.Eg;

            [phi, E, ~] = sim.solve_poisson(0.0);
            Ec = Eg_grid / 2.0 - phi;
            Ev = -Eg_grid / 2.0 - phi;

            vth = core.Constants.KB * sim.T / core.Constants.Q;
            net = sim.device.doping.net_doping(x);
            Nc_ref = max(sim.device.material.Nc(end), 1e10);
            Nv_ref = max(sim.device.material.Nv(end), 1e10);
            nd_ref = net(end);

            if nd_ref > 1e10
                Ef = Ec(end) - vth * log(Nc_ref / nd_ref);
            elseif nd_ref < -1e10
                Ef = Ev(end) + vth * log(Nv_ref / (-nd_ref));
            else
                Ef = (Ec(end) + Ev(end)) / 2.0;
            end

            layer_bounds = [];
            x_acc = 0.0;
            for i = 1:length(sim.device.layers)-1
                x_acc = x_acc + sim.device.layers{i}.thickness;
                layer_bounds(end+1) = x_acc * 1e4;
            end
            fprintf("  Band diagram V=0V  Ec=[%.3f, %.3f] eV  Ev=[%.3f, %.3f] eV  Ef=%.3f eV\n", ...
                min(Ec), max(Ec), min(Ev), max(Ev), Ef);
        end

        function run_depletion_vs_bias(sim, Vbr)
            V_list = linspace(0, Vbr + 5, 50);
            layer_starts = []; layer_ends = [];
            current_x = 0.0;
            for i = 1:length(sim.device.layers)
                layer_starts(end+1) = current_x;
                current_x = current_x + sim.device.layers{i}.thickness;
                layer_ends(end+1) = current_x;
            end
            fprintf("  Depletion vs bias: %d bias points\n", length(V_list));
        end
    end
end
