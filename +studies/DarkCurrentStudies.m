classdef DarkCurrentStudies
    methods (Static)
        function run_dark_current_sweep(sim, Vbr)
            Vex_range = linspace(0, 10, 11);
            I_dark = []; dcr = [];
            for k = 1:length(Vex_range)
                Vex = Vex_range(k);
                try
                    Vb = Vbr + Vex;
                    [~, E, ~, ~, ~, ~] = sim.get_fields(Vb);
                    dc = sim.compute_dark_current(Vb, "E", E);
                    I_primary = dc.I_dark / max(dc.M, 1);
                    P_trig = studies.Config.absorption_weighted_trigger(sim, E);
                    dcr_val = abs(I_primary / studies.Config.Q_E) * P_trig;
                    I_dark(end+1) = dc.I_dark;
                    dcr(end+1) = dcr_val;
                catch
                    I_dark(end+1) = NaN;
                    dcr(end+1) = NaN;
                end
            end
            fprintf("I_dark: %.2e – %.2e A\n", min(I_dark, [], "omitnan"), max(I_dark, [], "omitnan"));
            fprintf("DCR:    %.2e – %.2e cps\n", min(dcr, [], "omitnan"), max(dcr, [], "omitnan"));
        end

        function run_dark_current_components(sim, Vbr)
            Vex_range = linspace(0, 10, 11);
            I_srh = []; I_btbt = []; I_tat = [];
            for k = 1:length(Vex_range)
                Vb = Vbr + Vex_range(k);
                if Vb <= 0
                    I_srh(end+1) = NaN; I_btbt(end+1) = NaN; I_tat(end+1) = NaN;
                    continue;
                end
                try
                    [~, E, ~, ~, ~, ~] = sim.get_fields(Vb);
                    x = sim.grid.x;
                    F = abs(E);
                    J_srh = sim.current.compute_component(1, x, F);
                    J_btbt = sim.current.compute_component(2, x, F);
                    J_tat = sim.current.compute_component(3, x, F);
                    I_srh(end+1) = trapz(x, J_srh) * sim.detector_area;
                    I_btbt(end+1) = trapz(x, J_btbt) * sim.detector_area;
                    I_tat(end+1) = trapz(x, J_tat) * sim.detector_area;
                catch
                    I_srh(end+1) = NaN; I_btbt(end+1) = NaN; I_tat(end+1) = NaN;
                end
            end
            fprintf("Dark current components sweep: %d Vex points\n", length(Vex_range));
        end

        function run_dcr_pde_vs_vex(sim, Vbr)
            vex_pts = linspace(0, 10, 21);
            dcr_arr = NaN(size(vex_pts));
            wl = 1550e-9;
            for j = 1:length(vex_pts)
                Vbias = Vbr + vex_pts(j);
                if Vbias <= 0, continue; end
                try
                    [~, E, Pe, Ph, ~, xr] = sim.get_fields(Vbias);
                    dc = sim.compute_dark_current(Vbias, "E", E);
                    I_primary = dc.I_dark / max(dc.M, 1);
                    P_trig = studies.Config.absorption_weighted_trigger(sim, E);
                    dcr_arr(j) = abs(I_primary / studies.Config.Q_E) * P_trig;
                catch
                end
            end
            fprintf("DCR range: %.2e – %.2e cps\n", min(dcr_arr, [], "omitnan"), max(dcr_arr, [], "omitnan"));
        end
    end
end
