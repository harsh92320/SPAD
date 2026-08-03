classdef IvStudies
    methods (Static)
        function run_iv_characteristic(sim, Vbr)
            V_sweep = 0:1:(Vbr + 30);
            I_dark = []; I_light = [];
            for k = 1:length(V_sweep)
                V = V_sweep(k);
                try
                    [~, E, Pe, Ph, ~, xr] = sim.get_fields(V);
                    dc = sim.compute_dark_current(V, "E", E);
                    I_dark(end+1) = dc.I_dark;
                    if V >= Vbr
                        V_ex = V - Vbr;
                        I_dark(end) = dc.I_dark + V_ex / studies.Config.R_Q;
                    end
                catch
                    I_dark(end+1) = NaN;
                end
            end
            fprintf("I-V sweep: %d bias points, Vbr=%.1fV\n", length(V_sweep), Vbr);
        end
    end
end
