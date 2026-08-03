classdef TrapDensityStudies
    methods (Static)
        function run_trap_density_iv(sim, Vbr)
            nt_values = [0.0, 1e15, 5e15, 1e16];
            V_sweep = 0:1:(Vbr + 35);
            for nk = 1:length(nt_values)
                nt = nt_values(nk);
                sim.set_nt(nt);
                n_ok = 0;
                for kV = 1:length(V_sweep)
                    V = V_sweep(kV);
                    try
                        [~, E, ~, ~, ~, ~] = sim.get_fields(V);
                        n_ok = n_ok + 1;
                    catch
                    end
                end
                fprintf("  Trap density N_T=%.0e: %d/%d bias points ok\n", nt, n_ok, length(V_sweep));
            end
        end
    end
end
