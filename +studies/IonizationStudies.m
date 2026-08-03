classdef IonizationStudies
    methods (Static)
        function run_ionization_vs_field(sim)
            E_arr = logspace(5, 7, 200);
            ion = sim.ionization;
            alpha_raw = ion.alpha_n(E_arr);
            beta_raw = ion.alpha_p(E_arr);
            alpha_eff = ion.effective_alpha_n(E_arr, "Eg", studies.Config.EG_INP);
            beta_eff = ion.effective_alpha_p(E_arr, "Eg", studies.Config.EG_INP);

            mat_inp = [];
            if sim.materials.isKey("InP")
                mat_inp = sim.materials("InP");
            end
            vodm = avalanche.VanOverstraetenDeManCoefficients(mat_inp, "T", sim.T);
            alpha_vodm = vodm.alpha_n(E_arr);
            beta_vodm = vodm.alpha_p(E_arr);

            fprintf("  OC alpha_max=%.2e cm^-1  OC beta_max=%.2e cm^-1\n", ...
                max(alpha_raw), max(beta_raw));
            fprintf("  VODM alpha_max=%.2e cm^-1  VODM beta_max=%.2e cm^-1\n", ...
                max(alpha_vodm), max(beta_vodm));
        end

        function run_multiplication_vs_vex(sim, Vbr)
            delta_range = linspace(0.2, 8, 30);
            Vex_arr = -delta_range;
            M_vals = NaN(size(delta_range));
            for k = 1:length(delta_range)
                Vb = Vbr - delta_range(k);
                try
                    [~, ~, Pe, Ph, ~, ~] = sim.get_fields(Vb);
                    M = sim.compute_multiplication( ...);
                    % compute from E
                    fprintf("  Vbr-%.1fV: M=%.1f (placeholder)\n", delta_range(k), M);
                catch
                end
            end
        end
    end
end
