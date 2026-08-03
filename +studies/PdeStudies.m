classdef PdeStudies
    methods (Static)
        function run_pde_spectrum(sim, Vbr)
            pde_wavelengths = linspace(900, 1700, 41) * 1e-9;
            vex_list = [-15, -10, -5, -3, -1, 1, 3, 5];
            for k = 1:length(vex_list)
                Vex = vex_list(k);
                try
                    [~, E, Pe, Ph, ~, xr] = sim.get_fields(Vbr + Vex);
                    pde_vals = simulator.PhotocurrentHelper.compute_pde_spectrum( ...
                        sim.grid.x, sim.grid.dx, sim.device.layers, sim.pde_model, ...
                        pde_wavelengths, Vex, xr, Pe, Ph, "InGaAs");
                    idx = find(abs(pde_wavelengths - 1550e-9) < 1e-10, 1);
                    if ~isempty(idx)
                        fprintf("  Vex = %.0f V: PDE(1550nm) = %.4f%%\n", Vex, pde_vals(idx) * 100);
                    end
                catch ME
                    fprintf("  Vex = %.0f V: %s\n", Vex, ME.message);
                end
            end
        end

        function run_absorption_profile(sim)
            x_abs = linspace(0, 1e-4, 200);
            wavelengths_nm = [905, 1310, 1550, 1610];
            mat = [];
            if sim.materials.isKey("InGaAs")
                mat = sim.materials("InGaAs");
            end
            fallbacks = containers.Map({905, 1310, 1550, 1610}, ...
                {1.5e4, 1.0e4, 7.0e3, 5.0e3});
            fprintf("  Absorption profiles: %d wavelengths\n", length(wavelengths_nm));
        end
    end
end
