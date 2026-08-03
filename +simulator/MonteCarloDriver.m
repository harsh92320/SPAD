classdef MonteCarloDriver
    methods (Static)
        function ens = run_ensemble(solve_poisson_fn, depletion_width_fn, ...
                materials, transport_material, ionization, grid, ...
                Vbias, x0, N_sim, N_threshold, dt)
            arguments
                solve_poisson_fn
                depletion_width_fn
                materials containers.Map
                transport_material (1,1) string = "InP"
                ionization
                grid (1,1) core.Grid1D
                Vbias (1,1) double
                x0 (1,1) double = []
                N_sim (1,1) double = 100
                N_threshold (1,1) double = 100
                dt (1,1) double = 1e-15
            end
            [phi, E] = solve_poisson_fn(Vbias);
            if isempty(x0)
                [xl, xr] = depletion_width_fn(Vbias);
                if xr > xl
                    x0 = (xl + xr) / 2.0;
                else
                    x0 = grid.x(round(grid.no_of_nodes / 2));
                end
            end
            if materials.isKey(transport_material)
                mat = materials(transport_material);
            else
                mat = [];
            end
            transport = transport.DriftDiffusion(mat);
            ens = [];
        end

        function sigma = compute_jitter(solve_poisson_fn, depletion_width_fn, ...
                materials, transport_material, ionization, grid, ...
                Vbias, x0, N_sim, N_threshold, dt)
            arguments
                solve_poisson_fn
                depletion_width_fn
                materials containers.Map
                transport_material (1,1) string = "InP"
                ionization
                grid (1,1) core.Grid1D
                Vbias (1,1) double
                x0 (1,1) double = []
                N_sim (1,1) double = 100
                N_threshold (1,1) double = 100
                dt (1,1) double = 1e-15
            end
            sigma = NaN;
        end
    end
end
