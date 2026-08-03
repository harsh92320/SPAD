classdef Builder
    methods (Static)
        function subs = build(device, grid, materials, T)
            arguments
                device (1,1) core.Device
                grid (1,1) core.Grid1D
                materials containers.Map
                T (1,1) double = 300.0
            end

            eps_grid = device.material.eps;

            poisson_solver = poisson.PoissonSolver(grid, T, device.doping, eps_grid, device.material.ni, ...
                "max_iter", 200);
            depletion = poisson.DepletionWidth(grid);
            poisson_service = poisson.PoissonService(poisson_solver, grid, depletion);

            mat_inp = [];
            if materials.isKey("InP")
                mat_inp = materials("InP");
            end
            if isempty(mat_inp)
                error("Builder:NoInP", "InP material data required for multiplication layer");
            end

            mat_ingaas = [];
            if materials.isKey("InGaAs")
                mat_ingaas = materials("InGaAs");
            end
            if isempty(mat_ingaas)
                error("Builder:NoInGaAs", "InGaAs material data required for absorption layer");
            end

            ionization = avalanche.VanOverstraetenDeManCoefficients(mat_inp, T);

            current = avalanche.CurrentDecomposition();
            current.add(avalanche.SRHCurrent(device.material.mat_name, ...
                materials=materials, T=T));
            current.add(avalanche.BTBTCurrent(mat_inp.Eg(), ...
                mat_inp.mc, mat_inp.mh, T=T));
            current.add(avalanche.TATCurrent(device.material.mat_name, ...
                materials, T=T, N_T=1e12));

            x_abs_start = 0.0; x_abs_stop = 0.0;
            x_start_acc = 0.0;
            for i = 1:length(device.layers)
                if device.layers(i).material == "InGaAs"
                    x_abs_start = x_start_acc;
                    x_abs_stop = x_start_acc + device.layers(i).thickness;
                    break;
                end
                x_start_acc = x_start_acc + device.layers(i).thickness;
            end

            pde_model = avalanche.PDEModel(grid=grid.x, x_abs_start=x_abs_start, x_abs_stop=x_abs_stop, materials=materials);

            continuum = transport.ContinuumSolver(grid, device.doping, device.material, "T", T);

            subs = struct();
            subs.poisson_service = poisson_service;
            subs.ionization = ionization;
            subs.current = current;
            subs.pde_model = pde_model;
            subs.continuum = continuum;
        end
    end
end
