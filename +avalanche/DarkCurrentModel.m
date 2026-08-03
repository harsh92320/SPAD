classdef DarkCurrentModel < handle
    properties
        T (1,1) double
        grid_x (:,1) double
        N_T (1,1) double
        mat_name_grid (:,1) string
        ni_absorber (1,1) double
        tau_n_absorber (1,1) double
        tau_p_absorber (1,1) double
        Eg_mulp (1,1) double
        mc_mulp (1,1) double
        mh_mulp (1,1) double
    end

    properties (Access = private)
        current
    end

    methods
        function obj = DarkCurrentModel(T, grid_x, N_T, mat_name_grid, ...
                ni_absorber, tau_n_absorber, tau_p_absorber, Eg_mulp, mc_mulp, mh_mulp)
            obj.T = T;
            obj.grid_x = grid_x;
            obj.N_T = N_T;
            obj.mat_name_grid = mat_name_grid;
            obj.ni_absorber = ni_absorber;
            obj.tau_n_absorber = tau_n_absorber;
            obj.tau_p_absorber = tau_p_absorber;
            obj.Eg_mulp = Eg_mulp;
            obj.mc_mulp = mc_mulp;
            obj.mh_mulp = mh_mulp;

            obj.current = avalanche.CompositeCurrent();
            obj.current.add(avalanche.SRHCurrent(mat_name_grid, ...
                tau_n_absorber=tau_n_absorber, tau_p_absorber=tau_p_absorber, ...
                ni_absorber=ni_absorber));
            obj.current.add(avalanche.BTBTCurrent(Eg_mulp, mc_mulp, mh_mulp, ...
                T=T, N_T=N_T));
        end

        function J = total_dark_current_density(obj, x, F)
            J = obj.current.compute(x, F);
        end

        function G = generation_rate(obj, x, F)
            J = obj.total_dark_current_density(x, F);
            G = J / core.Constants.Q;
        end

        function dcr = compute_dcr(obj, x, F, Pe, opts)
            arguments
                obj
                x  (:,1) double
                F  (:,1) double
                Pe (:,1) double
                opts.detector_area (1,1) double = 1e-6
            end
            G = obj.generation_rate(x, F);
            dcr = trapz(x, G .* Pe) * opts.detector_area;
        end
    end
end
