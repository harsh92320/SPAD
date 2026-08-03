classdef SRHCurrent < avalanche.CurrentComponent
    properties
        mat_name_grid (:,1) string
        materials = []
        T (1,1) double = 300.0
        tau_n_absorber (1,1) double = 1e-6
        tau_p_absorber (1,1) double = 1e-6
        ni_absorber (1,1) double = 1e10
    end

    methods
        function obj = SRHCurrent(mat_name_grid, opts)
            arguments
                mat_name_grid (:,1) string
                opts.materials = []
                opts.T (1,1) double = 300.0
                opts.tau_n_absorber (1,1) double = 1e-6
                opts.tau_p_absorber (1,1) double = 1e-6
                opts.ni_absorber (1,1) double = 1e10
            end
            obj.mat_name_grid = mat_name_grid;
            obj.materials = opts.materials;
            obj.T = opts.T;
            obj.tau_n_absorber = opts.tau_n_absorber;
            obj.tau_p_absorber = opts.tau_p_absorber;
            obj.ni_absorber = opts.ni_absorber;
        end

        function J = compute(obj, x, F)
            arguments
                obj
                x  (:,1) double
                F  (:,1) double
            end
            mask = obj.mat_name_grid == "InGaAs";
            J = zeros(size(x));
            if ~any(mask)
                return;
            end

            if ~isempty(obj.materials)
                mat = obj.materials("InGaAs");
                tau_n = mat.tau_n;
                tau_p = mat.tau_p;
                dEc = mat.E_trap;
                Eg = mat.Eg(obj.T);
                Nc = mat.Nc(obj.T);
                Nv = mat.Nv(obj.T);
                ni = mat.ni(obj.T);

                kB_eV = core.Constants.KB / core.Constants.Q;
                n1 = Nc * exp(-dEc / (kB_eV * obj.T));
                p1 = Nv * exp(-(Eg - dEc) / (kB_eV * obj.T));
                G = ni^2 / (tau_p * n1 + tau_n * p1);
            else
                tau = (obj.tau_n_absorber + obj.tau_p_absorber) / 2.0;
                G = obj.ni_absorber / (2.0 * tau);
            end

            q_val = core.Constants.Q;
            J(mask) = q_val * G * double(F(mask) > 5e3);
        end

        function n = get_name(obj)
            n = "SRH";
        end
    end
end
