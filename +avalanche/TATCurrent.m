classdef TATCurrent < avalanche.CurrentComponent
    properties
        mat_name_grid (:,1) string
        materials containers.Map
        T (1,1) double = 300.0
        a_frac (1,1) double = 0.75
        N_T (1,1) double = 1e12
    end

    methods
        function obj = TATCurrent(mat_name_grid, materials, opts)
            arguments
                mat_name_grid (:,1) string
                materials containers.Map
                opts.T (1,1) double = 300.0
                opts.a_frac (1,1) double = 0.75
                opts.N_T (1,1) double = 1e12
            end
            obj.mat_name_grid = mat_name_grid;
            obj.materials = materials;
            obj.T = opts.T;
            obj.a_frac = opts.a_frac;
            obj.N_T = opts.N_T;
        end

        function J = compute(obj, x, F)
            arguments
                obj
                x  (:,1) double
                F  (:,1) double
            end
            q_val = core.Constants.Q;
            J = zeros(size(x));
            N_T_ref = 1e12;
            nt_scale = obj.N_T / N_T_ref;

            kB_eV = core.Constants.KB / core.Constants.Q;

            mat_names = keys(obj.materials);
            for i = 1:length(mat_names)
                mat_name = mat_names{i};
                mat = obj.materials(mat_name);
                mask = obj.mat_name_grid == mat_name;
                if ~any(mask)
                    continue;
                end

                ni = mat.ni(obj.T);
                tau_n = mat.tau_n;
                tau_p = mat.tau_p;
                Eg = mat.Eg(obj.T);
                Nc = mat.Nc(obj.T);
                Nv = mat.Nv(obj.T);
                mc = mat.mc;
                mh = mat.mh;
                dEc = mat.E_trap;

                n1 = Nc * exp(-dEc / (kB_eV * obj.T));
                p1 = Nv * exp(-(Eg - dEc) / (kB_eV * obj.T));
                G_SRH = ni^2 / (tau_p * n1 + tau_n * p1);

                gamma_e = avalanche.TunnelingModel.hurkx_gamma(F(mask), mc, dEc, obj.T);
                gamma_h = avalanche.TunnelingModel.hurkx_gamma(F(mask), mh, Eg - dEc, obj.T);

                if mat_name == "InGaAs"
                    Gamma_total = gamma_e + gamma_h;
                else
                    Gamma_total = 1.0 + gamma_e + gamma_h;
                end

                J(mask) = q_val * G_SRH * Gamma_total * nt_scale .* double(F(mask) > 5e3);
            end
        end

        function n = get_name(obj)
            n = "TAT";
        end
    end
end
