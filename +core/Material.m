classdef Material < handle
    properties (SetAccess = private)
        data  (1,1) struct
        T     (1,1) double = 300.0
    end

    properties (Access = private)
        absorption = []
        bgn = []
    end

    methods
        function obj = Material(data, opts)
            arguments
                data (1,1) struct
                opts.absorption = []
                opts.T (1,1) double {mustBePositive} = 300.0
                opts.bgn = []
            end
            obj.data = data;
            obj.T = opts.T;
            if isempty(opts.absorption)
                obj.absorption = core.InterpolatedAbsorption(...
                    struct('material', data.name, 'wavelengths', [0; 1], 'alphas', [0; 0]));
            else
                obj.absorption = opts.absorption;
            end
            if isempty(opts.bgn)
                if strcmp(data.name, "InP")
                    obj.bgn = core.BandgapNarrowing(2.4e-8, 1e17);
                elseif strcmp(data.name, "InGaAs")
                    obj.bgn = core.BandgapNarrowing(1.2e-8, 1e17);
                end
            else
                obj.bgn = opts.bgn;
            end
        end

        function val = eps_r(obj)
            val = obj.data.eps_r;
        end

        function val = mu_n(obj)
            val = obj.data.mu_n;
        end

        function val = mu_p(obj)
            val = obj.data.mu_p;
        end

        function val = vsat_n(obj)
            val = obj.data.vsat_n;
        end

        function val = vsat_p(obj)
            val = obj.data.vsat_p;
        end

        function val = mc(obj)
            val = obj.data.mc;
        end

        function val = mh(obj)
            val = obj.data.mh;
        end

        function val = tau_n(obj)
            val = obj.data.tau_n;
        end

        function val = tau_p(obj)
            val = obj.data.tau_p;
        end

        function val = E_trap(obj)
            val = obj.data.E_trap;
        end

        function val = E_ie(obj)
            eth = obj.data.ionization_e.Eth;
            if isempty(eth)
                eth = 2.16;
            end
            val = eth * core.Constants.Q;
        end

        function val = E_ih(obj)
            eth = obj.data.ionization_h.Eth;
            if isempty(eth)
                eth = 2.16;
            end
            val = eth * core.Constants.Q;
        end

        function val = Eg(obj, Tout)
            arguments
                obj
                Tout (1,1) double {mustBePositive} = obj.T
            end
            T_use = Tout;
            alpha = obj.data.varshni_alpha;
            beta = obj.data.varshni_beta;
            eg0 = obj.data.Eg_0K;
            val = eg0 - alpha * T_use^2 / (T_use + beta);
        end

        function val = Eg_bgn(obj, N_doping, Tout)
            arguments
                obj
                N_doping (1,1) double
                Tout (1,1) double {mustBePositive} = obj.T
            end
            val = obj.Eg(Tout);
            if ~isempty(obj.bgn)
                val = val - obj.bgn.delta_eg(N_doping);
            end
        end

        function val = Nc(obj, Tout)
            arguments
                obj
                Tout (1,1) double {mustBePositive} = obj.T
            end
            nc300 = obj.data.Nc_300K;
            gamma = obj.data.dos_gamma;
            val = nc300 * (Tout / 300.0)^gamma;
        end

        function val = Nv(obj, Tout)
            arguments
                obj
                Tout (1,1) double {mustBePositive} = obj.T
            end
            nv300 = obj.data.Nv_300K;
            gamma = obj.data.dos_gamma;
            val = nv300 * (Tout / 300.0)^gamma;
        end

        function val = ni(obj, Tout)
            arguments
                obj
                Tout (1,1) double {mustBePositive} = obj.T
            end
            Eg = obj.Eg(Tout);
            Nc = obj.Nc(Tout);
            Nv = obj.Nv(Tout);
            val = sqrt(Nc * Nv) * exp(-Eg / (2.0 * core.Constants.VT(Tout)));
        end

        function val = ionization_params(obj, carrier)
            arguments
                obj
                carrier (1,1) string
            end
            if carrier == "electron"
                val = obj.data.ionization_e;
            else
                val = obj.data.ionization_h;
            end
        end

        function set_absorption(obj, absData)
            obj.absorption = core.InterpolatedAbsorption(absData);
        end

        function val = absorption_coefficient(obj, lam)
            val = obj.absorption.coefficient(lam);
        end
    end
end
