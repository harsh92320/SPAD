classdef CaugheyThomasMobility
    properties
        mu_max  (1,1) double = 1.0
        mu_min  (1,1) double = 0.0
        N_ref   (1,1) double = 1.0
        gamma   (1,1) double = 1.0
        alpha_T (1,1) double = 1.0
    end

    methods
        function obj = CaugheyThomasMobility(mu_max, mu_min, N_ref, opts)
            arguments
                mu_max  (1,1) double {mustBePositive}
                mu_min  (1,1) double {mustBeNonnegative}
                N_ref   (1,1) double {mustBePositive}
                opts.gamma   (1,1) double {mustBePositive} = 0.45
                opts.alpha_T (1,1) double {mustBePositive} = 2.1
            end
            obj.mu_max = mu_max;
            obj.mu_min = mu_min;
            obj.N_ref = N_ref;
            obj.gamma = opts.gamma;
            obj.alpha_T = opts.alpha_T;
        end

        function mu = mobility(obj, N, T)
            arguments
                obj
                N  (1,1) double
                T  (1,1) double {mustBePositive} = 300.0
            end
            N_abs = abs(N);
            mu_300 = obj.mu_min + (obj.mu_max - obj.mu_min) / ...
                (1.0 + (N_abs / obj.N_ref)^obj.gamma);
            mu = mu_300 * (T / 300.0)^(-obj.alpha_T);
        end
    end

    methods (Static)
        function obj = for_inp_electron()
            obj = core.CaugheyThomasMobility(5400, 200, 1e17, ...
                gamma=0.45, alpha_T=2.1);
        end

        function obj = for_inp_hole()
            obj = core.CaugheyThomasMobility(2000, 100, 1e17, ...
                gamma=0.45, alpha_T=2.2);
        end

        function obj = for_ingaas_electron()
            obj = core.CaugheyThomasMobility(12000, 500, 1e17, ...
                gamma=0.5, alpha_T=2.0);
        end

        function obj = for_ingaas_hole()
            obj = core.CaugheyThomasMobility(450, 50, 1e17, ...
                gamma=0.5, alpha_T=2.1);
        end
    end
end
