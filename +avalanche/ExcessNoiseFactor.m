classdef ExcessNoiseFactor
    properties
        k_eff (1,1) double = 0.5
    end

    methods
        function obj = ExcessNoiseFactor(k_eff)
            arguments
                k_eff (1,1) double = 0.5
            end
            obj.k_eff = k_eff;
        end

        function F = f(obj, M)
            M = max(double(M), 1.0);
            k = obj.k_eff;
            F = k * M + (1.0 - k) * (2.0 - 1.0 ./ M);
        end
    end

    methods (Static)
        function obj = from_ionization(alpha, beta)
            if alpha > 1e-20
                k = beta / alpha;
            else
                k = 1.0;
            end
            obj = avalanche.ExcessNoiseFactor(k);
        end
    end
end
