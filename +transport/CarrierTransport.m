classdef CarrierTransport
    methods
        function v = drift_velocity(~, F, mu, vsat)
            muF = mu * F;
            v = muF / sqrt(1.0 + (muF / vsat)^2);
        end

        function D = diffusion_coefficient(~, mu)
            D = core.Constants.KB * 300.0 / core.Constants.Q * mu;
        end
    end
end
