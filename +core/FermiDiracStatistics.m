classdef FermiDiracStatistics
    methods (Static)
        function val = fermi_dirac_half(eta)
            arguments
                eta
            end
            eta = double(eta);
            val = zeros(size(eta));
            neg = eta < 0;
            pos = ~neg;

            if any(neg, "all")
                exp_neg = exp(-eta(neg));
                val(neg) = exp_neg ./ (1.0 + 0.25 * exp_neg);
            end

            if any(pos, "all")
                eta_p = eta(pos);
                val(pos) = (4.0 / (3.0 * sqrt(core.Constants.PI))) * eta_p.^1.5;
            end
        end

        function [n, p] = carrier_density(ni, Eg, E_F, Nc, Nv, T)
            arguments
                ni (1,1) double
                Eg (1,1) double
                E_F (1,1) double
                Nc (1,1) double
                Nv (1,1) double
                T  (1,1) double {mustBePositive}
            end
            vth = core.Constants.VT(T);
            eta_n = E_F / (core.Constants.Q * vth);
            eta_p = -(Eg / core.Constants.Q + E_F / (core.Constants.Q * vth));

            n = Nc * core.FermiDiracStatistics.fermi_dirac_half(eta_n);
            p = Nv * core.FermiDiracStatistics.fermi_dirac_half(eta_p);
        end
    end
end
