classdef OkutoCrowellModel < avalanche.IonizationModel
    methods
        function val = alpha(obj, E, material, T)
            val = obj.coeff(abs(E), material, T, "electron");
        end

        function val = beta(obj, E, material, T)
            val = obj.coeff(abs(E), material, T, "hole");
        end
    end

    methods (Access = private)
        function val = coeff(obj, E_abs, material, T, carrier)
            params = material.ionization_params(carrier);
            Eth = params.Eth;
            if isempty(Eth)
                Eth = 2.1;
            end

            hw_meV = params.hw_meV;
            if isempty(hw_meV)
                hw_meV = 42.0;
            end
            hw_J = hw_meV * 1e-3 * core.Constants.Q;
            factor = tanh(hw_J / (2.0 * core.Constants.KB * T));

            lam0 = params.lambda0;
            if isempty(lam0)
                lam0 = 4e-7;
            end
            lam = lam0 * factor;

            ER0 = params.ER0;
            if isempty(ER0)
                ER0 = 3.5e-2;
            end
            ER = ER0 * factor;

            if E_abs < 1e-10 || lam < 1e-20 || ER < 1e-20
                val = 0.0;
                return;
            end

            S = 0.217 * (Eth / ER)^1.14;
            term = Eth / (E_abs * lam);
            arg = S * S + term * term;
            val = (E_abs / Eth) * exp(S - sqrt(arg));
        end
    end
end
