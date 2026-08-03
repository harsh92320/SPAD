classdef VanOverstraetenDeManModel < avalanche.IonizationModel
    properties (Constant, Access = private)
        T_REF = 300.0
        INP_E = struct('A_low', 1.12e7, 'B_low', 3.11e6, ...
            'A_high', 2.93e6, 'B_high', 2.64e6, 'E0', 3.85e5, 'hw_op_eV', 0.063)
        INP_H = struct('A_low', 4.79e6, 'B_low', 2.55e6, ...
            'A_high', 1.62e6, 'B_high', 2.11e6, 'E0', 3.85e5, 'hw_op_eV', 0.063)
    end

    methods
        function val = alpha(obj, E, material, T)
            val = obj.coeff(abs(E), obj.INP_E, T);
        end

        function val = beta(obj, E, material, T)
            val = obj.coeff(abs(E), obj.INP_H, T);
        end
    end

    methods (Access = private)
        function g = gamma(obj, hw_op_eV, T)
            s = obj.tanh_scale(hw_op_eV, T);
            s_ref = obj.tanh_scale(hw_op_eV, obj.T_REF);
            g = s_ref / s;
        end

        function s = tanh_scale(obj, hw_op_eV, T)
            hw_J = hw_op_eV * core.Constants.Q;
            s = tanh(hw_J / (2.0 * core.Constants.KB * T));
        end

        function val = coeff(obj, E_abs, p, T)
            if E_abs < 1e4
                val = 0.0;
                return;
            end
            g = obj.gamma(p.hw_op_eV, T);
            A_low = p.A_low * g;
            B_low = p.B_low * g;
            A_high = p.A_high * g;
            B_high = p.B_high * g;

            if E_abs < p.E0
                val = A_low * exp(-B_low / E_abs);
            else
                val = A_high * exp(-B_high / E_abs);
            end
        end
    end
end
