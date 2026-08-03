classdef Constants
    properties (Constant)
        Q   = 1.602176634e-19
        KB  = 1.380649e-23
        EPS0 = 8.854187817e-14
        HBAR = 1.054571817e-34
        M0  = 9.10938356e-31
        C_LIGHT = 2.998e6
        H   = 6.62607015e-34
        PI  = 3.141592653589793
    end

    methods (Static)
        function vt = VT(T)
            vt = core.Constants.KB * T / core.Constants.Q;
        end

        function e = thermal_energy(T)
            e = core.Constants.KB * T;
        end
    end
end
