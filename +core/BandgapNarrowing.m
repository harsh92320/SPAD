classdef BandgapNarrowing
    properties
        A     (1,1) double = 1.0
        N_ref (1,1) double = 1.0
    end

    methods
        function obj = BandgapNarrowing(A, N_ref)
            arguments
                A     (1,1) double {mustBePositive}
                N_ref (1,1) double {mustBePositive}
            end
            obj.A = A;
            obj.N_ref = N_ref;
        end

        function d = delta_eg(obj, N_doping)
            arguments
                obj
                N_doping (1,1) double
            end
            N_abs = abs(N_doping);
            if N_abs < obj.N_ref
                d = 0.0;
                return;
            end
            d = obj.A * (N_abs / obj.N_ref)^(1.0/3.0);
        end

        function eg_eff = effective_eg(obj, Eg0, N_doping)
            eg_eff = Eg0 - obj.delta_eg(N_doping);
        end
    end

    methods (Static)
        function obj = for_inp()
            obj = core.BandgapNarrowing(2.4e-8, 1e17);
        end

        function obj = for_ingaas()
            obj = core.BandgapNarrowing(1.2e-8, 1e17);
        end
    end
end
