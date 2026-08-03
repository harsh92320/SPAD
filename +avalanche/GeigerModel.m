classdef GeigerModel
    properties
        dead_time (1,1) double = 1e-9
        quenching_resistance (1,1) double = 1e6
    end

    methods
        function obj = GeigerModel(opts)
            arguments
                opts.dead_time (1,1) double = 1e-9
                opts.quenching_resistance (1,1) double = 1e6
            end
            obj.dead_time = opts.dead_time;
            obj.quenching_resistance = opts.quenching_resistance;
        end

        function Vov = overvoltage(obj, V_bias, V_br)
            Vov = V_bias - V_br;
        end

        function tau = reset_time(obj, C_j)
            tau = obj.quenching_resistance * C_j;
        end
    end
end
