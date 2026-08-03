classdef ExcessNoiseModel
    properties
        k (1,1) double = 0.02
    end

    methods
        function obj = ExcessNoiseModel(opts)
            arguments
                opts.k (1,1) double = 0.02
            end
            obj.k = opts.k;
        end

        function F = compute(obj, gain)
            if gain <= 1.0
                F = 1.0;
                return;
            end
            F = obj.k * gain + (1.0 - obj.k) * (2.0 - 1.0 / gain);
        end
    end
end
