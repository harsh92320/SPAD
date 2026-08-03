classdef JitterModel
    properties
        transit_time (1,1) double = 1e-12
        avalanche_buildup_time (1,1) double = 50e-12
        electronic_jitter (1,1) double = 10e-12
        absorption_depth (1,1) double = 1e-5
    end

    methods
        function obj = JitterModel(opts)
            arguments
                opts.transit_time (1,1) double = 1e-12
                opts.avalanche_buildup_time (1,1) double = 50e-12
                opts.electronic_jitter (1,1) double = 10e-12
                opts.absorption_depth (1,1) double = 1e-5
            end
            obj.transit_time = opts.transit_time;
            obj.avalanche_buildup_time = opts.avalanche_buildup_time;
            obj.electronic_jitter = opts.electronic_jitter;
            obj.absorption_depth = opts.absorption_depth;
        end

        function total = compute(obj, wavelength)
            transit_jitter = obj.transit_time / sqrt(2);
            avalanche_jitter = obj.avalanche_buildup_time / sqrt(2);
            total = sqrt(transit_jitter^2 + avalanche_jitter^2 + obj.electronic_jitter^2);
        end
    end
end
