classdef CurrentRiseCriterion < avalanche.BreakdownCriterion
    properties (Access = private)
        compute_current
        V_step (1,1) double
        slope_threshold (1,1) double
        window (1,1) double
        prev_currents
    end

    methods
        function obj = CurrentRiseCriterion(compute_current, V_step, opts)
            arguments
                compute_current function_handle
                V_step (1,1) double
                opts.slope_threshold (1,1) double = 2.0
                opts.window (1,1) double = 3
            end
            obj.compute_current = compute_current;
            obj.V_step = V_step;
            obj.slope_threshold = opts.slope_threshold;
            obj.window = opts.window;
            obj.prev_currents = [];
        end

        function [triggered, info] = check(obj, V, phi, E)
            I = obj.compute_current(V, phi, E);
            obj.prev_currents(end+1) = I;

            info = struct("V", V, "I", I);

            if length(obj.prev_currents) < obj.window + 1
                triggered = false;
                return;
            end

            recent = obj.prev_currents(end-obj.window:end);
            dI = recent(end) - recent(1);
            dV = obj.V_step * obj.window;
            slope = dI / (dV * abs(recent(1)) + 1e-30);

            info.slope = slope;
            triggered = slope > obj.slope_threshold;
        end
    end
end
