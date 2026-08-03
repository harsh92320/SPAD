classdef CurrentComponent < handle
    methods (Abstract)
        J = compute(obj, x, F)
        n = get_name(obj)
    end
end
