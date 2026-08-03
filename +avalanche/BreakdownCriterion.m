classdef BreakdownCriterion < handle
    methods (Abstract)
        [triggered, info] = check(obj, V, phi, E)
    end
end
