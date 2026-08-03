classdef IonizationModel < handle
    methods (Abstract)
        val = alpha(obj, E, material, T)
        val = beta(obj, E, material, T)
    end
end
