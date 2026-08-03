classdef AbsorptionModel < handle
    methods (Abstract)
        val = coefficient(obj, wavelength)
    end
end
