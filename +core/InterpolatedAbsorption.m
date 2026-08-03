classdef InterpolatedAbsorption < core.AbsorptionModel
    properties (SetAccess = private)
        data (1,1) struct
    end

    methods
        function obj = InterpolatedAbsorption(data)
            arguments
                data (1,1) struct
            end
            obj.data = data;
        end

        function val = coefficient(obj, wavelength)
            arguments
                obj
                wavelength (1,1) double
            end
            val = interp1(obj.data.wavelengths, obj.data.alphas, ...
                wavelength, "linear", 0.0);
        end
    end
end
