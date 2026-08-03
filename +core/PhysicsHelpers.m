classdef PhysicsHelpers
    methods (Static)
        function Ptr = avalanche_trigger_probability(Pe, Ph)
            Ptr = Pe + Ph - Pe .* Ph;
        end

        function d = dead_zone_thickness(layers)
            d = sum([layers.thickness]);
        end

        function alpha_grid = alpha_to_grid(grid_x, layers, materials, wavelength)
            arguments
                grid_x     (:,1) double
                layers     (:,1) core.Layer
                materials  containers.Map
                wavelength (1,1) double
            end

            alpha_arr = zeros(length(layers), 1);
            for i = 1:length(layers)
                mat = materials(layers(i).material);
                alpha_arr(i) = mat.absorption_coefficient(wavelength);
            end

            alpha_grid = zeros(size(grid_x));
            x_start = 0.0;
            for i = 1:length(layers)
                x_end = x_start + layers(i).thickness;
                mask = (grid_x >= x_start - 1e-16) & (grid_x <= x_end + 1e-16);
                alpha_grid(mask) = alpha_arr(i);
                x_start = x_end;
            end
        end
    end
end
