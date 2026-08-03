classdef PhotocurrentHelper
    methods (Static)
        function W = collection_width(E, grid_x, dead_zone, absorber_thickness, min_field)
            arguments
                E (:,1) double
                grid_x (:,1) double
                dead_zone (1,1) double
                absorber_thickness (1,1) double
                min_field (1,1) double = 500
            end
            abs_start = dead_zone;
            abs_end = dead_zone + absorber_thickness;
            in_abs = grid_x >= abs_start & grid_x <= abs_end;
            if ~any(in_abs)
                W = 0.0;
                return;
            end
            idx = find(in_abs);
            for i = idx'
                if ~(E(i) < 0 && abs(E(i)) > min_field)
                    prev = i - 1;
                    if prev >= idx(1)
                        W = max(grid_x(prev) - abs_start, 0.0);
                        return;
                    end
                    W = 0.0;
                    return;
                end
            end
            W = max(grid_x(idx(end)) - abs_start, 0.0);
        end

        function I_photo = compute(grid_x, layers, materials, pde_model, ...
                detector_area, wavelength, power, E, Pe, Ph, xr, multiply, M)
            arguments
                grid_x (:,1) double
                layers cell
                materials containers.Map
                pde_model (1,1) avalanche.PDEModel
                detector_area (1,1) double
                wavelength (1,1) double
                power (1,1) double
                E (:,1) double
                Pe (:,1) double
                Ph (:,1) double
                xr (1,1) double
                multiply (1,1) logical = true
                M (1,1) double = 1.0
            end

            [dead_zone_layers, absorber] = pde_model.find_absorber(layers, "InGaAs");
            dead_zone = 0.0;
            for i = 1:length(dead_zone_layers)
                dead_zone = dead_zone + dead_zone_layers{i}.thickness;
            end
            L_abs = min(PhotocurrentHelper.collection_width(E, grid_x, dead_zone, absorber.thickness), ...
                absorber.thickness);

            if L_abs <= 0
                I_photo = 0.0;
                return;
            end

            absorber_start = dead_zone;
            absorber_end = dead_zone + L_abs;

            alpha_grid = PhotocurrentHelper.alpha_to_grid(grid_x, layers, materials, wavelength);

            c_ms = 2.998e8;
            Eph = core.Constants.H * c_ms / wavelength;
            trans = pde_model.dead_zone_transmission(wavelength, dead_zone_layers);
            phi_photon = (1.0 - pde_model.reflectivity) * trans * power / (Eph * detector_area);

            J_photo = pde_model.photocurrent_density(grid_x, alpha_grid, phi_photon, ...
                absorber_start, absorber_end);
            I_primary = trapz(grid_x, J_photo) * detector_area;

            if I_primary <= 0 || ~multiply
                I_photo = I_primary;
                return;
            end

            I_photo = I_primary * max(M, 1.0);
        end

        function pde = compute_pde_spectrum(grid_x, dx, layers, pde_model, ...
                wavelengths, Vex, xr, Pe, Ph, material_name)
            arguments
                grid_x (:,1) double
                dx (1,1) double
                layers cell
                pde_model (1,1) avalanche.PDEModel
                wavelengths (:,1) double
                Vex (1,1) double
                xr (1,1) double
                Pe (:,1) double
                Ph (:,1) double
                material_name (1,1) string = "InGaAs"
            end

            Ptr = PhotocurrentHelper.avalanche_trigger_probability(Pe, Ph);

            [dead_zone_layers, absorber] = pde_model.find_absorber(layers, material_name);
            dz = PhotocurrentHelper.dead_zone_thickness(dead_zone_layers);
            L_abs = max(min(xr - dz, absorber.thickness), 0.0);

            if L_abs <= 0
                pde = zeros(size(wavelengths));
                return;
            end

            absorber_start = dz;
            absorber_end = dz + L_abs;
            mask = grid_x >= absorber_start & grid_x <= absorber_end;
            xx = grid_x(mask) - absorber_start;

            pde = zeros(size(wavelengths));
            for j = 1:length(wavelengths)
                lam = wavelengths(j);
                trans = pde_model.dead_zone_transmission(lam, dead_zone_layers);
                pde(j) = pde_model.pde_integral(lam, xx, Ptr(mask), trans, dx, "material_name", material_name);
            end
        end
    end

    methods (Static, Access = private)
        function alpha_grid = alpha_to_grid(grid_x, layers, materials, wavelength)
            N = length(grid_x);
            alpha_grid = zeros(N, 1);
            cum = 0.0;
            for i = 1:length(layers)
                lyr = layers{i};
                x_start = cum;
                x_end = cum + lyr.thickness;
                idx = grid_x >= x_start & grid_x <= x_end;
                if any(idx)
                    if materials.isKey(lyr.material)
                        mat = materials(lyr.material);
                        alpha_val = mat.absorption_coefficient(wavelength);
                    else
                        alpha_val = 0.0;
                    end
                    alpha_grid(idx) = alpha_val;
                end
                cum = x_end;
            end
        end

        function Ptr = avalanche_trigger_probability(Pe, Ph)
            Ptr = Pe + Ph - Pe .* Ph;
        end

        function dz = dead_zone_thickness(dead_zone_layers)
            dz = 0.0;
            for i = 1:length(dead_zone_layers)
                dz = dz + dead_zone_layers{i}.thickness;
            end
        end
    end
end
