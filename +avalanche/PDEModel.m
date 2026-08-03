classdef PDEModel < handle
    properties
        x_abs_start (1,1) double = 1e-5
        x_abs_stop  (1,1) double = 1.2e-5
        QE  (1,1) double = 0.95
        PCE (1,1) double = 1.0
        materials = []
        reflectivity (1,1) double = 0.1
    end

    properties (Access = private)
        x (:,1) double
    end

    methods
        function obj = PDEModel(opts)
            arguments
                opts.grid = []
                opts.x_abs_start (1,1) double = 1e-5
                opts.x_abs_stop  (1,1) double = 1.2e-5
                opts.QE  (1,1) double = 0.95
                opts.PCE (1,1) double = 1.0
                opts.materials = []
                opts.reflectivity (1,1) double = 0.1
            end
            if ~isempty(opts.grid)
                obj.x = opts.grid;
            end
            obj.x_abs_start = opts.x_abs_start;
            obj.x_abs_stop = opts.x_abs_stop;
            obj.QE = opts.QE;
            obj.PCE = opts.PCE;
            obj.materials = opts.materials;
            obj.reflectivity = opts.reflectivity;
        end

        function eta = absorption_efficiency(obj, abs_coeff)
            eta = obj.QE * (1.0 - exp(-abs_coeff * (obj.x_abs_stop - obj.x_abs_start))) * obj.PCE;
        end

        function val = compute(obj, abs_coeff, trigger_prob)
            val = obj.absorption_efficiency(abs_coeff) * trigger_prob;
        end

        function [dead_zone, absorber] = find_absorber(obj, layers, material_name)
            arguments
                obj
                layers (:,1) core.Layer
                material_name (1,1) string = "InGaAs"
            end
            dead_zone = core.Layer.empty();
            absorber = core.Layer.empty();
            for i = 1:length(layers)
                lyr = layers(i);
                if lyr.material == material_name && lyr.doping_A < 1e16
                    absorber = lyr;
                    return;
                end
                dead_zone(end+1) = lyr;
            end
            error("SPAD:ConfigError", "No intrinsic absorber layer '%s' found", material_name);
        end

        function trans = dead_zone_transmission(obj, lam, dead_zone_layers)
            trans = 1.0;
            for i = 1:length(dead_zone_layers)
                lyr = dead_zone_layers(i);
                mat = obj.materials(lyr.material);
                alpha = mat.absorption_coefficient(lam);
                trans = trans * exp(-alpha * lyr.thickness);
            end
        end

        function val = pde_integral(obj, lam, xx, P_trigger_slice, dz_trans_or_dx, opts)
            arguments
                obj
                lam (1,1) double
                xx (:,1) double
                P_trigger_slice (:,1) double
                dz_trans_or_dx
                opts.dx = []
                opts.material_name (1,1) string = "InGaAs"
            end
            if isempty(opts.dx)
                dx = dz_trans_or_dx;
                dead_zone_trans = 1.0;
            else
                dx = opts.dx;
                dead_zone_trans = dz_trans_or_dx;
            end
            mat = obj.materials(opts.material_name);
            alpha = mat.absorption_coefficient(lam);
            integrand = alpha * exp(-alpha * xx) .* P_trigger_slice;
            apt = trapz(integrand) * dx;
            val = obj.QE * obj.PCE * (1.0 - obj.reflectivity) * dead_zone_trans * apt;
        end

        function prob = absorption_probability(obj, lam, L_abs, opts)
            arguments
                obj
                lam (1,1) double
                L_abs (1,1) double
                opts.material_name (1,1) string = "Si"
            end
            mat = obj.materials(opts.material_name);
            alpha = mat.absorption_coefficient(lam);
            prob = 1.0 - exp(-alpha * L_abs);
        end

        function val = pde(obj, lam, L_abs, P_trigger, opts)
            arguments
                obj
                lam (1,1) double
                L_abs (1,1) double
                P_trigger (1,1) double
                opts.material_name (1,1) string = "Si"
                opts.dead_zone (1,1) double = 0.0
            end
            mat = obj.materials(opts.material_name);
            alpha = mat.absorption_coefficient(lam);
            absorption = 1.0 - exp(-alpha * max(L_abs, 0.0));
            val = (1.0 - obj.reflectivity) * absorption * P_trigger;
        end

        function J = photocurrent_density(obj, x, alpha, phi_photon, x_start, x_end)
            arguments
                obj
                x     (:,1) double
                alpha (:,1) double
                phi_photon (1,1) double
                x_start (1,1) double
                x_end   (1,1) double
            end
            mask = (x >= x_start - 1e-16) & (x <= x_end + 1e-16);
            J = zeros(size(x));
            if ~any(mask)
                return;
            end
            x_rel = x(mask) - x_start;
            alpha_m = alpha(mask);
            G_opt = phi_photon * alpha_m .* exp(-alpha_m .* x_rel);
            J(mask) = core.Constants.Q * G_opt;
        end
    end
end
