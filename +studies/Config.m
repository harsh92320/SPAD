classdef Config
    properties (Constant)
        DATA_DIR = fullfile(fileparts(fileparts(mfilename("fullpath"))), "data");
        PLOT_DIR = fullfile(fileparts(fileparts(mfilename("fullpath"))), "plots", "spad");
        OPTICAL_POWER = 1e-6
        R_Q = 2e5
        EG_INP = 1.35
        FIELD_THRESHOLD = 1e4
        X_MULT_MAX = 4e-4
        M_MAX = 5000.0
        Q_E = 1.602e-19
    end

    methods (Static)
        function idx = layer_index_by_material(layers, mat)
            idx = [];
            for i = 1:length(layers)
                if layers{i}.material == mat
                    idx = i; return;
                end
            end
        end

        function idx = layer_index_by_material_and_doping(layers, mat, dtype, min_doping, max_doping)
            arguments
                layers cell
                mat string
                dtype string
                min_doping double = 0.0
                max_doping double = inf
            end
            idx = [];
            for i = 1:length(layers)
                lyr = layers{i};
                if lyr.material == mat && lyr.doping_type == dtype ...
                        && lyr.doping_A >= min_doping && lyr.doping_A <= max_doping
                    idx = i; return;
                end
            end
        end

        function idx = layer_index_by_doping_type(layers, dtype)
            idx = [];
            for i = 1:length(layers)
                if layers{i}.doping_type == dtype
                    idx = i; return;
                end
            end
        end

        function layers = mutate_thickness(layers, idx, value)
            layers{idx} = core.Layer("material", layers{idx}.material, ...
                "thickness", value, "doping_type", layers{idx}.doping_type, ...
                "doping_A", layers{idx}.doping_A, "name", layers{idx}.name);
        end

        function layers = mutate_doping(layers, idx, value)
            layers{idx} = core.Layer("material", layers{idx}.material, ...
                "thickness", layers{idx}.thickness, "doping_type", layers{idx}.doping_type, ...
                "doping_A", value, "name", layers{idx}.name);
        end

        function Ptr = absorption_weighted_trigger(sim, E)
            arguments
                sim (1,1) simulator.SPADSimulator
                E (:,1) double
            end
            x = sim.grid.x;
            mult_mask = (abs(E) > studies.Config.FIELD_THRESHOLD) & (x < studies.Config.X_MULT_MAX);
            if ~any(mult_mask)
                Ptr = 0.0; return;
            end
            try
                alpha_opt = sim.materials("InGaAs").absorption_coefficient(1550e-9);
            catch
                alpha_opt = 7500.0;
            end
            w = alpha_opt * exp(-alpha_opt * x(mult_mask));
            w_sum = sum(w);
            if w_sum <= 0
                Ptr = 0.0; return;
            end
            alpha = sim.ionization.effective_alpha_n(abs(E), "Eg", studies.Config.EG_INP);
            beta = sim.ionization.effective_alpha_p(abs(E), "Eg", studies.Config.EG_INP);
            [Pe, Ph] = sim.trigger.solve(E, alpha, beta, x);
            Ptr_arr = Pe + Ph - Pe .* Ph;
            Ptr = sum(Ptr_arr(mult_mask) .* w) / w_sum;
        end

        function Ptr = dark_carrier_trigger(sim, E)
            arguments
                sim (1,1) simulator.SPADSimulator
                E (:,1) double
            end
            x = sim.grid.x;
            layers = sim.device.layers;
            x_abs_start = 0.0;
            abs_thickness = 0.0;
            x_acc = 0.0;
            for i = 1:length(layers)
                if layers(i).material == "InGaAs" && layers(i).doping_A < 1e16
                    x_abs_start = x_acc;
                    abs_thickness = layers(i).thickness;
                    break;
                end
                x_acc = x_acc + layers(i).thickness;
            end
            if abs_thickness <= 0
                Ptr = 0.0; return;
            end
            x_abs_end = x_abs_start + abs_thickness;
            abs_mask = (x >= x_abs_start - 1e-16) & (x <= x_abs_end + 1e-16);
            if ~any(abs_mask)
                Ptr = 0.0; return;
            end
            alpha = sim.ionization.effective_alpha_n(abs(E), "Eg", studies.Config.EG_INP);
            beta = sim.ionization.effective_alpha_p(abs(E), "Eg", studies.Config.EG_INP);
            [Pe, Ph] = sim.trigger.solve(E, alpha, beta, x);
            Ptr = mean(Ph(abs_mask));
        end
    end
end
