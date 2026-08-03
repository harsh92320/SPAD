classdef CostFunction < handle
    properties
        w_pde (1,1) double = 1.0
        w_dcr (1,1) double = 0.5
        w_jitter (1,1) double = 0.3
        w_bv (1,1) double = 1.0
        BV_target (1,1) double = 20.0
    end

    methods
        function obj = CostFunction(opts)
            arguments
                opts.w_pde (1,1) double = 1.0
                opts.w_dcr (1,1) double = 0.5
                opts.w_bv (1,1) double = 1.0
                opts.BV_target (1,1) double = 20.0
            end
            obj.w_pde = opts.w_pde;
            obj.w_dcr = opts.w_dcr;
            obj.w_bv = opts.w_bv;
            obj.BV_target = opts.BV_target;
        end

        function [J, info] = evaluate(obj, sim, x, layer_indices)
            arguments
                obj
                sim (1,1) simulator.SPADSimulator
                x (1,:) double
                layer_indices (1,:) double
            end

            layers = sim.device.layers;
            for d = 1:length(layer_indices)
                idx = layer_indices(d);
                layers{idx} = core.Layer("material", layers{idx}.material, ...
                    "thickness", layers{idx}.thickness, ...
                    "doping_type", layers{idx}.doping_type, ...
                    "doping_A", x(d), "name", layers{idx}.name);
            end
            sim.set_layers(layers);

            Vbr = sim.find_breakdown("V_start", 10, "V_max", 150, "V_step", 0.5);
            if isnan(Vbr)
                J = -1e6;
                info = struct("PDE", 0, "DCR", 0, "BV", NaN, "J", J);
                return;
            end

            Vex = max(1.0, obj.BV_target * 0.05);
            [Pe, Ph, E] = sim.solve_trigger(Vbr + Vex);
            Ptr = Pe + Ph - Pe .* Ph;

            x_g = sim.grid.x;
            mult_mask = (abs(E) > 1e4) & (x_g < 4e-4);
            if any(mult_mask)
                alpha_opt = sim.materials("InGaAs").absorption_coefficient(1550e-9);
                w = alpha_opt * exp(-alpha_opt * x_g(mult_mask));
                w_sum = sum(w);
                if w_sum > 0
                    ptr_mean = sum(Ptr(mult_mask) .* w) / w_sum;
                else
                    ptr_mean = 0.0;
                end
            else
                ptr_mean = 0.0;
            end

            pde = ptr_mean;
            dcr = 1e3 * 1e-6 * ptr_mean;
            bv_err = abs(Vbr - obj.BV_target);

            J = obj.w_pde * pde - obj.w_dcr * dcr - obj.w_bv * bv_err;

            info = struct("PDE", pde, "DCR", dcr, "BV", Vbr, "J", J);
        end
    end
end
