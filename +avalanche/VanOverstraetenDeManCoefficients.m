classdef VanOverstraetenDeManCoefficients < handle
    properties
        use_dead_space (1,1) logical = false
        T (1,1) double = 300.0
    end

    properties (Access = private)
        model
        material
    end

    properties (Constant, Access = private)
        T_REF = 300.0
        INP_E = struct('A_low', 1.12e7, 'B_low', 3.11e6, ...
            'A_high', 2.93e6, 'B_high', 2.64e6, 'E0', 3.85e5, 'hw_op_eV', 0.063)
        INP_H = struct('A_low', 4.79e6, 'B_low', 2.55e6, ...
            'A_high', 1.62e6, 'B_high', 2.11e6, 'E0', 3.85e5, 'hw_op_eV', 0.063)
    end

    methods
        function obj = VanOverstraetenDeManCoefficients(material, T)
            arguments
                material
                T (1,1) double = 300.0
            end
            obj.material = material;
            obj.T = T;
            obj.model = avalanche.VanOverstraetenDeManModel();
        end

        function val = alpha_n(obj, F)
            F = double(F);
            val = zeros(size(F));
            for i = 1:numel(F)
                if F(i) > 1e4
                    val(i) = obj.model.alpha(F(i), obj.material, obj.T);
                end
            end
        end

        function val = alpha_p(obj, F)
            F = double(F);
            val = zeros(size(F));
            for i = 1:numel(F)
                if F(i) > 1e4
                    val(i) = obj.model.beta(F(i), obj.material, obj.T);
                end
            end
        end

        function val = alpha(obj, E)
            val = obj.alpha_n(abs(E));
        end

        function val = beta(obj, E)
            val = obj.alpha_p(abs(E));
        end

        function ld = dead_space_length(obj, E, opts)
            arguments
                obj
                E
                opts.carrier (1,1) string = "electron"
                opts.Eg (1,1) double = 1.35
                opts.Eth = []
            end
            E_abs = abs(double(E));
            if ~isempty(opts.Eth)
                E_th = opts.Eth;
            elseif opts.carrier == "electron"
                E_th = 1.5 * opts.Eg;
            else
                E_th = 1.0 * opts.Eg;
            end
            ld = zeros(size(E_abs));
            mask = E_abs > 1e4;
            ld(mask) = E_th ./ E_abs(mask);
        end

        function val = effective_alpha_n(obj, F, opts)
            arguments
                obj
                F
                opts.Eg (1,1) double = 1.35
            end
            alpha = obj.alpha_n(abs(F));
            ld = obj.dead_space_length(F, carrier="electron", Eg=opts.Eg);
            mask = ld > 0;
            val = alpha;
            val(mask) = alpha(mask) ./ (1.0 + alpha(mask) .* ld(mask));
        end

        function val = effective_alpha_p(obj, F, opts)
            arguments
                obj
                F
                opts.Eg (1,1) double = 1.35
            end
            alpha = obj.alpha_p(abs(F));
            ld = obj.dead_space_length(F, carrier="hole", Eg=opts.Eg);
            mask = ld > 0;
            val = alpha;
            val(mask) = alpha(mask) ./ (1.0 + alpha(mask) .* ld(mask));
        end
    end
end
