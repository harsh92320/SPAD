classdef OkutoCrowellCoefficients < handle
    properties
        use_dead_space (1,1) logical = false
        material
        T (1,1) double
        alpha_n0 (1,1) double = 1
        alpha_p0 (1,1) double = 1
        E_n (1,1) double = 0
        E_p (1,1) double = 0
        n_n (1,1) double = 1
        n_p (1,1) double = 1
    end

    properties (Access = private)
        model
    end

    methods
        function obj = OkutoCrowellCoefficients(material, T)
            arguments
                material
                T (1,1) double = 300.0
            end
            obj.material = material;
            obj.T = T;
            obj.model = avalanche.OkutoCrowellModel();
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
            params = obj.material.ionization_params("electron");
            if isfield(params, 'Eth') && ~isempty(params.Eth)
                Eth = params.Eth;
            else
                Eth = 1.5 * opts.Eg;
            end
            ld = obj.dead_space_length(F, carrier="electron", Eg=opts.Eg, Eth=Eth);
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
            params = obj.material.ionization_params("hole");
            if isfield(params, 'Eth') && ~isempty(params.Eth)
                Eth = params.Eth;
            else
                Eth = 1.0 * opts.Eg;
            end
            ld = obj.dead_space_length(F, carrier="hole", Eg=opts.Eg, Eth=Eth);
            mask = ld > 0;
            val = alpha;
            val(mask) = alpha(mask) ./ (1.0 + alpha(mask) .* ld(mask));
        end
    end
end
