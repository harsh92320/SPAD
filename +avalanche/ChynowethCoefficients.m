classdef ChynowethCoefficients < handle
    properties
        use_dead_space (1,1) logical = true
        alpha_n0 (1,1) double = 1.16e6
        alpha_p0 (1,1) double = 5.94e5
        E_n (1,1) double = 1.77e5
        E_p (1,1) double = 2.41e5
        n_n (1,1) double = 1.0
        n_p (1,1) double = 1.0
        T (1,1) double = 300.0
    end

    methods
        function obj = ChynowethCoefficients(opts)
            arguments
                opts.alpha_n0 (1,1) double = 1.16e6
                opts.alpha_p0 (1,1) double = 5.94e5
                opts.E_n (1,1) double = 1.77e5
                opts.E_p (1,1) double = 2.41e5
                opts.n_n (1,1) double = 1.0
                opts.n_p (1,1) double = 1.0
                opts.T (1,1) double = 300.0
            end
            obj.alpha_n0 = opts.alpha_n0;
            obj.alpha_p0 = opts.alpha_p0;
            obj.E_n = opts.E_n;
            obj.E_p = opts.E_p;
            obj.n_n = opts.n_n;
            obj.n_p = opts.n_p;
            obj.T = opts.T;
        end

        function val = alpha_n(obj, F)
            F = double(F);
            val = zeros(size(F));
            mask = F > 1e4;
            val(mask) = obj.alpha_n0 * exp(-((obj.E_n ./ F(mask)).^obj.n_n));
        end

        function val = alpha_p(obj, F)
            F = double(F);
            val = zeros(size(F));
            mask = F > 1e4;
            val(mask) = obj.alpha_p0 * exp(-((obj.E_p ./ F(mask)).^obj.n_p));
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
