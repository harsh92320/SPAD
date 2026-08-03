classdef DriftDiffusionSolver < handle
    properties
        T (1,1) double = 300.0
        x (:,1) double
        dx (1,1) double
    end

    methods
        function obj = DriftDiffusionSolver(grid, opts)
            arguments
                grid (:,1) double
                opts.T (1,1) double = 300.0
            end
            obj.x = grid;
            obj.dx = grid(2) - grid(1);
            obj.T = opts.T;
        end

        function flux = scharfetter_gummel_flux(obj, n, mu, F)
            vth = core.Constants.KB * obj.T / core.Constants.Q;
            dx = obj.dx;

            x = F * dx / vth;
            B = zeros(size(x));
            mask = abs(x) > 1e-6;
            B(mask) = x(mask) ./ (exp(x(mask)) - 1.0);
            B(~mask) = 1.0 - 0.5 * x(~mask);

            flux = core.Constants.Q * n .* mu .* F .* B;
        end
    end
end
