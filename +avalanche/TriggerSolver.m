classdef TriggerSolver < handle
    properties
        grid
    end

    methods
        function obj = TriggerSolver(grid)
            obj.grid = grid;
        end

        function [Pe, Ph] = solve(obj, E, alpha, beta, x, opts)
            arguments
                obj
                E     (:,1) double
                alpha (:,1) double
                beta  (:,1) double
                x     (:,1) double
                opts.l_e (:,1) double = zeros(size(x))
                opts.l_h (:,1) double = zeros(size(x))
                opts.field_threshold (1,1) double = 1e4
                opts.max_iter (1,1) double = 500
                opts.tol (1,1) double = 1e-8
            end

            N = length(x);
            l_e = opts.l_e(:);
            l_h = opts.l_h(:);

            if ~any(abs(E) > opts.field_threshold)
                Pe = zeros(N, 1);
                Ph = zeros(N, 1);
                return;
            end

            x_norm = (x - x(1)) / (x(end) - x(1));
            Pe = 0.3 * (1.0 - x_norm);
            Ph = 0.3 * x_norm;

            alpha_damp = 0.2;

            for iter = 1:opts.max_iter
                Ptr = Pe + Ph - Pe .* Ph;
                Ptr_e = interp1(x, Ptr, x + l_e, "linear", 0.0);
                Ptr_h = interp1(x, Ptr, x - l_h, "linear", 0.0);

                integrand_e = alpha .* Ptr_e;
                int_e = zeros(N, 1);
                for i = N-1:-1:1
                    dx = x(i+1) - x(i);
                    int_e(i) = int_e(i+1) + 0.5 * (integrand_e(i) + integrand_e(i+1)) * dx;
                end
                Pe_new = 1.0 - exp(-int_e);

                integrand_h = beta .* Ptr_h;
                int_h = zeros(N, 1);
                for i = 2:N
                    dx = x(i) - x(i-1);
                    int_h(i) = int_h(i-1) + 0.5 * (integrand_h(i) + integrand_h(i-1)) * dx;
                end
                Ph_new = 1.0 - exp(-int_h);

                Pe_new = max(min(Pe_new, 1.0), 0.0);
                Ph_new = max(min(Ph_new, 1.0), 0.0);

                err = max(abs(Pe_new - Pe)) + max(abs(Ph_new - Ph));

                Pe = alpha_damp * Pe_new + (1.0 - alpha_damp) * Pe;
                Ph = alpha_damp * Ph_new + (1.0 - alpha_damp) * Ph;

                if err < opts.tol
                    break;
                end
            end

            if max(Pe) < 1e-4
                Pe = zeros(N, 1);
                Ph = zeros(N, 1);
            end
        end
    end
end
