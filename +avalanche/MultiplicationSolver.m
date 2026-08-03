classdef MultiplicationSolver < handle
    properties
        grid
    end

    methods
        function obj = MultiplicationSolver(grid)
            obj.grid = grid;
        end

        function M = compute(obj, E, alpha, beta, x)
            arguments
                obj
                E     (:,1) double
                alpha (:,1) double
                beta  (:,1) double
                x     (:,1) double
            end

            if ~any(abs(E) > 1e5)
                M = 1.0;
                return;
            end

            alpha_fun = @(xi) interp1(x, alpha, xi, "linear", 0.0);
            beta_fun  = @(xi) interp1(x, beta,  xi, "linear", 0.0);

            odefun = @(xi, y) avalanche.MultiplicationSolver.ode_rhs(xi, y, alpha_fun, beta_fun);
            bcfun  = @(ya, yb) [ya(2) - 1.0; yb(1) - 1.0];

            solinit = bvpinit(x, [1; 1]);
            M_MAX = 1e6;

            try
                sol = bvp4c(odefun, bcfun, solinit);
                Mn_0 = deval(sol, x(1));
                M = max(min(Mn_0(1), M_MAX), 1.0);
            catch
                M = M_MAX;
            end
        end
    end

    methods (Static, Access = private)
        function dydx = ode_rhs(xi, y, alpha_fun, beta_fun)
            a = alpha_fun(xi);
            b = beta_fun(xi);
            S = y(1) + y(2);
            dydx = [-a * S; b * S];
        end
    end
end
