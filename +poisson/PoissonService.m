classdef PoissonService < handle
    properties (SetAccess = private)
        poisson   (:,1) poisson.PoissonSolver
        grid      (:,1) core.Grid1D
        depletion (:,1) poisson.DepletionWidth
    end

    properties (Constant)
        RAMP_STEP = 2.0
    end

    methods
        function obj = PoissonService(poisson, grid, depletion)
            arguments
                poisson   (1,1) poisson.PoissonSolver
                grid      (1,1) core.Grid1D
                depletion (1,1) poisson.DepletionWidth
            end
            obj.poisson = poisson;
            obj.grid = grid;
            obj.depletion = depletion;
        end

        function [phi, E, info] = solve(obj, Vbias, opts)
            arguments
                obj
                Vbias        (1,1) double
                opts.phi_n   (1,1) double = NaN
                opts.phi_p   (1,1) double = NaN
                opts.guess   (:,1) double = []
            end

            if isnan(opts.phi_n)
                phi_n_arg = Vbias;
            else
                phi_n_arg = opts.phi_n;
            end
            if isnan(opts.phi_p)
                phi_p_arg = 0.0;
            else
                phi_p_arg = opts.phi_p;
            end

            if ~isempty(opts.guess)
                [phi, info] = obj.poisson.solve(Vbias, ...
                    phi_n=phi_n_arg, phi_p=phi_p_arg, guess=opts.guess);
            else
                [phi, info] = obj.poisson.solve(Vbias, ...
                    phi_n=phi_n_arg, phi_p=phi_p_arg);
            end

            E = obj.grid.gradient(phi);
        end

        function [xl, xr, W] = depletion_width(obj, Vbias, opts)
            arguments
                obj
                Vbias (1,1) double
                opts.guess (:,1) double = []
            end
            if ~isempty(opts.guess)
                [~, E] = obj.solve(Vbias, guess=opts.guess);
            else
                [~, E] = obj.solve(Vbias);
            end
            [xl, xr, W] = obj.depletion.from_field(E);
        end
    end
end
