classdef BreakdownVoltage < handle
    properties (SetAccess = private)
        poisson
        grid     (1,1) core.Grid1D
        criterion (1,1) avalanche.BreakdownCriterion
        V_step   (1,1) double = 0.5
    end

    methods
        function obj = BreakdownVoltage(poisson, grid, criterion, opts)
            arguments
                poisson
                grid     (1,1) core.Grid1D
                criterion (1,1) avalanche.BreakdownCriterion
                opts.V_step (1,1) double = 0.5
            end
            obj.poisson = poisson;
            obj.grid = grid;
            obj.criterion = criterion;
            obj.V_step = opts.V_step;
        end

        function [Vbr, results] = find(obj, opts)
            arguments
                obj
                opts.V_start (1,1) double = 0.0
                opts.V_max   (1,1) double = 150.0
            end
            results = {};
            V = opts.V_start;
            Vbr = [];

            while V <= opts.V_max
                try
                    [phi, info_solver] = obj.poisson.solve(V);
                    E = obj.grid.gradient(phi);
                    [triggered, info] = obj.criterion.check(V, phi, E);
                    info.converged = true;
                    results{end+1} = info;

                    if triggered
                        Vbr = V;
                        return;
                    end

                    V = V + obj.V_step;

                catch ME
                    info = struct("V", V, "converged", false, "error", ME.message);
                    results{end+1} = info;
                    V = V + obj.V_step;
                end
            end
        end
    end
end
