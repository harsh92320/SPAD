classdef DepletionWidth
    properties (SetAccess = private)
        grid (1,1) core.Grid1D
    end

    methods
        function obj = DepletionWidth(grid)
            arguments
                grid (1,1) core.Grid1D
            end
            obj.grid = grid;
        end

        function [xl, xr, W] = from_field(obj, E, opts)
            arguments
                obj
                E (:,1) double
                opts.eps_field (1,1) double = 1e4
            end

            mask = abs(E) > opts.eps_field;
            x = obj.grid.x;

            if ~any(mask)
                xl = 0.0; xr = 0.0; W = 0.0;
                return;
            end

            edges = diff(double(mask));
            rises = find(edges == 1) + 1;
            falls = find(edges == -1) + 1;

            if mask(1)
                rises = [1; rises];
            end
            if mask(end)
                falls = [falls; length(mask)];
            end

            if isempty(rises)
                xl = 0.0; xr = 0.0; W = 0.0;
                return;
            end

            xl = x(rises(1));
            i_end = min(falls(1), length(x));
            if i_end > rises(1)
                xr = x(i_end - 1);
            else
                xr = xl;
            end
            W = xr - xl;
        end
    end
end
