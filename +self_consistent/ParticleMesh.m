classdef ParticleMesh < handle
    properties
        grid (1,1) core.Grid1D
        q_val (1,1) double
    end

    methods
        function obj = ParticleMesh(grid)
            obj.grid = grid;
            obj.q_val = core.Constants.Q;
        end

        function rho = deposit_charge(obj, carriers)
            N = obj.grid.no_of_nodes;
            x = obj.grid.x;
            dx = obj.grid.dx;
            rho = zeros(N, 1);
            for i = 1:length(carriers)
                c = carriers(i);
                if ~c.alive
                    continue;
                end
                idx = max(min(floor((c.x - x(1)) / dx) + 1, N - 1), 1);
                w_right = (c.x - x(idx)) / dx;
                w_left = 1.0 - w_right;
                if c.is_hole
                    charge = obj.q_val;
                else
                    charge = -obj.q_val;
                end
                rho(idx) = rho(idx) + charge * w_left / dx;
                rho(idx + 1) = rho(idx + 1) + charge * w_right / dx;
            end
        end

        function E_interp = interpolate_field(obj, carriers, E_grid)
            N = length(carriers);
            E_interp = zeros(N, 1);
            x_nodes = obj.grid.x;
            for i = 1:N
                if carriers(i).alive
                    E_interp(i) = interp1(x_nodes, E_grid, carriers(i).x, "linear", 0.0);
                else
                    E_interp(i) = 0.0;
                end
            end
        end
    end
end
