classdef BreakdownFinder < handle
    properties
        ionization
        grid (1,1) core.Grid1D
        detector_area (1,1) double = 1e-6
        V_step (1,1) double = 0.5
        Eg (1,1) double = 1.35
    end

    methods
        function obj = BreakdownFinder(ionization, grid, opts)
            arguments
                ionization
                grid (1,1) core.Grid1D
                opts.detector_area (1,1) double = 1e-6
                opts.V_step (1,1) double = 0.5
                opts.Eg (1,1) double = 1.35
            end
            obj.ionization = ionization;
            obj.grid = grid;
            obj.detector_area = opts.detector_area;
            obj.V_step = opts.V_step;
            obj.Eg = opts.Eg;
        end

        function M = compute_multiplication(obj, E)
            x = obj.grid.x;
            E_abs = abs(E);
            alpha = obj.ionization.effective_alpha_n(E_abs, "Eg", obj.Eg);
            beta = obj.ionization.effective_alpha_p(E_abs, "Eg", obj.Eg);

            active = E_abs > 1e5;
            if ~any(active)
                M = 1.0;
                return;
            end

            dx = diff(x);
            diff_val = alpha - beta;
            cum = zeros(size(x));
            for i = length(x)-2:-1:1
                cum(i) = cum(i+1) + diff_val(i) * dx(i);
            end

            integrand = beta .* exp(cum);
            denom = 1.0 - trapz(x, integrand);
            if denom <= 0.01
                M = 1e6;
            else
                M = min(1.0 / denom, 1e6);
            end
        end

        function [Vbr, results] = find(obj, poisson_solver, V_start, V_max, V_step, Vbr_known, force)
            arguments
                obj
                poisson_solver (1,1) poisson.PoissonSolver
                V_start (1,1) double = 0.0
                V_max (1,1) double = 100.0
                V_step (1,1) double = 0.5
                Vbr_known (1,1) double = NaN
                force (1,1) logical = false
            end

            if ~isnan(Vbr_known) && ~force
                Vbr = Vbr_known;
                results = {};
                return;
            end

            M_prev = 1.0;
            Vbr = NaN;
            results = {};
            V = V_start;
            V_step_signed = -abs(V_step);  % always step toward more reverse bias
            done = false;

            while ~done
                try
                    [phi, info] = poisson_solver.solve(V);
                    E = obj.grid.gradient(phi);
                    M = obj.compute_multiplication(E);

                    r.V = V;
                    r.M = M;
                    r.converged = true;
                    results{end+1} = r;

                    if M > 100.0 && M_prev < 100.0
                        Vbr = V;
                        break;
                    end
                    if M > 1e4
                        Vbr = V;
                        break;
                    end
                    M_prev = M;
                    V_next = V + V_step_signed;
                    if V_next < V_max
                        done = true;
                    else
                        V = V_next;
                    end

                catch ME
                    r.V = V;
                    r.converged = false;
                    r.error = ME.message;
                    results{end+1} = r;
                    if isnan(Vbr)
                        Vbr = V;
                    end
                    done = true;
                end
            end

            if ~isnan(Vbr)
                fprintf("Breakdown at V = %.1f V  (current rise criterion)\n", Vbr);
            else
                fprintf("No breakdown detected in range [%.1f, %.1f]\n", V_start, V_max);
            end
        end
    end
end
