classdef PoissonSolver < handle
    properties (SetAccess = private)
        grid     (1,1) core.Grid1D
        T        (1,1) double
        doping   (1,1) core.DopingProfile
        tol      (1,1) double = 5e-4
        max_iter (1,1) double = 300
        max_dphi (1,1) double = 50.0
        damp     (1,1) double = 0.5
    end

    properties (SetAccess = private)
        eps_grid (:,1) double
        ni_grid  (:,1) double
    end

    properties (SetAccess = private)
        eps      (:,1) double
        ni       (:,1) double
        eps_half (:,1) double
        q_val    (1,1) double
    end

    methods
        function obj = PoissonSolver(grid, T, doping, eps_grid, ni_grid, opts)
            arguments
                grid     (1,1) core.Grid1D
                T        (1,1) double {mustBePositive}
                doping   (1,1) core.DopingProfile
                eps_grid (:,1) double
                ni_grid  (:,1) double
                opts.tol      (1,1) double {mustBePositive} = 5e-4
                opts.max_iter (1,1) double {mustBeInteger, mustBePositive} = 300
                opts.max_dphi (1,1) double {mustBePositive} = 50.0
                opts.damp     (1,1) double {mustBeInRange(opts.damp, 1e-15, 1)} = 0.5
            end
            obj.grid = grid;
            obj.T = T;
            obj.doping = doping;
            obj.eps_grid = eps_grid;
            obj.ni_grid = ni_grid;
            obj.tol = opts.tol;
            obj.max_iter = opts.max_iter;
            obj.max_dphi = opts.max_dphi;
            obj.damp = opts.damp;

            obj.eps = eps_grid;
            obj.ni = ni_grid;
            obj.eps_half = 0.5 * (obj.eps(1:end-1) + obj.eps(2:end));
            obj.q_val = core.Constants.Q;
        end

        function [phi, info] = solve(obj, Vbias, opts)
            arguments
                obj
                Vbias              (1,1) double
                opts.phi_n         (1,1) double = NaN
                opts.phi_p         (1,1) double = NaN
                opts.guess         (:,1) double = []
                opts.rho_ext       (:,1) double = []
            end

            if isnan(opts.phi_n)
                phi_n = Vbias;
            else
                phi_n = opts.phi_n;
            end
            if isnan(opts.phi_p)
                phi_p = 0.0;
            else
                phi_p = opts.phi_p;
            end

            if isempty(opts.guess)
                phi = obj.step_guess(Vbias);
            else
                phi = opts.guess;
            end

            [V0, VL] = obj.contact_bias(Vbias);

            dx2 = obj.grid.dx^2;
            vth = core.Constants.VT(obj.T);
            max_arg = log(realmax / max(obj.ni));

            if ~isempty(opts.rho_ext)
                rho_ext = opts.rho_ext;
            else
                rho_ext = [];
            end

            net_dop = obj.doping.net_doping(obj.grid.x);

            converged = false;
            iterations = 0;
            norm = Inf;

            for it = 1:obj.max_iter
                [phi, norm, n_ls, step] = obj.newton_step(phi, Vbias, phi_n, phi_p, ...
                    V0, VL, dx2, vth, max_arg, net_dop, rho_ext);

                iterations = it;

                if norm < obj.tol
                    converged = true;
                    break;
                end

                if ~isfinite(norm)
                    error("SPAD:PhysicsError", ...
                        "Non-finite Poisson residual at iteration %d", it);
                end
            end

            if ~converged
                error("SPAD:ConvergenceError", ...
                    "Poisson did not converge at V=%.2f V (residual %.2e)", ...
                    Vbias, norm);
            end

            info = struct("converged", converged, "iterations", iterations, ...
                "residual_norm", norm);
        end
    end

    methods (Access = private)
        function [V0, VL] = contact_bias(obj, Vbias)
            x = obj.grid.x;
            net = obj.doping.net_doping(x);
            vth = core.Constants.VT(obj.T);
            na0 = max(-net(1), obj.ni(1));
            ndL = max(net(end), obj.ni(end));

            if na0 > obj.ni(1)
                phi_0 = -vth * log(na0 / obj.ni(1));
            else
                phi_0 = 0.0;
            end

            if ndL > obj.ni(end)
                phi_L = Vbias + vth * log(ndL / obj.ni(end));
            else
                phi_L = Vbias;
            end

            V0 = phi_0;
            VL = phi_L;
        end

        function [phi_new, norm, n_ls, step] = newton_step(obj, phi, Vbias, ...
                phi_n, phi_p, V0, VL, dx2, vth, max_arg, net_dop, rho_ext)

            N = length(phi);
            max_arg_val = max_arg;

            [n_arr, p_arr] = obj.carrier_densities(phi, phi_n, phi_p, vth, max_arg_val);
            norm = obj.compute_residual(phi, n_arr, p_arr, V0, VL, dx2, net_dop, rho_ext);
            delta = obj.solve_delta(phi, n_arr, p_arr, V0, VL, dx2, vth, max_arg_val, net_dop, rho_ext);

            clip = max(abs(delta));
            if clip > obj.max_dphi
                delta = delta * (obj.max_dphi / clip);
            end

            phi_new = phi;
            n_ls = 0;
            step = 1.0;
            for ls = 1:20
                n_ls = ls;
                phi_new = phi + step * delta;

                [nn, pp] = obj.carrier_densities(phi_new, phi_n, phi_p, vth, max_arg_val);
                nnew = obj.compute_residual(phi_new, nn, pp, V0, VL, dx2, net_dop, rho_ext);

                if nnew < norm && isfinite(nnew)
                    norm = nnew;
                    return;
                end

                step = step * 0.5;
            end

            norm = nnew;
        end

        function [n_arr, p_arr] = carrier_densities(obj, phi, phi_n, phi_p, vth, max_arg)
            arg_n = max(min((phi - phi_n) / vth, max_arg), -max_arg);
            arg_p = max(min((phi_p - phi) / vth, max_arg), -max_arg);
            n_arr = obj.ni .* exp(arg_n);
            p_arr = obj.ni .* exp(arg_p);
        end

        function norm = compute_residual(obj, phi, n_arr, p_arr, V0, VL, dx2, net_dop, rho_ext)
            q_val = obj.q_val;
            rho = q_val * (p_arr - n_arr + net_dop);
            if ~isempty(rho_ext)
                rho = rho + rho_ext;
            end

            ep = obj.eps_half(2:end);
            em = obj.eps_half(1:end-1);

            N = length(phi);
            norm = 0.0;
            for i = 2:N-1
                Fi = (ep(i-1) * (phi(i+1) - phi(i)) ...
                    - em(i-1) * (phi(i) - phi(i-1))) / dx2 + rho(i);
                norm = max(norm, abs(Fi));
            end
            norm = max(norm, abs(phi(1) - V0));
            norm = max(norm, abs(phi(end) - VL));
        end

        function delta = solve_delta(obj, phi, n_arr, p_arr, V0, VL, dx2, vth, max_arg, net_dop, rho_ext)
            N = length(phi);
            q_val = obj.q_val;
            drho = -q_val / vth * (n_arr + p_arr);

            dl = zeros(N, 1);
            d  = zeros(N, 1);
            du = zeros(N, 1);

            ep = obj.eps_half(2:end);
            em = obj.eps_half(1:end-1);

            rho = q_val * (p_arr - n_arr + net_dop);
            if ~isempty(rho_ext)
                rho = rho + rho_ext;
            end

            for i = 2:N-1
                dl(i) = em(i-1) / dx2;
                d(i) = -(ep(i-1) + em(i-1)) / dx2 + drho(i);
                du(i) = ep(i-1) / dx2;
                rhs_i = -((ep(i-1) * (phi(i+1) - phi(i)) ...
                    - em(i-1) * (phi(i) - phi(i-1))) / dx2 + rho(i));
            end

            d(1) = 1.0;
            d(N) = 1.0;

            % Build RHS
            rhs = zeros(N, 1);
            for i = 2:N-1
                rhs(i) = -((ep(i-1) * (phi(i+1) - phi(i)) ...
                    - em(i-1) * (phi(i) - phi(i-1))) / dx2 + rho(i));
            end
            rhs(1) = -(phi(1) - V0);
            rhs(N) = -(phi(N) - VL);

            delta = poisson.PoissonSolver.tridiagonal_solve(dl, d, du, rhs);
        end
    end

    methods (Access = private)
        function phi = step_guess(obj, Vbias)
            L = obj.grid.L;
            x = obj.grid.x;
            x_center = obj.find_junction();
            [V0, VL] = obj.contact_bias(Vbias);
            Vbi = VL - V0;

            if Vbias < Vbi
                phi = obj.depletion_guess(x, V0, VL, x_center);
            else
                sig_len = max(L / 8.0, 1.0e-5);
                sig = 0.5 * (1.0 + tanh((x - x_center) / sig_len));
                phi = V0 + (VL - V0) * sig;
            end
        end

        function phi = depletion_guess(obj, x, phi_0, phi_L, x_center)
            net = obj.doping.net_doping(x);
            idx_j = find(x >= x_center, 1);
            if isempty(idx_j)
                idx_j = round(length(x) / 2);
            end
            idx_end = min(idx_j + 99, length(x));
            n_doping_vals = abs(net(idx_j:idx_end));
            n_doping_vals = n_doping_vals(n_doping_vals > 1e10);
            if ~isempty(n_doping_vals)
                n_doping = min(n_doping_vals);
            else
                n_doping = 1e15;
            end
            Vbi = max(abs(phi_L - phi_0), 0.01);

            if n_doping > 1e10
                W_dep = sqrt(2.0 * obj.eps(min(idx_j, length(x))) * Vbi ...
                    / (obj.q_val * n_doping));
            else
                W_dep = obj.grid.L / 4.0;
            end
            W_dep = max(min(W_dep, obj.grid.L / 2.0), obj.grid.L / 200.0);
            sig_len = max(W_dep / 3.0, obj.grid.dx * 2.0);
            sig = 0.5 * (1.0 + tanh((x - x_center) / sig_len));
            phi = phi_0 + (phi_L - phi_0) * sig;
        end

        function x_j = find_junction(obj)
            x = obj.grid.x;
            net = obj.doping.net_doping(x);
            signs = sign(net);
            for i = 1:length(x)-1
                if signs(i) < 0 && signs(i+1) >= 0
                    frac = -net(i) / (net(i+1) - net(i) + 1e-30);
                    x_j = x(i) + frac * (x(i+1) - x(i));
                    return;
                end
            end
            x_j = obj.grid.L / 2;
        end
    end

    methods (Static, Access = private)
        function x = tridiagonal_solve(dl, d, du, rhs)
            N = length(d);
            % Thomas algorithm — forward sweep
            for i = 2:N
                if d(i-1) == 0
                    continue;
                end
                w = dl(i) / d(i-1);
                d(i) = d(i) - w * du(i-1);
                rhs(i) = rhs(i) - w * rhs(i-1);
            end
            % Back substitution
            x = zeros(N, 1);
            x(N) = rhs(N) / d(N);
            for i = N-1:-1:1
                x(i) = (rhs(i) - du(i) * x(i+1)) / d(i);
            end
        end
    end
end
