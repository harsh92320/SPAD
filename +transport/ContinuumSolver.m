classdef ContinuumSolver < handle
    properties
        x     (:,1) double
        dx    (1,1) double
        N     (1,1) double
        doping (1,1) core.DopingProfile
        T     (1,1) double = 300.0
        ni    (:,1) double
        eps   (:,1) double
    end

    properties (Dependent)
        vth (1,1) double
        q_val (1,1) double
    end

    methods
        function obj = ContinuumSolver(grid, doping, material, opts)
            arguments
                grid     (1,1) core.Grid1D
                doping   (1,1) core.DopingProfile
                material (1,1) core.MaterialGrid
                opts.T   (1,1) double = 300.0
            end
            obj.x = grid.x;
            obj.dx = grid.dx;
            obj.N = grid.no_of_nodes;
            obj.doping = doping;
            obj.T = opts.T;
            obj.ni = material.ni;
            obj.eps = material.eps;
        end

        function val = get.vth(obj)
            val = core.Constants.VT(obj.T);
        end

        function val = get.q_val(obj)
            val = core.Constants.Q;
        end

        function [V0, VL] = contact_bias(obj, Vbias)
            net = obj.doping.net_doping(obj.x);
            na0 = max(-net(1), obj.ni(1));
            ndL = max(net(end), obj.ni(end));
            if na0 > obj.ni(1)
                phi_0 = -obj.vth * log(na0 / obj.ni(1));
            else
                phi_0 = 0.0;
            end
            if ndL > obj.ni(end)
                phi_L = Vbias + obj.vth * log(ndL / obj.ni(end));
            else
                phi_L = Vbias;
            end
            V0 = phi_0;
            VL = phi_L;
        end

        function [phi_n, phi_p] = quasi_fermi(obj, phi, n, p)
            phi_n = phi - obj.vth * log(max(n ./ obj.ni, 1e-300));
            phi_p = phi + obj.vth * log(max(p ./ obj.ni, 1e-300));
        end

        function phi = step_guess(obj, Vbias)
            x = obj.x;
            N = obj.N;
            L = x(end) - x(1);
            [phi_0, phi_L] = obj.contact_bias(Vbias);

            net = obj.doping.net_doping(x);
            signs = sign(net);
            xj = L / 2.0;
            for i = 1:N-1
                if signs(i) < 0 && signs(i+1) >= 0
                    frac = -net(i) / (net(i+1) - net(i) + 1e-30);
                    xj = x(i) + frac * (x(i+1) - x(i));
                    break;
                end
            end

            Vbi = max(phi_L - phi_0, 0.01);
            n_mid = max(abs(net(round(N*0.4):round(N*0.6))));
            if n_mid > 1e10
                eps_mid = mean(obj.eps);
                W_dep = sqrt(2.0 * eps_mid * Vbi / (obj.q_val * n_mid));
                W_dep = max(min(W_dep, L/2.0), L/200.0);
            else
                W_dep = L/4.0;
            end
            sig_len = max(W_dep/3.0, obj.dx*2.0);
            sig = 0.5 * (1.0 + tanh((x - xj) / sig_len));
            phi = phi_0 + (phi_L - phi_0) * sig;
        end

        function phi = solve_poisson(obj, Vbias, phi_n, phi_p, opts)
            arguments
                obj
                Vbias (1,1) double
                phi_n (:,1) double
                phi_p (:,1) double
                opts.guess (:,1) double = []
            end

            N = obj.N;
            vth = obj.vth;
            [phi_0, phi_L] = obj.contact_bias(Vbias);

            if ~isempty(opts.guess)
                phi = opts.guess;
            else
                phi = obj.step_guess(Vbias);
            end

            net = obj.doping.net_doping(obj.x);
            eps_half = 0.5 * (obj.eps(1:end-1) + obj.eps(2:end));
            ep = eps_half(2:end);
            em = eps_half(1:end-1);
            dx2 = obj.dx^2;

            q_val = obj.q_val;

            for newton_iter = 1:50
                n = obj.ni .* exp(max(min((phi - phi_n) / vth, 100), -100));
                p = obj.ni .* exp(max(min((phi_p - phi) / vth, 100), -100));
                rho = q_val * (p - n + net);
                drho = -q_val / vth * (n + p);

                a = zeros(N,1); b = zeros(N,1); c = zeros(N,1); rhs = zeros(N,1);
                a(2:N-1) = em / dx2;
                b(2:N-1) = -(ep + em) / dx2 + drho(2:N-1);
                c(2:N-1) = ep / dx2;
                flux_div = (ep .* (phi(3:N) - phi(2:N-1)) ...
                    - em .* (phi(2:N-1) - phi(1:N-2))) / dx2;
                rhs(2:N-1) = -(flux_div + rho(2:N-1));

                b(1) = 1.0; c(1) = 0.0; rhs(1) = -(phi(1) - phi_0);
                b(N) = 1.0; a(N) = 0.0; rhs(N) = -(phi(N) - phi_L);

                delta = transport.ContinuumSolver.tridiagonal_solve(a, b, c, rhs);

                norm = max(abs(delta));
                if norm < 1e-6
                    break;
                end
                if norm > 10.0
                    delta = delta * (10.0 / norm);
                end
                phi = phi + delta;
            end
        end

        function result = solve(obj, Vbias)
            x = obj.x;
            N = obj.N;
            net = obj.doping.net_doping(x);

            n = zeros(N, 1);
            p = zeros(N, 1);
            for i = 1:N
                [n(i), p(i)] = transport.ContinuumSolver.equilibrium_np(net(i), obj.ni(i));
            end

            phi_n = zeros(N, 1);
            phi_p = zeros(N, 1);
            phi = obj.solve_poisson(Vbias, phi_n, phi_p);
            n = obj.ni .* exp(max(min((phi - phi_n) / obj.vth, 100), -100));
            p = obj.ni .* exp(max(min((phi_p - phi) / obj.vth, 100), -100));

            [phi_n_out, phi_p_out] = obj.quasi_fermi(phi, n, p);

            result = struct("phi", phi, "n", n, "p", p, ...
                "phi_n", phi_n_out, "phi_p", phi_p_out, "Vbias", Vbias);
        end
    end

    methods (Static, Access = private)
        function x = tridiagonal_solve(a, b, c, rhs)
            N = length(b);
            for i = 2:N
                if b(i-1) == 0, continue; end
                w = a(i) / b(i-1);
                b(i) = b(i) - w * c(i-1);
                rhs(i) = rhs(i) - w * rhs(i-1);
            end
            x = zeros(N, 1);
            x(N) = rhs(N) / b(N);
            for i = N-1:-1:1
                x(i) = (rhs(i) - c(i) * x(i+1)) / b(i);
            end
        end
    end

    methods (Static)
        function [n, p] = equilibrium_np(net, ni)
            if net >= 0
                n = 0.5 * (net + sqrt(net^2 + 4.0 * ni^2));
                p = ni^2 / max(n, 1e-10);
            else
                p = 0.5 * (-net + sqrt(net^2 + 4.0 * ni^2));
                n = ni^2 / max(p, 1e-10);
            end
        end
    end
end
