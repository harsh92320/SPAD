classdef SelfConsistentLoop < handle
    properties
        grid
        doping
        poisson
        mesh
        transport
        ionization
        circuit
        dt (1,1) double = 1e-15
        t (1,1) double = 0.0
        phi_grid (:,1) double
        E_grid (:,1) double
        carriers = self_consistent.Carrier.empty(0,1)
        history = {}
    end

    methods
        function obj = SelfConsistentLoop(grid, doping, poisson_solver, ...
                particle_mesh, transport, ionization, circuit, opts)
            arguments
                grid (1,1) core.Grid1D
                doping (1,1) core.DopingProfile
                poisson_solver (1,1) poisson.PoissonSolver
                particle_mesh (1,1) self_consistent.ParticleMesh
                transport (1,1) transport.DriftDiffusion
                ionization
                circuit (1,1) self_consistent.CircuitSolver
                opts.dt (1,1) double = 1e-15
                opts.init_phi (:,1) double = []
            end
            obj.grid = grid;
            obj.doping = doping;
            obj.poisson = poisson_solver;
            obj.mesh = particle_mesh;
            obj.transport = transport;
            obj.ionization = ionization;
            obj.circuit = circuit;
            obj.dt = opts.dt;

            if ~isempty(opts.init_phi)
                obj.phi_grid = opts.init_phi;
            else
                Vbias_init = circuit.Vbias;
                vth = core.Constants.VT(obj.poisson.T);
                net = obj.doping.net_doping(obj.grid.x);
                na0 = max(-net(1), obj.poisson.ni(1));
                ndL = max(net(end), obj.poisson.ni(end));
                if na0 > obj.poisson.ni(1)
                    V0 = -vth * log(na0 / obj.poisson.ni(1));
                else
                    V0 = 0.0;
                end
                if ndL > obj.poisson.ni(end)
                    VL = Vbias_init + vth * log(ndL / obj.poisson.ni(end));
                else
                    VL = Vbias_init;
                end

                x_center = obj.grid.L * 0.3;
                sig_len = obj.grid.L / 8.0;
                sig = 0.5 * (1.0 + tanh((obj.grid.x - x_center) / sig_len));
                obj.phi_grid = V0 + (VL - V0) * sig;
            end
            obj.E_grid = obj.grid.gradient(obj.phi_grid);
        end

        function inject_carrier(obj, x0, typ)
            arguments
                obj
                x0 (1,1) double
                typ (1,1) string = "electron"
            end
            E0 = interp1(obj.grid.x, obj.E_grid, x0, "linear", 0.0);
            l_dead = obj.ionization.dead_space_length(E0, carrier=typ, Eg=1.35);
            c = self_consistent.Carrier("x", x0, "typ", typ, "dead_space", l_dead);
            if isempty(obj.carriers)
                obj.carriers = c;
            else
                obj.carriers(end+1) = c;
            end
        end

        function I = current(obj)
            L = obj.grid.L;
            q_val = core.Constants.Q;
            I = 0.0;
            for i = 1:length(obj.carriers)
                if obj.carriers(i).alive
                    I = I + q_val * obj.carriers(i).v / L;
                end
            end
        end

        function info = step(obj)
            Nc = length(obj.carriers);
            new_carriers = self_consistent.Carrier.empty(0,1);
            for i = 1:Nc
                c = obj.carriers(i);
                if ~c.alive
                    continue;
                end
                E_loc = interp1(obj.grid.x, obj.E_grid, c.x, "linear", 0.0);
                obj.transport.step(c, E_loc, obj.dt, obj.grid.x(1), obj.grid.x(end));
                if ~c.alive
                    continue;
                end
                if c.dead_space_remaining <= 0
                    E_loc = interp1(obj.grid.x, obj.E_grid, c.x, "linear", 0.0);
                    dx = abs(obj.transport.drift_velocity(E_loc, c.typ)) * obj.dt;
                    if c.is_electron
                        coeff_val = obj.ionization.alpha_n(abs(E_loc));
                    else
                        coeff_val = obj.ionization.alpha_p(abs(E_loc));
                    end
                    P = 1.0 - exp(-coeff_val * dx);
                    if rand() < P
                        ld = obj.ionization.dead_space_length(E_loc, carrier=c.typ, Eg=1.35);
                        new_carriers(end+1) = self_consistent.Carrier( ...
                            "x", c.x, "typ", "electron", "dead_space", ld);
                        new_carriers(end+1) = self_consistent.Carrier( ...
                            "x", c.x, "typ", "hole", "dead_space", ld);
                        c.reset_dead_space(ld);
                    end
                end
                new_carriers(end+1) = c;
            end
            obj.carriers = new_carriers;

            rho_ext = obj.mesh.deposit_charge(obj.carriers);
            [phi, ~] = obj.poisson.solve(obj.circuit.Vspad, ...
                phi_n=obj.circuit.Vspad, phi_p=0.0, ...
                guess=obj.phi_grid, rho_ext=rho_ext);
            obj.phi_grid = phi;
            obj.E_grid = obj.grid.gradient(phi);

            I_av = obj.current();
            obj.circuit.update(I_av, obj.dt);
            obj.t = obj.t + obj.dt;

            N_alive = sum([obj.carriers.alive]);
            info.t = obj.t;
            info.N = N_alive;
            info.Vspad = obj.circuit.Vspad;
            info.I = I_av;
            if isempty(obj.history)
                obj.history = {info};
            else
                obj.history{end+1} = info;
            end
        end

        function history_out = run(obj, N_steps)
            for k = 1:N_steps
                obj.step();
            end
            history_out = obj.history;
        end
    end
end
