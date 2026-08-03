classdef SPADSimulator < handle
    properties
        device (:,1) core.Device
        grid (:,1) core.Grid1D
        materials containers.Map
        T (1,1) double = 300.0
        detector_area (1,1) double = 1e-6
        transport_material (1,1) string = "InP"
        poisson_service = []
        ionization = []
        current = []
        pde_model = []
        trigger = []
        transport = []
        mc_sim = []
        mesh = []
        circuit = []
        loop = []
        Vbr = []
        dead_space_Eg (1,1) double = 1.35
        field_cache = []
    end

    methods
        function obj = SPADSimulator(device, opts)
            arguments
                device (1,1) core.Device
                opts.detector_area (1,1) double = 1e-6
                opts.transport_material (1,1) string = "InP"
                opts.cache_maxlen (1,1) double = 200
            end
            obj.device = device;
            obj.grid = device.grid;
            obj.materials = device.materials;
            obj.T = device.T;
            obj.detector_area = opts.detector_area;
            obj.transport_material = opts.transport_material;

            subs = simulator.Builder.build(device, obj.grid, obj.materials, obj.T);
            obj.poisson_service = subs.poisson_service;
            obj.ionization = subs.ionization;
            obj.current = subs.current;
            obj.pde_model = subs.pde_model;
            obj.trigger = avalanche.TriggerSolver(obj.grid);

            obj.field_cache = simulator.FieldCache("maxlen", opts.cache_maxlen);
        end

        % ---- Reconfiguration ----

        function set_layers(obj, layers)
            obj.device = core.Device(layers, obj.materials, ...
                "no_of_nodes", obj.grid.no_of_nodes);
            obj.grid = obj.device.grid;
            obj.rebuild();
        end

        function set_nt(obj, nt)
            for i = 1:obj.current.num_components
                comp = obj.current.get_component(i);
                if isprop(comp, "N_T")
                    comp.N_T = nt;
                end
            end
        end

        function rebuild(obj)
            subs = simulator.Builder.build(obj.device, obj.grid, obj.materials, obj.T);
            obj.poisson_service = subs.poisson_service;
            obj.ionization = subs.ionization;
            obj.current = subs.current;
            obj.Vbr = [];
            obj.field_cache.clear();
        end

        % ---- Field solve ----

        function [phi, E, Pe, Ph, xl, xr] = get_fields(obj, Vbias)
            cached = obj.field_cache.get(Vbias);
            if ~isempty(cached)
                phi = cached{1}; E = cached{2};
                Pe = cached{3}; Ph = cached{4};
                xl = cached{5}; xr = cached{6};
                return;
            end

            guess = obj.field_cache.interpolate_guess(Vbias);
            try
                [phi, E] = obj.poisson_service.solve(Vbias, guess=guess);
            catch
                try
                    phi_guess = obj.continuation_guess(Vbias);
                    [phi, E] = obj.poisson_service.solve(Vbias, guess=phi_guess);
                catch
                    Vbr_val = obj.Vbr;
                    if ~isempty(Vbr_val) && ~isnan(Vbr_val) && Vbias > Vbr_val
                        phi = obj.step_guess(Vbias);
                        E = obj.grid.gradient(phi);
                    else
                        error("Poisson failed at V=%.2f V", Vbias);
                    end
                end
            end
            [xl, xr] = obj.depletion_width(Vbias, E);

            E_abs = abs(E);
            alpha = obj.ionization.alpha_n(E_abs);
            beta = obj.ionization.alpha_p(E_abs);
            l_e = obj.ionization.dead_space_length(E, carrier="electron", Eg=obj.dead_space_Eg);
            l_h = obj.ionization.dead_space_length(E, carrier="hole", Eg=obj.dead_space_Eg);
            [Pe, Ph] = obj.trigger.solve(E, alpha, beta, obj.grid.x, l_e=l_e, l_h=l_h);

            obj.field_cache.put(Vbias, {phi, E, Pe, Ph, xl, xr});
        end

        function [phi, E, info] = solve_poisson(obj, Vbias, opts)
            arguments
                obj
                Vbias (1,1) double
                opts.guess (:,1) double = []
            end
            if isempty(opts.guess)
                opts.guess = obj.field_cache.interpolate_guess(Vbias);
            end
            try
                [phi, E, info] = obj.poisson_service.solve(Vbias, guess=opts.guess);
            catch
                phi_guess = obj.continuation_guess(Vbias);
                [phi, E, info] = obj.poisson_service.solve(Vbias, guess=phi_guess);
            end
        end

        % ---- Ionization helpers ----

        function [Pe, Ph, E] = solve_trigger(obj, Vbias, opts)
            arguments
                obj
                Vbias (1,1) double
                opts.field_threshold (1,1) double = 1e4
            end
            [phi, E, ~] = obj.solve_poisson(Vbias);
            E_abs = abs(E);
            alpha = obj.ionization.alpha_n(E_abs);
            beta = obj.ionization.alpha_p(E_abs);
            l_e = obj.ionization.dead_space_length(E, carrier="electron", Eg=obj.dead_space_Eg);
            l_h = obj.ionization.dead_space_length(E, carrier="hole", Eg=obj.dead_space_Eg);
            [Pe, Ph] = obj.trigger.solve(E, alpha, beta, obj.grid.x, ...
                l_e=l_e, l_h=l_h, field_threshold=opts.field_threshold);
        end

        function [xl, xr, info] = depletion_width(obj, Vbias, E)
            arguments
                obj
                Vbias (1,1) double
                E (:,1) double = []
            end
            if ~isempty(E)
                [xl, xr, info] = obj.poisson_service.depletion.from_field(E, "eps_field", 1e4);
            else
                guess = obj.field_cache.interpolate_guess(Vbias);
                [xl, xr, info] = obj.poisson_service.depletion_width(Vbias, guess=guess);
            end
        end

        % ---- Breakdown ----

        function [Vbr_out, results] = find_breakdown(obj, opts)
            arguments
                obj
                opts.V_start (1,1) double = 0.0
                opts.V_max (1,1) double = 100.0
                opts.V_step (1,1) double = 0.5
                opts.force (1,1) logical = false
            end

            if ~isempty(obj.Vbr) && ~isnan(obj.Vbr) && ~opts.force
                Vbr_out = obj.Vbr;
                results = {};
                return;
            end

            I_prev = NaN;
            Vbr_out = NaN;
            results = {};
            V = opts.V_start;
            V_step_abs = abs(opts.V_step);
            done = false;

            while ~done
                try
                    [~, E, ~, ~, ~, ~] = obj.get_fields(V);
                    M = obj.compute_multiplication_hole(E);

                    J_dark = zeros(size(obj.grid.x));
                    for ci = 1:obj.current.num_components
                        comp = obj.current.get_component(ci);
                        J_dark = J_dark + comp.compute(obj.grid.x, abs(E));
                    end
                    I_total = trapz(obj.grid.x, J_dark) * obj.detector_area * M;

                    r.V = V;
                    r.M = M;
                    r.I_total = I_total;
                    r.converged = true;
                    results{end+1} = r;

                    triggered = false;
                    if ~isnan(I_prev) && I_prev > 0
                        if I_total / I_prev > 5.0
                            triggered = true;
                        end
                    end
                    I_prev = I_total;

                    if triggered
                        Vbr_out = V;
                        break;
                    end
                    V_next = V + V_step_abs;
                    if V_next > opts.V_max
                        done = true;
                    else
                        V = V_next;
                    end

                catch ME
                    r.V = V;
                    r.converged = false;
                    r.error = ME.message;
                    results{end+1} = r;
                    done = true;
                end
            end

            if ~isnan(Vbr_out)
                fprintf("Breakdown at V = %.1f V\n", Vbr_out);
            else
                fprintf("No breakdown detected in range [%.1f, %.1f]\n", opts.V_start, opts.V_max);
            end

            if ~isnan(Vbr_out) && isempty(obj.Vbr)
                obj.Vbr = Vbr_out;
            end
        end

        % ---- Dark current ----

        function M = compute_multiplication(obj, E)
            alpha = obj.ionization.effective_alpha_n(abs(E), "Eg", obj.dead_space_Eg);
            beta = obj.ionization.effective_alpha_p(abs(E), "Eg", obj.dead_space_Eg);
            x = obj.grid.x;
            active = abs(E) > 1e5;
            if ~any(active)
                M = 1.0;
                return;
            end
            dx = diff(x);
            diff_val = beta - alpha;
            cum = zeros(size(x));
            for i = length(x)-2:-1:1
                cum(i) = cum(i+1) + diff_val(i) * dx(i);
            end
            integrand = alpha .* exp(cum);
            denom = 1.0 - trapz(x, integrand);
            if denom <= 0.01
                M = 1e6;
            else
                M = min(1.0 / denom, 1e6);
            end
        end

        function M = compute_multiplication_hole(obj, E)
            alpha = obj.ionization.effective_alpha_n(abs(E), "Eg", obj.dead_space_Eg);
            beta = obj.ionization.effective_alpha_p(abs(E), "Eg", obj.dead_space_Eg);
            x = obj.grid.x;
            active = abs(E) > 1e5;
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

        function dc = compute_dark_current(obj, Vbias, opts)
            arguments
                obj
                Vbias (1,1) double
                opts.E (:,1) double = []
            end
            if isempty(opts.E)
                [~, E, Pe, Ph, ~, ~] = obj.get_fields(Vbias);
            else
                E = opts.E;
                E_abs = abs(E);
                alpha = obj.ionization.alpha_n(E_abs);
                beta = obj.ionization.alpha_p(E_abs);
            l_e = obj.ionization.dead_space_length(E, carrier="electron", Eg=obj.dead_space_Eg);
            l_h = obj.ionization.dead_space_length(E, carrier="hole", Eg=obj.dead_space_Eg);
                [Pe, Ph] = obj.trigger.solve(E, alpha, beta, obj.grid.x, l_e=l_e, l_h=l_h);
            end

            x = obj.grid.x;
            J_total = zeros(size(x));
            for i = 1:obj.current.num_components
                comp = obj.current.get_component(i);
                J_total = J_total + comp.compute(x, abs(E));
            end

            q_val = core.Constants.Q;
            I_primary = trapz(x, J_total) * obj.detector_area;

            M = obj.compute_multiplication(E);
            I_dark = I_primary * M;

            dc.J_total = J_total;
            dc.I_dark = I_dark;
            dc.DCR = abs(I_dark);
            dc.Pe = Pe;
            dc.Ph = Ph;
            dc.E = E;
            dc.M = M;
        end

        % ---- Self-consistent PIC ----

        function loop = build_self_consistent(obj, Vbias, opts)
            arguments
                obj
                Vbias (1,1) double
                opts.Rq (1,1) double = 1e5
                opts.Cspad (1,1) double = 1e-15
                opts.Vbr (1,1) double = 0.0
            end
            obj.get_fields(Vbias);
            obj.mesh = self_consistent.ParticleMesh(obj.grid);
            mat = [];
            if obj.materials.isKey(obj.transport_material)
                mat = obj.materials(obj.transport_material);
            end
            obj.transport = transport.DriftDiffusion(mat);
            obj.circuit = self_consistent.CircuitSolver( ...
                "Vbias", Vbias, "Rq", opts.Rq, "Cspad", opts.Cspad, "Vbr", opts.Vbr);

            init_phi = linspace(0, Vbias, obj.grid.N)';

            obj.loop = self_consistent.SelfConsistentLoop( ...
                obj.grid, obj.device.doping, obj.poisson_service.poisson, ...
                obj.mesh, obj.transport, obj.ionization, obj.circuit, ...
                "dt", 1e-15, "init_phi", init_phi);
            loop = obj.loop;
        end

        function history = run_pic(obj, N_steps, inject_x)
            arguments
                obj
                N_steps (1,1) double
                inject_x (1,1) double = []
            end
            if isempty(obj.loop)
                error("Call build_self_consistent() first.");
            end
            if ~isempty(inject_x)
                obj.loop.inject_carrier(inject_x);
            end
            history = obj.loop.run(N_steps);
        end
    end

    methods (Access = private)
        function phi_guess = continuation_guess(obj, Vtarget)
            phi_guess = [];
            all_keys = obj.field_cache.keys;
            if isempty(all_keys)
                return;
            end
            [~, idx] = min(abs(all_keys - Vtarget));
            nearest = all_keys(idx);
            step_size = 0.1;
            step = step_size * sign(Vtarget - nearest);
            if step == 0, step = -step_size; end

            cached = obj.field_cache.get(nearest);
            phi_guess = cached{1};
            V = nearest;
            while abs(V - Vtarget) > 0.01
                V = V + step;
                if (step > 0 && V > Vtarget) || (step < 0 && V < Vtarget)
                    V = Vtarget;
                end
                try
                    [phi_guess, ~] = obj.poisson_service.solve(V, guess=phi_guess);
                catch
                    break;
                end
            end
        end
    end
end
