data_dir = fullfile(fileparts(mfilename("fullpath")), "data");
dat = utils.Loaders.load_all(data_dir);
materials_map = dat.materials;

absorption_data = dat.absorption;
for i = 1:length(absorption_data)
    matName = absorption_data(i).material;
    if materials_map.isKey(matName)
        m = materials_map(matName);
        m.set_absorption(absorption_data(i));
        materials_map(matName) = m;
    end
end

n_layers = length(dat.device.layers);
layer_cells = cell(n_layers, 1);
for i = 1:n_layers
    l = dat.device.layers(i);
    layer_cells{i} = core.Layer(l.thickness, ...
        "doping_type", l.doping_type, "doping_A", l.doping_A, ...
        "material", l.material, "name", l.name);
end
layers_array = [layer_cells{:}];

dev = core.Device(layers_array, materials_map, "no_of_nodes", dat.device.nx);
sim = simulator.SPADSimulator(dev, "detector_area", 1e-8);
x = sim.grid.x;

Vbr = sim.find_breakdown('V_start', 0, 'V_max', 200, 'V_step', 1.0);
fprintf('=== KEY COMPARISON VALUES ===\n');
fprintf('Vbr = %.1f V\n', Vbr);

[~, E, ~, ~, ~, xr] = sim.get_fields(Vbr);
[E_peak, idx_peak] = max(abs(E));
fprintf('E_peak = %.4e V/cm at x = %.3f um\n', E_peak, x(idx_peak)*1e4);

dc = sim.compute_dark_current(Vbr);
M_val = max(dc.M, 1);
fprintf('I_dark(primary, no M) = %.4e A\n', dc.I_dark / M_val);
fprintf('M at Vbr = %.1e\n', M_val);

% Current decomposition at Vex=0 and Vex=2
for vex = [0, 2]
    vb = Vbr + vex;
    [~, Ev] = sim.get_fields(vb);
    E_abs_v = abs(Ev);
    J_srh = zeros(size(x)); J_btbt = zeros(size(x)); J_tat = zeros(size(x));
    for i = 1:sim.current.num_components
        comp = sim.current.get_component(i);
        J_comp = comp.compute(x, E_abs_v);
        n = comp.get_name();
        if n == "SRH"
            J_srh = J_srh + J_comp;
        elseif n == "BTBT"
            J_btbt = J_btbt + J_comp;
        elseif n == "TAT"
            J_tat = J_tat + J_comp;
        end
    end
    area = sim.detector_area;
    fprintf('Vex=%.0f: SRH=%.4e A, BTBT=%.4e A, TAT=%.4e A\n', vex, ...
        trapz(x, J_srh)*area, trapz(x, J_btbt)*area, trapz(x, J_tat)*area);
end

% Trigger probabilities
for vex = [0, 1, 2, 3, 5]
    vb = Vbr + vex;
    [~, Ev, ~, ~, ~, ~] = sim.get_fields(vb);
    alpha = sim.ionization.effective_alpha_n(abs(Ev), 'Eg', 1.35);
    beta = sim.ionization.effective_alpha_p(abs(Ev), 'Eg', 1.35);
    l_e = sim.ionization.dead_space_length(Ev, carrier="electron", Eg=1.35);
    l_h = sim.ionization.dead_space_length(Ev, carrier="hole", Eg=1.35);
    [Pe_arr, Ph_arr] = sim.trigger.solve(Ev, alpha, beta, x, l_e=l_e, l_h=l_h);
    Ptr_arr = Pe_arr + Ph_arr - Pe_arr .* Ph_arr;
    fprintf('Vex=%.0f: Pe_max=%.4f Ph_max=%.4f Ptr_max=%.4f\n', vex, max(Pe_arr), max(Ph_arr), max(Ptr_arr));
end

% Multiplication (electron-initiated, McIntyre-like)
for v = [30, 40, 50, 54, 56, 58]
    if v >= Vbr, continue; end
    [~, Ev] = sim.get_fields(v);
    Mv = sim.compute_multiplication(Ev);
    fprintf('M(%.0fV) = %.2f\n', v, Mv);
end

% Ionization coefficients
fprintf('\n--- Ionization Coefficients ---\n');
for E_val = [2e5, 3e5, 4e5, 5e5, 6e5, 7e5, 8e5]
    an = sim.ionization.effective_alpha_n(E_val, 'Eg', 1.35);
    ap = sim.ionization.effective_alpha_p(E_val, 'Eg', 1.35);
    fprintf('E=%.0e: alpha_n=%.2e alpha_p=%.2e ratio=%.3f\n', E_val, an, ap, an/ap);
end

% PDE
fprintf('\n--- PDE ---\n');
for wl = [1310e-9, 1550e-9]
    pde_val = sim.pde_model.compute(sim, Vbr, wl);
    fprintf('PDE at %.0fnm = %.2f%%\n', wl*1e9, pde_val*100);
end

fprintf('\n=== DONE ===\n');
