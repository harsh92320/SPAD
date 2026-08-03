fprintf('=== Phase 3–5 Integration Test: Avalanche + Transport + PIC + Simulator ===\n\n');

data_dir = fullfile(fileparts(pwd), 'data');
dat = utils.Loaders.load_all(data_dir);
materials_map = dat.materials;

n = length(dat.device.layers);
layers_array = core.Layer.empty();
for i = 1:n
    l = dat.device.layers(i);
    layers_array(i) = core.Layer(l.thickness, ...
        doping_type=l.doping_type, doping_A=l.doping_A, material=l.material);
end
L_total = sum([layers_array.thickness]);

fprintf('Total device length: %.6f cm (%.2f um)\n', L_total, L_total*1e4);

%% --- Ionization Model ---
fprintf('\n=== 1. Ionization Model ===\n');
mat_inp = materials_map("InP");
ion = avalanche.VanOverstraetenDeManCoefficients(mat_inp, "T", 300.0);

E_test = [1e5, 3e5, 5e5, 1e6];
fprintf('  VanOverstraetenDeMan:\n');
for k = 1:length(E_test)
    a = ion.alpha_n(E_test(k));
    b = ion.alpha_p(E_test(k));
    fprintf('    E=%.1e V/cm: alpha=%.4e, beta=%.4e\n', E_test(k), a, b);
end

% Okuto-Crowell for comparison
ion_oc = avalanche.OkutoCrowellModel("T", 300.0);
fprintf('  OkutoCrowell:\n');
for k = 1:length(E_test)
    a = ion_oc.alpha_n(E_test(k));
    b = ion_oc.alpha_p(E_test(k));
    fprintf('    E=%.1e V/cm: alpha=%.4e, beta=%.4e\n', E_test(k), a, b);
end

a_eff = ion.effective_alpha_n(E_test, "Eg", 1.35);
b_eff = ion.effective_alpha_p(E_test, "Eg", 1.35);
fprintf('  Effective (dead-space):\n');
for k = 1:length(E_test)
    fprintf('    E=%.1e V/cm: alpha_eff=%.4e, beta_eff=%.4e\n', E_test(k), a_eff(k), b_eff(k));
end

%% --- Trigger Solver ---
fprintf('\n=== 2. Trigger Solver ===\n');
grid = core.Grid1D(L_total, 200);
trigger = avalanche.TriggerSolver(grid);

E_uniform = 3e5 * ones(grid.no_of_nodes, 1);
alpha_test = 1e4 * ones(grid.no_of_nodes, 1);
beta_test = 1e3 * ones(grid.no_of_nodes, 1);
[Pe, Ph] = trigger.solve(E_uniform, alpha_test, beta_test, grid.x, [], [], "field_threshold", 0);
fprintf('  Uniform E=3e5: Pe_max=%.4f, Ph_max=%.4f\n', max(Pe), max(Ph));
assert(all(Pe >= 0) && all(Pe <= 1 + 1e-10), 'Pe must be in [0,1]');
assert(all(Ph >= 0) && all(Ph <= 1 + 1e-10), 'Ph must be in [0,1]');

%% --- Multiplication Solver ---
fprintf('\n=== 3. Multiplication Solver ===\n');
mult = avalanche.MultiplicationSolver();
M = mult.compute(E_uniform, alpha_test, beta_test, grid.x);
fprintf('  Uniform E=3e5: M=%.4f\n', M);

%% --- Current Components ---
fprintf('\n=== 4. Current Components ===\n');
T = 300.0;
grid_fine = core.Grid1D(L_total, 500);
doping = core.DopingProfile.from_layers(layers_array);
mg = core.MaterialGrid.build(layers_array, materials_map, grid_fine);

% Poisson for field
solver = poisson.PoissonSolver(grid_fine, T, doping, mg.eps, mg.ni);
[phi, ~] = solver.solve(0.0);
E = grid_fine.gradient(phi);
F = abs(E);

srh = avalanche.SRHCurrent("mat_name_grid", mg.mat_name, "materials", materials_map, "T", T);
J_srh = srh.compute(grid_fine.x, F);
fprintf('  SRH J_total = %.6e A/cm^2\n', trapz(grid_fine.x, J_srh));

btbt = avalanche.BTBTCurrent("Eg_mulp", mat_inp.Eg(), "mc_mulp", mat_inp.mc, "mh_mulp", mat_inp.mh, "T", T);
J_btbt = btbt.compute(grid_fine.x, F);
fprintf('  BTBT J_total = %.6e A/cm^2\n', trapz(grid_fine.x, J_btbt));

tat = avalanche.TATCurrent("mat_name_grid", mg.mat_name, "materials", materials_map, "N_T", 1e12, "T", T);
J_tat = tat.compute(grid_fine.x, F);
fprintf('  TAT J_total = %.6e A/cm^2\n', trapz(grid_fine.x, J_tat));

%% --- Breakdown Criterion ---
fprintf('\n=== 5. Breakdown Criterion ===\n');
crit = avalanche.CurrentRiseCriterion();
[triggered, info] = crit.check(0.0, phi, E);
fprintf('  V=0V: triggered=%d, info available=%d\n', triggered, isstruct(info));

%% --- Excess Noise ---
fprintf('\n=== 6. Excess Noise ===\n');
en = avalanche.ExcessNoiseModel();
for M_test = [2, 5, 10, 20]
    F_en = en.compute(M_test);
    fprintf('  M=%d: F=%.4f\n', M_test, F_en);
end

%% --- Afterpulsing ---
fprintf('\n=== 7. Afterpulsing ===\n');
ap = avalanche.AfterpulsingModel();
P_1us = ap.compute(1e-6);
fprintf('  P_ap(1 us) = %.4f%%\n', P_1us * 100);
assert(P_1us > 0 && P_1us < 1, 'Afterpulsing probability out of range');

%% --- Dark Current Model ---
fprintf('\n=== 8. Dark Current Model ===\n');
dc_model = avalanche.DarkCurrentModel();
composite = avalanche.CompositeCurrent();
composite.add(srh);
composite.add(btbt);
J_total = composite.compute(grid_fine.x, F);
I_dark = trapz(grid_fine.x, J_total) * 1e-6;
fprintf('  Dark current (1e-6 cm^2): %.6e A\n', I_dark);

%% --- PDE Model ---
fprintf('\n=== 9. PDE Model ===\n');
x_abs_start = 0.0; x_abs_stop = 0.0;
x_acc = 0.0;
for i = 1:length(layers_array)
    if layers_array(i).material == "InGaAs"
        x_abs_start = x_acc;
        x_abs_stop = x_acc + layers_array(i).thickness;
        break;
    end
    x_acc = x_acc + layers_array(i).thickness;
end
pde = avalanche.PDEModel(grid_fine.x, x_abs_start, x_abs_stop, materials_map);
fprintf('  Absorber: [%.4f, %.4f] um\n', x_abs_start*1e4, x_abs_stop*1e4);
assert(pde.reflectivity >= 0 && pde.reflectivity <= 1);

%% --- Drift-Diffusion ---
fprintf('\n=== 10. Drift-Diffusion ===\n');
mat = materials_map("InP");
dd = transport.DriftDiffusion(mat);
v_e = dd.drift_velocity(1e5, "electron");
v_h = dd.drift_velocity(1e5, "hole");
D_e = dd.diffusion_coefficient(1e5, "electron");
fprintf('  v_drift(e-, 1e5 V/cm) = %.2e cm/s\n', v_e);
fprintf('  v_drift(h+, 1e5 V/cm) = %.2e cm/s\n', v_h);
fprintf('  D(e-, 1e5 V/cm) = %.2e cm^2/s\n', D_e);

%% --- Continuum Solver ---
fprintf('\n=== 11. Continuum Solver ===\n');
cont = transport.ContinuumSolver(grid_fine, doping, mg, "T", T);
result_eq = cont.solve(0.0);
fprintf('  phi(0) = %.6f, phi(end) = %.6f\n', result_eq.phi(1), result_eq.phi(end));
fprintf('  n(0) = %.4e, p(0) = %.4e\n', result_eq.n(1), result_eq.p(1));
assert(length(result_eq.phi) == grid_fine.no_of_nodes);

%% --- Particle Mesh ---
fprintf('\n=== 12. Particle Mesh ===\n');
pm = self_consistent.ParticleMesh(grid_fine);
c1 = self_consistent.Carrier("x", 1e-4, "typ", "electron");
c2 = self_consistent.Carrier("x", 2e-4, "typ", "hole");
carriers = [c1; c2];
rho = pm.deposit_charge(carriers);
fprintf('  Charge deposited: sum(rho*dx) = %.6e\n', sum(rho) * grid_fine.dx);
assert(abs(sum(rho)) < 1e-20, 'Net charge should sum to zero');

%% --- Circuit Solver ---
fprintf('\n=== 13. Circuit Solver ===\n');
circ = self_consistent.CircuitSolver("Vbias", 50.0, "Rq", 1e5, "Cspad", 1e-15, "Vbr", 40.0);
fprintf('  tau = %.2e s, Vex = %.2f V, quenched=%d\n', circ.tau, circ.Vex, circ.is_quenched);
assert(circ.Vspad == 50.0);
circ.update(1e-5, 1e-12);
fprintf('  After update: Vspad = %.6f V\n', circ.Vspad);
assert(circ.Vspad < 50.0, 'Vspad should drop after avalanche current');

%% --- Device Assembly via SPADSimulator ---
fprintf('\n=== 14. SPADSimulator End-to-End ===\n');
dev = core.Device(layers_array, materials_map, "no_of_nodes", 500);
sim = simulator.SPADSimulator(dev, "detector_area", 1e-6);
fprintf('  Simulator created: grid.N=%d, T=%.0fK\n', sim.grid.N, sim.T);

[phi, E, Pe, Ph, xl, xr] = sim.get_fields(0.0);
fprintf('  get_fields(V=0): phi(0)=%.6f, phi(end)=%.6f\n', phi(1), phi(end));
fprintf('  E_peak=%.4e, xl=%.2f um, xr=%.2f um\n', max(abs(E)), xl*1e4, xr*1e4);
assert(length(phi) == 500);

[phi2, E2, info2] = sim.solve_poisson(-2.0);
fprintf('  solve_poisson(V=-2): phi(0)=%.6f, phi(end)=%.6f\n', phi2(1), phi2(end));

fprintf('\n=== Phase 3–5 ALL CHECKS PASSED ===\n');
