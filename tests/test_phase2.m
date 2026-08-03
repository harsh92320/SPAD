% test_phase2.m
% Verify Phase 2: Poisson Solver against Python reference values.
% Run from spad_simulator_matlab/ directory.

fprintf('=== Phase 2 Verification: Poisson Solver ===\n\n');

% Load device from XML
data_dir = fullfile(fileparts(pwd), 'data');
dat = utils.Loaders.load_all(data_dir);
materials_map = dat.materials;

% Build layers
n = length(dat.device.layers);
layers_array = core.Layer.empty();
for i = 1:n
    l = dat.device.layers(i);
    layers_array(i) = core.Layer(l.thickness, ...
        doping_type=l.doping_type, doping_A=l.doping_A, material=l.material);
end

L_total = sum([layers_array.thickness]);
fprintf('Total device length: %.6f cm (%.2f um)\n', L_total, L_total*1e4);

% Build grid, doping, material grid
grid = core.Grid1D(L_total, dat.device.nx);
doping = core.DopingProfile.from_layers(layers_array);
mg = core.MaterialGrid.build(layers_array, materials_map, grid);

% 1. Constructor validation
fprintf('\n--- PoissonSolver constructor ---\n');
solver = poisson.PoissonSolver(grid, dat.device.temperature, doping, mg.eps, mg.ni, ...
    tol=5e-4, max_iter=300);
fprintf('tol = %.2e, max_iter = %d\n', solver.tol, solver.max_iter);
assert(abs(solver.tol - 5e-4) < 1e-12);
assert(solver.max_iter == 300);
fprintf('Constructor OK\n');

% 2. Contact bias at V=0 (thermal equilibrium)
fprintf('\n--- Contact bias (V=0) ---\n');
% Need to check the computed phi values directly
[phi, info] = solver.solve(0.0);
fprintf('Converged: %d, iterations: %d\n', info.converged, info.iterations);
fprintf('phi(0) = %.10f (Python ref: -0.6095862804)\n', phi(1));
fprintf('phi(end) = %.10f (Python ref: 0.6616755529)\n', phi(end));

% Check against Python golden values
assert(info.converged, 'Poisson solver did not converge at V=0');
assert(abs(phi(1) - (-0.6095862804)) < 1e-6, ...
    'phi(0) mismatch: %.10f vs -0.6095862804', phi(1));
assert(abs(phi(end) - 0.6616755529) < 1e-6, ...
    'phi(end) mismatch: %.10f vs 0.6616755529', phi(end));
fprintf('Contact bias OK\n');

% 3. Electric field at V=0
fprintf('\n--- Electric field (V=0) ---\n');
E = grid.gradient(phi);
fprintf('E_peak = %.6e (Python ref: 4.585331e+04)\n', max(abs(E)));
fprintf('E(1) = %.6e\n', E(1));
fprintf('E(end) = %.6e\n', E(end));

tol_E = 1e-2 * max(abs(E));
assert(abs(max(abs(E)) - 4.585331e+04) < tol_E, ...
    'E_peak mismatch: %.6e vs 4.585331e+04', max(abs(E)));
fprintf('Electric field OK\n');

% 4. Solve at V=-2 (small reverse bias)
fprintf('\n--- Poisson solve at V=-2 ---\n');
[phi2, info2] = solver.solve(-2.0);
E2 = grid.gradient(phi2);
fprintf('Converged: %d, iterations: %d\n', info2.converged, info2.iterations);
fprintf('phi(0) = %.10f (ref: -0.6095862804)\n', phi2(1));
fprintf('phi(end) = %.10f (ref: -1.3383244471)\n', phi2(end));
fprintf('E_peak = %.6e (ref: 2.164627e+05)\n', max(abs(E2)));

assert(info2.converged, 'Poisson solver did not converge at V=-2');
assert(abs(phi2(1) - (-0.6095862804)) < 1e-6);
assert(abs(phi2(end) - (-1.3383244471)) < 1e-6);
fprintf('V=-2 solve OK\n');

% 5. DepletionWidth extraction
fprintf('\n--- DepletionWidth ---\n');
depletion = poisson.DepletionWidth(grid);
[xl, xr, W] = depletion.from_field(E);
fprintf('At V=0: xl=%.4f um, xr=%.4f um, W=%.4f um\n', xl*1e4, xr*1e4, W*1e4);
assert(W > 0);
assert(xr >= xl);
fprintf('DepletionWidth OK\n');

% 6. PoissonService facade
fprintf('\n--- PoissonService ---\n');
service = poisson.PoissonService(solver, grid, depletion);
[phi_svc, E_svc, info_svc] = service.solve(0.0);
fprintf('Service phi(0) = %.10f\n', phi_svc(1));
assert(abs(phi_svc(1) - phi(1)) < 1e-12);
fprintf('PoissonService OK\n');

fprintf('\n=== Phase 2 ALL CHECKS PASSED ===\n');
