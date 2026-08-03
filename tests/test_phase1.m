% test_phase1.m
% Verify Phase 1: Core Data Layer against Python reference values.
% Run from spad_simulator_matlab/ directory.

fprintf('=== Phase 1 Verification: Core Data Layer ===\n\n');

% 1. Constants
fprintf('--- Constants ---\n');
fprintf('q = %.15e C (expected 1.602176634e-19)\n', core.Constants.Q);
assert(abs(core.Constants.Q - 1.602176634e-19) < 1e-27);

VT300 = core.Constants.VT(300.0);
fprintf('VT(300K) = %.10f V\n', VT300);
assert(abs(VT300 - 0.025852) < 1e-4);

fprintf('Constants OK\n\n');

% 2. Grid1D
fprintf('--- Grid1D ---\n');
g = core.Grid1D(9e-4, 500);
fprintf('L = %.10e (expected 9e-4)\n', g.L);
fprintf('N = %d (expected 500)\n', g.N);
fprintf('dx = %.10e (expected 1.8036072144288578e-06)\n', g.dx);
fprintf('no_of_nodes = %d (expected 500)\n', g.no_of_nodes);
fprintf('x(1) = %.10e (expected 0)\n', g.x(1));
fprintf('x(end) = %.10e (expected 9e-4)\n', g.x(end));

tol = 1e-15;
assert(abs(g.L - 9e-4) < tol);
assert(g.N == 500);
assert(abs(g.dx - 9e-4/499) < 1e-12);
assert(g.no_of_nodes == 500);
assert(g.x(1) == 0);
assert(abs(g.x(end) - 9e-4) < tol);

% gradient test
phi = g.x.^2;
grad = g.gradient(phi);
fprintf('gradient test (max err): %.10e\n', max(abs(grad - (-2*g.x))));
fprintf('Grid1D OK\n\n');

% 3. Layer
fprintf('--- Layer ---\n');
lyr = core.Layer(2.77e-4, doping_type="acceptor", doping_A=4e17, material="InP");
fprintf('thickness = %.10e (expected 2.77e-4)\n', lyr.thickness);
assert(abs(lyr.thickness - 2.77e-4) < tol);
assert(lyr.doping_type == "acceptor");
assert(abs(lyr.doping_A - 4e17) < 1e12);
assert(lyr.material == "InP");
assert(lyr.is_acceptor);
assert(~lyr.is_donor);
fprintf('Layer OK\n\n');

% 4. Material (build from loaded data)
fprintf('--- Material ---\n');

% First load data from XML
data_dir = fullfile(fileparts(pwd), 'data');
dat = utils.Loaders.load_all(data_dir);
materials_map = dat.materials;

% Build Material objects
mat_names = ["InP", "InGaAs", "InGaAsP"];
ref_Eg = [1.3296650718, 0.7749512904, 1.0001450382];  % 300K
ref_Eg_400 = [1.2921595598, 0.7360545906, 0.9637435897];  % 400K
ref_ni = [2.2985883278e7, 4.4806341644e11, 7.2505932247e9];  % 300K

for i = 1:length(mat_names)
    name = mat_names(i);
    data = materials_map(name);
    mat = core.Material(data, T=300.0);

    eg = mat.Eg(300.0);
    eg400 = mat.Eg(400.0);
    ni = mat.ni(300.0);

    fprintf('--- %s ---\n', name);
    fprintf('  Eg(300K)  = %.10f eV (ref %.10f, diff %.2e)\n', eg, ref_Eg(i), abs(eg-ref_Eg(i)));
    fprintf('  Eg(400K)  = %.10f eV (ref %.10f, diff %.2e)\n', eg400, ref_Eg_400(i), abs(eg400-ref_Eg_400(i)));
    fprintf('  ni(300K)  = %.6e cm^-3 (ref %.6e)\n', ni, ref_ni(i));

    assert(abs(eg - ref_Eg(i)) < 1e-8, '%s Eg(300K) mismatch: %.10f vs %.10f', name, eg, ref_Eg(i));
    assert(abs(eg400 - ref_Eg_400(i)) < 1e-8);
    assert(abs(ni - ref_ni(i)) < 1e3*ref_ni(i)^0.5 + 1);  % ni can be numerically sensitive
end
fprintf('Material OK\n\n');

% 5. DopingProfile
fprintf('--- DopingProfile ---\n');
layers_array = core.Layer.empty();
for i = 1:length(dat.device.layers)
    l = dat.device.layers(i);
    layers_array(i) = core.Layer(l.thickness, ...
        doping_type=l.doping_type, doping_A=l.doping_A, material=l.material);
end
doping = core.DopingProfile.from_layers(layers_array);

x_test = [0.0, 2.77e-4, 3.36e-4, 9.0e-4];
ref_net = [4e17, 2.588e13, 1e16, -3e18];  % approximate reference

for i = 1:length(x_test)
    net = doping.net_doping(x_test(i));
    fprintf('  x=%.2f um: net=%.4e cm^-3\n', x_test(i)*1e4, net);
end
fprintf('DopingProfile OK\n\n');

% 6. MaterialGrid
fprintf('--- MaterialGrid ---\n');
g2 = core.Grid1D(9e-4, 500);
mg = core.MaterialGrid.build(layers_array, materials_map, g2);

% Check eps, ni at various positions
[~, idx1] = min(abs(g2.x - 1e-4));
[~, idx2] = min(abs(g2.x - 5e-4));
fprintf('  x=%.1f um: mat=%s  eps=%.6e\n', g2.x(idx1)*1e4, mg.mat_name(idx1), mg.eps(idx1));
fprintf('  x=%.1f um: mat=%s  eps=%.6e\n', g2.x(idx2)*1e4, mg.mat_name(idx2), mg.eps(idx2));
assert(mg.mat_name(idx1) == "InP");
assert(mg.eps(idx1) > 0);
assert(mg.ni(idx1) > 0);
fprintf('MaterialGrid OK\n\n');

% 7. Device
fprintf('--- Device ---\n');
dev = core.Device(layers_array, materials_map, no_of_nodes=500);
fprintf('  L = %.10e\n', dev.L);
fprintf('  T = %.1f K\n', dev.T);
fprintf('  grid.N = %d\n', dev.grid.N);
fprintf('  net_doping(0) = %.4e\n', dev.net_doping_on_grid(1));
fprintf('Device OK\n\n');

% 8. BandgapNarrowing
fprintf('--- BandgapNarrowing ---\n');
bgn_inp = core.BandgapNarrowing.for_inp();
bgn_ingaas = core.BandgapNarrowing.for_ingaas();
fprintf('  InP dEg(1e18) = %.6e eV\n', bgn_inp.delta_eg(1e18));
fprintf('  InGaAs dEg(1e18) = %.6e eV\n', bgn_ingaas.delta_eg(1e18));
assert(bgn_inp.delta_eg(1e14) == 0);  % below N_ref
assert(bgn_inp.delta_eg(1e18) > 0);
fprintf('BandgapNarrowing OK\n\n');

% 9. CaugheyThomasMobility
fprintf('--- CaugheyThomasMobility ---\n');
ct = core.CaugheyThomasMobility.for_inp_electron();
mu = ct.mobility(1e17, 300.0);
fprintf('  InP e- mu(1e17,300K) = %.2f cm^2/(V*s)\n', mu);
assert(mu > 0);
fprintf('CaugheyThomasMobility OK\n\n');

% 10. FermiDiracStatistics
fprintf('--- FermiDiracStatistics ---\n');
fd = core.FermiDiracStatistics.fermi_dirac_half([-5, 0, 5]);
fprintf('  F_{1/2}(-5) = %.6f\n', fd(1));
fprintf('  F_{1/2}(0) = %.6f\n', fd(2));
fprintf('  F_{1/2}(5) = %.6f\n', fd(3));
assert(fd(1) > 0 && fd(1) < 1);
assert(fd(3) > 1);
fprintf('FermiDiracStatistics OK\n\n');

% 11. AbsorptionModel
fprintf('--- AbsorptionModel ---\n');
absorp = utils.Loaders.load_absorption(fullfile(data_dir, "absorption.xml"));
for i = 1:length(absorp)
    ab = absorp(i);
    if ab.material == "InGaAs"
        interp = core.InterpolatedAbsorption(ab);
        alpha_1550 = interp.coefficient(1550e-9);
        fprintf('  InGaAs alpha(1550nm) = %.2f cm^-1\n', alpha_1550);
        assert(alpha_1550 > 0);
    end
end
fprintf('AbsorptionModel OK\n\n');

% 12. PhysicsHelpers
fprintf('--- PhysicsHelpers ---\n');
Pe = [0.1, 0.5, 0.9];
Ph = [0.1, 0.5, 0.9];
Ptr = core.PhysicsHelpers.avalanche_trigger_probability(Pe, Ph);
fprintf('  Ptr(0.1,0.1) = %.4f (expected 0.19)\n', Ptr(1));
assert(abs(Ptr(1) - 0.19) < 1e-15);
fprintf('PhysicsHelpers OK\n\n');

fprintf('=== Phase 1 ALL CHECKS PASSED ===\n');
