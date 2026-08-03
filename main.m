%% InGaAs/InP SAGCM SPAD Simulator — MATLAB edition
fprintf('=== SPAD Simulator (MATLAB) ===\n\n');
tic;

plot_dir = fullfile(fileparts(mfilename("fullpath")), "plots", "spad");
if ~isfolder(plot_dir), mkdir(plot_dir); end

%% 1. Load data & build device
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
L_total = sum([layers_array.thickness]);

dev = core.Device(layers_array, materials_map, "no_of_nodes", dat.device.nx);
sim = simulator.SPADSimulator(dev, "detector_area", 4.91e-6);
x = sim.grid.x;
fprintf('Simulator built: grid.N=%d, T=%.0fK\n', sim.grid.N, sim.T);

%% 2. Find breakdown
Vbr = sim.find_breakdown("V_start", 0, "V_max", 150, "V_step", 1.0);
fprintf('Vbr = %.1f V\n', Vbr);

%% 3. Helper: rebuild simulator at temperature T
build_sim_at_temp = @(T) build_simulator_at_T(dat, layers_array, T);

%% ====================================================================
%  PLOT 1: Electric Field vs Depth
%  ====================================================================
fprintf('\n--- Plot: Electric Field ---\n');
Vex_vals = [-5, -2, 0, 1, 2, 3, 5];
E_list = {}; V_field = [];
for k = 1:length(Vex_vals)
    Vb = Vbr + Vex_vals(k);
    if Vb <= 0, continue; end
    try
        [~, E_k, ~] = sim.get_fields(Vb);
        E_list{end+1} = E_k;
        V_field(end+1) = Vb;
    catch
    end
end
layer_bounds_um = [];
x_acc = 0;
for i = 1:length(layers_array)
    x_acc = x_acc + layers_array(i).thickness;
    layer_bounds_um(end+1) = x_acc * 1e4;
end
layer_bounds_um(end) = [];
layer_names_list = {"p+ Contact", "Multiplication", "Charge Sheet", "Grading", "Absorber", "n- Buffer", "n+ Substrate"};
fig = plot.PlotUtils.electric_field(x, E_list, V_field, "Vbr", Vbr, "layer_bounds_um", layer_bounds_um, "layer_names", layer_names_list);
plot.PlotUtils.save_fig(fig, "electric_field.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 2: P_trigger (electron) vs x
%  ====================================================================
fprintf('--- Plot: P_trigger vs x ---\n');
Pe_list = {}; Ph_list = {}; V_trig = [];
for k = 1:length(Vex_vals)
    Vb = Vbr + Vex_vals(k);
    if Vb <= 0, continue; end
    try
        [Pe_k, Ph_k, ~] = sim.solve_trigger(Vb);
        Pe_list{end+1} = Pe_k;
        Ph_list{end+1} = Ph_k;
        V_trig(end+1) = Vb;
    catch
    end
end
layer_bounds_um = cumsum([layers_array.thickness]) * 1e4;
layer_names_arr = {layers_array.name};

fig = figure("Visible", "off");
tiledlayout(2,2);

nexttile;
hold on;
for k = 1:length(Pe_list)
    plot(x * 1e4, Pe_list{k}, "LineWidth", 1.5, ...
        "DisplayName", sprintf("V_{ex}=%.0fV", V_trig(k)-Vbr));
end
for b = 1:length(layer_bounds_um)-1
    xline(layer_bounds_um(b), "--", "Color", [0.5 0.5 0.5], "LineWidth", 0.5, "HandleVisibility", "off");
end
xlabel("Depth (\mum)"); ylabel("P_e");
title("Electron Trigger Probability");
legend("Location", "best"); grid on; hold off;

nexttile;
hold on;
for k = 1:length(Ph_list)
    plot(x * 1e4, Ph_list{k}, "LineWidth", 1.5, ...
        "DisplayName", sprintf("V_{ex}=%.0fV", V_trig(k)-Vbr));
end
for b = 1:length(layer_bounds_um)-1
    xline(layer_bounds_um(b), "--", "Color", [0.5 0.5 0.5], "LineWidth", 0.5, "HandleVisibility", "off");
end
xlabel("Depth (\mum)"); ylabel("P_h");
title("Hole Trigger Probability");
legend("Location", "best"); grid on; hold off;

nexttile;
hold on;
Ptr_list = {};
for k = 1:length(Pe_list)
    Ptr_k = Pe_list{k} + Ph_list{k} - Pe_list{k} .* Ph_list{k};
    Ptr_list{end+1} = Ptr_k;
    plot(x * 1e4, Ptr_k, "LineWidth", 1.5, ...
        "DisplayName", sprintf("V_{ex}=%.0fV", V_trig(k)-Vbr));
end
for b = 1:length(layer_bounds_um)-1
    xline(layer_bounds_um(b), "--", "Color", [0.5 0.5 0.5], "LineWidth", 0.5, "HandleVisibility", "off");
end
xlabel("Depth (\mum)"); ylabel("P_{trigger}");
title("Combined P_{trigger} = P_e + P_h - P_eP_h");
legend("Location", "best"); grid on; hold off;

nexttile;
hold on;
colors = lines(length(Ptr_list));
for k = 1:length(Ptr_list)
    Ptr_k = Ptr_list{k};
    idx_abs = find_intrinsic(layers_array, "InGaAs");
    x_abs_start_k = sum([layers_array(1:idx_abs-1).thickness]) * 1e4;
    x_abs_end_k = x_abs_start_k + layers_array(idx_abs).thickness * 1e4;
    in_abs = (x*1e4 >= x_abs_start_k) & (x*1e4 <= x_abs_end_k);
    if any(in_abs)
        area(x(in_abs) * 1e4, Ptr_k(in_abs), "FaceColor", colors(k,:), ...
            "FaceAlpha", 0.3, "EdgeColor", colors(k,:), "LineWidth", 1.5, ...
            "DisplayName", sprintf("V_{ex}=%.0fV", V_trig(k)-Vbr));
    end
end
for b = 1:length(layer_bounds_um)-1
    xline(layer_bounds_um(b), "--", "Color", [0.5 0.5 0.5], "LineWidth", 0.5, "HandleVisibility", "off");
end
xlabel("Depth (\mum)"); ylabel("P_{trigger}");
title("Trigger Probability in Absorber Region");
legend("Location", "best"); grid on; hold off;

plot.PlotUtils.save_fig(fig, "ptrigger_vs_x.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 3: IV Characteristic (dark + light)
%  ====================================================================
fprintf('--- Plot: IV (dark + light) ---\n');
V_abs_sweep = linspace(0, Vbr + 5, 31);
I_dark_iv = NaN(size(V_abs_sweep));
I_light_iv = NaN(size(V_abs_sweep));

wl = 1550e-9;
h_planck = 6.62607015e-34;
c_light = 2.998e8;
E_photon = h_planck * c_light / wl;

try
    mat_ingaas = materials_map("InGaAs");
    alpha_opt = mat_ingaas.absorption_coefficient(wl);
catch
    alpha_opt = 7500;
end

[~, absorber] = sim.pde_model.find_absorber(layers_array, "InGaAs");

x_abs_start = x(1);
for ii = 1:length(layers_array)
    if layers_array(ii).material == "InGaAs"
        x_abs_start = sum([layers_array(1:ii-1).thickness]);
        break;
    end
end

for k = 1:length(V_abs_sweep)
    Vb = V_abs_sweep(k);
    if Vb <= 0, continue; end
    try
        [~, E_k, ~, ~, ~, xr] = sim.get_fields(Vb);
        dc = sim.compute_dark_current(Vb, "E", E_k);
        I_dark_iv(k) = dc.DCR;
        M_k = max(dc.M, 1);

        L_abs = collection_width(E_k, x, x_abs_start, absorber(1).thickness);
        L_abs_full = absorber(1).thickness;
        x_abs_stop_full = x_abs_start + L_abs_full;

        mask = (x >= x_abs_start - 1e-16) & (x <= x_abs_stop_full + 1e-16);
        J_photo = zeros(size(x));
        if any(mask)
            x_rel = x(mask) - x_abs_start;
            G_opt = alpha_opt .* exp(-alpha_opt .* x_rel);
            J_photo(mask) = core.Constants.Q * G_opt;
        end

        power = 1e-6;
        detector_area = sim.detector_area;
        phi_photon = (1.0 - sim.pde_model.reflectivity) * power / (E_photon * detector_area);
        J_photo_scaled = J_photo * phi_photon;
        I_primary_light = trapz(x, J_photo_scaled) * detector_area;

        collection_eff = min(max(L_abs, 0) / L_abs_full, 1.0);
        diffusion_length = 2e-5;
        collection_eff = max(collection_eff, diffusion_length / L_abs_full);
        I_light_iv(k) = I_primary_light * collection_eff * M_k;
    catch
    end
end

valid = isfinite(I_dark_iv);
fig = figure("Visible", "off");
semilogy(V_abs_sweep(valid), abs(I_dark_iv(valid)), "b-", "LineWidth", 1.5, "DisplayName", "Dark");
hold on;
valid_l = isfinite(I_light_iv);
if any(valid_l)
    semilogy(V_abs_sweep(valid_l), abs(I_light_iv(valid_l)), "r-", "LineWidth", 1.5, "DisplayName", "Light (1 \muW)");
end
xline(Vbr, "--", sprintf("V_{br}=%.0fV", Vbr), "HandleVisibility", "off");
xlabel("Bias Voltage (V)"); ylabel("|I| (A)");
title("I-V Characteristic (Dark + Light)"); legend("Location", "best"); grid on;
hold off;
plot.PlotUtils.save_fig(fig, "iv_dark_light.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 4: DCR and PDE vs Excess Voltage
%  ====================================================================
fprintf('--- Plot: DCR + PDE vs Vex ---\n');
Vex_pts = linspace(0, 10, 21);
dcr_arr = NaN(size(Vex_pts));
pde_arr = NaN(size(Vex_pts));
alpha_opt_wl = 1550e-9;
try
    alpha_opt = sim.materials("InGaAs").absorption_coefficient(alpha_opt_wl);
catch
    alpha_opt = 7500;
end
idx_abs = find_intrinsic(layers_array, "InGaAs");
x_abs_start = sum([layers_array(1:idx_abs-1).thickness]);

for k = 1:length(Vex_pts)
    Vb = Vbr + Vex_pts(k);
    if Vb <= 0, continue; end
    try
        [~, E_k, Pe_k, Ph_k, ~, xr] = sim.get_fields(Vb);
        dc = sim.compute_dark_current(Vb, "E", E_k);
        I_primary = dc.I_dark / max(dc.M, 1);
        P_trig = studies.Config.dark_carrier_trigger(sim, E_k);
        dcr_arr(k) = abs(I_primary / studies.Config.Q_E) * P_trig;

        Ptr = Pe_k + Ph_k - Pe_k .* Ph_k;
        [dz_layers_k, ~] = sim.pde_model.find_absorber(sim.device.layers, "InGaAs");
        dz_thick = 0.0;
        for d = 1:length(dz_layers_k)
            dz_thick = dz_thick + dz_layers_k(d).thickness;
        end
        L_abs = max(min(xr - dz_thick, layers_array(idx_abs).thickness), 0);
        x_abs_stop = x_abs_start + L_abs;
        mask_abs = (x >= x_abs_start - 1e-16) & (x <= x_abs_stop + 1e-16);
        xx_a = x(mask_abs) - x_abs_start;
        Ptr_a = Ptr(mask_abs);
        dz_trans = sim.pde_model.dead_zone_transmission(alpha_opt_wl, dz_layers_k);
        pde_arr(k) = sim.pde_model.pde_integral(alpha_opt_wl, xx_a, Ptr_a, dz_trans, "dx", x(2)-x(1), "material_name", "InGaAs");
    catch
    end
end

fig = figure("Visible", "off");
yyaxis left;
valid_d = isfinite(dcr_arr);
semilogy(Vex_pts(valid_d), dcr_arr(valid_d), "b-o", "LineWidth", 1.5, "MarkerSize", 4);
ylabel("DCR (cps)");
yyaxis right;
valid_p = isfinite(pde_arr);
plot(Vex_pts(valid_p), pde_arr(valid_p) * 100, "r-s", "LineWidth", 1.5, "MarkerSize", 4);
ylabel("PDE (%)");
xlabel("Excess Bias V_{ex} (V)");
title("DCR and PDE vs Excess Voltage"); grid on;
plot.PlotUtils.save_fig(fig, "dcr_pde_vs_vex.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 5: DCR vs PDE
%  ====================================================================
fprintf('--- Plot: DCR vs PDE ---\n');
fig = figure("Visible", "off");
valid_both = isfinite(dcr_arr) & isfinite(pde_arr);
if any(valid_both)
    loglog(dcr_arr(valid_both), pde_arr(valid_both) * 100, "o-", "LineWidth", 1.5);
    hold on;
    textpts = [1, 3, 5, 7, 10];
    for k = 1:length(textpts)
        idx = find(abs(Vex_pts - textpts(k)) < 0.3 & valid_both, 1);
        if ~isempty(idx)
            text(dcr_arr(idx), pde_arr(idx)*100, sprintf("  V_{ex}=%.0fV", Vex_pts(idx)));
        end
    end
    hold off;
end
xlabel("DCR (cps)"); ylabel("PDE (%)");
title("DCR vs PDE Trade-off"); grid on;
plot.PlotUtils.save_fig(fig, "dcr_vs_pde.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 6: Multiplication Factor vs V (0 to Vbr)
%  ====================================================================
fprintf('--- Plot: Multiplication vs V ---\n');
V_low = linspace(0, Vbr * 0.8, 15);
V_mid = linspace(Vbr * 0.8, Vbr * 0.95, 15);
V_near = linspace(Vbr * 0.95, Vbr - 0.001, 30);
V_mult = unique([V_low, V_mid, V_near]);
M_sweep = NaN(size(V_mult));
for k = 1:length(V_mult)
    Vb = V_mult(k);
    if Vb <= 0, continue; end
    try
        [~, E_k, ~] = sim.get_fields(Vb);
        M_sweep(k) = sim.compute_multiplication_hole(E_k);
    catch
    end
end
valid_m = isfinite(M_sweep);
fig = figure("Visible", "off");
semilogy(V_mult(valid_m), M_sweep(valid_m), "o-", "LineWidth", 1.5);
xlabel("Bias Voltage (V)"); ylabel("Multiplication Factor M");
title("Multiplication Factor vs Bias Voltage");
set(gca, "YTick", [1e1, 1e2, 1e3, 1e4, 1e5, 1e6]);
ylim([1, 1e7]);
grid on;
plot.PlotUtils.save_fig(fig, "multiplication_vs_vex.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 7: DCR vs Temperature
%  ====================================================================
fprintf('--- Plot: DCR vs Temperature ---\n');
temps = [200, 225, 250, 275, 300];
Vex_temp = 2.0;
dcr_temp = NaN(size(temps));

for k = 1:length(temps)
    try
        sim_T = build_sim_at_temp(temps(k));
        Vbr_T = sim_T.find_breakdown("V_start", 0, "V_max", 200, "V_step", 1.0);
        if isnan(Vbr_T), continue; end
        Vb = Vbr_T + Vex_temp;
        dc_T = sim_T.compute_dark_current(Vb);
        I_primary_T = dc_T.I_dark / max(dc_T.M, 1);
        P_trig_T = studies.Config.dark_carrier_trigger(sim_T, dc_T.E);
        dcr_temp(k) = abs(I_primary_T / studies.Config.Q_E) * P_trig_T;
        fprintf('  T=%dK: Vbr=%.1fV, DCR=%.2e cps\n', temps(k), Vbr_T, dcr_temp(k));
    catch ME
        fprintf('  T=%dK FAILED: %s\n', temps(k), ME.message);
    end
end

valid_t = isfinite(dcr_temp);
fig = figure("Visible", "off");
semilogy(temps(valid_t), dcr_temp(valid_t), "o-", "LineWidth", 1.5);
xlabel("Temperature (K)"); ylabel("DCR (cps)");
title(sprintf("DCR vs Temperature (V_{ex}=%.0fV)", Vex_temp)); grid on;
plot.PlotUtils.save_fig(fig, "dcr_vs_temp.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 8: PDE vs Temperature
%  ====================================================================
fprintf('--- Plot: PDE vs Temperature ---\n');
wl_list = [1310, 1550];
pde_temp = NaN(length(wl_list), length(temps));
Vex_pde_temp = 3.0;
Vb_fixed_pde = Vbr + Vex_pde_temp;

for k = 1:length(temps)
    try
        sim_T = build_sim_at_temp(temps(k));
        Vbr_T = sim_T.find_breakdown("V_start", 0, "V_max", 200, "V_step", 1.0);
        if isnan(Vbr_T), continue; end
        Vb = Vb_fixed_pde;
        [~, E_T, Pe_T, Ph_T, ~, xr_T] = sim_T.get_fields(Vb);
        Ptr_T = Pe_T + Ph_T - Pe_T .* Ph_T;

        try
            [dz_layers_T, ~] = sim_T.pde_model.find_absorber(sim_T.device.layers, "InGaAs");
            dz_thick_T = 0.0;
            for d = 1:length(dz_layers_T)
                dz_thick_T = dz_thick_T + dz_layers_T(d).thickness;
            end
            idx_abs_T = find_intrinsic(layers_array, "InGaAs");
            x_abs_start_T = sum([layers_array(1:idx_abs_T-1).thickness]);
            L_abs_T = max(min(xr_T - dz_thick_T, layers_array(idx_abs_T).thickness), 0);
            x_abs_stop_T = x_abs_start_T + L_abs_T;
            mask_abs_T = (x >= x_abs_start_T - 1e-16) & (x <= x_abs_stop_T + 1e-16);
            xx_abs_T = x(mask_abs_T) - x_abs_start_T;
            Ptr_abs_T = Ptr_T(mask_abs_T);
            dx_T = x(2) - x(1);
        catch
            L_abs_T = 2.83e-4;
            xx_abs_T = linspace(0, L_abs_T, 100)';
            Ptr_abs_T = 0.1 * ones(size(xx_abs_T));
            dx_T = xx_abs_T(2) - xx_abs_T(1);
            dz_layers_T = [];
        end

        for w = 1:length(wl_list)
            try
                if ~isempty(dz_layers_T)
                    dz_trans_T = sim_T.pde_model.dead_zone_transmission(wl_list(w) * 1e-9, dz_layers_T);
                    pde_temp(w, k) = sim_T.pde_model.pde_integral(wl_list(w) * 1e-9, xx_abs_T, Ptr_abs_T, dz_trans_T, "dx", dx_T, "material_name", "InGaAs");
                else
                    alpha_w = sim_T.materials("InGaAs").absorption_coefficient(wl_list(w) * 1e-9);
                    pde_temp(w, k) = (1 - sim_T.pde_model.reflectivity) * (1 - exp(-alpha_w * L_abs_T)) * mean(Ptr_abs_T);
                end
                fprintf('  T=%dK, wl=%dnm: PDE=%.4f%%\n', temps(k), wl_list(w), pde_temp(w,k)*100);
            catch
            end
        end
    catch ME
        fprintf('  T=%dK FAILED: %s\n', temps(k), ME.message);
    end
end

fig = figure("Visible", "off");
colors = {"b-o", "r-s"};
hold on;
for w = 1:length(wl_list)
    valid_pw = isfinite(pde_temp(w,:));
    plot(temps(valid_pw), pde_temp(w, valid_pw) * 100, colors{w}, ...
        "LineWidth", 1.5, "DisplayName", sprintf("%d nm", wl_list(w)));
end
xlabel("Temperature (K)"); ylabel("PDE (%)");
title(sprintf("PDE vs Temperature (V_{ex}=%.0fV)", Vex_temp));
legend("Location", "best"); grid on; hold off;
plot.PlotUtils.save_fig(fig, "pde_vs_temp.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 9: Afterpulsing
%  ====================================================================
fprintf('--- Plot: Afterpulsing ---\n');
ap = avalanche.AfterpulsingModel();
holdoff_pts = logspace(-9, -4, 100);
P_ap = zeros(size(holdoff_pts));
for k = 1:length(holdoff_pts)
    P_ap(k) = ap.compute(holdoff_pts(k));
end
fig = plot.PlotUtils.afterpulsing(holdoff_pts, P_ap);
plot.PlotUtils.save_fig(fig, "atp.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 10: PDE vs Wavelength
%  ====================================================================
fprintf('--- Plot: PDE vs Wavelength ---\n');
Vex_pde = 2.0;
Vb_pde = Vbr + Vex_pde;
[~, E_pde, Pe_pde, Ph_pde, ~, xr_pde] = sim.get_fields(Vb_pde);
Ptr_pde = Pe_pde + Ph_pde - Pe_pde .* Ph_pde;
lam_range = linspace(900, 1700, 81);
pde_lam = NaN(size(lam_range));
try
    mat_ingaas_pde = sim.materials("InGaAs");
    [dead_zone_layers, absorber_pde] = sim.pde_model.find_absorber(sim.device.layers, "InGaAs");
    dz_thickness = 0.0;
    for d = 1:length(dead_zone_layers)
        dz_thickness = dz_thickness + dead_zone_layers(d).thickness;
    end
    L_abs_pde = max(min(xr_pde - dz_thickness, absorber_pde(1).thickness), 0);
    idx_abs_pde = find_intrinsic(layers_array, "InGaAs");
    x_abs_start_pde = sum([layers_array(1:idx_abs_pde-1).thickness]);
    x_abs_end_pde = x_abs_start_pde + L_abs_pde;
    mask_abs_pde = (x >= x_abs_start_pde - 1e-16) & (x <= x_abs_end_pde + 1e-16);
    xx_abs = x(mask_abs_pde) - x_abs_start_pde;
    Ptr_abs = Ptr_pde(mask_abs_pde);
    dx_pde = x(2) - x(1);

    for k = 1:length(lam_range)
        dz_trans = sim.pde_model.dead_zone_transmission(lam_range(k) * 1e-9, dead_zone_layers);
        pde_lam(k) = sim.pde_model.pde_integral(lam_range(k) * 1e-9, xx_abs, Ptr_abs, dz_trans, "dx", dx_pde, "material_name", "InGaAs");
    end
    fprintf('  PDE(1310nm) = %.2f%%, PDE(1550nm) = %.2f%%\n', ...
        interp1(lam_range, pde_lam, 1310)*100, interp1(lam_range, pde_lam, 1550)*100);
catch ME
    fprintf('  PDE vs wavelength FAILED: %s\n', ME.message);
    fprintf('  %s\n', ME.stack(1).name);
end

fig = figure("Visible", "off");
valid_pde = isfinite(pde_lam);
plot(lam_range(valid_pde), pde_lam(valid_pde) * 100, "b-o", "LineWidth", 1.5, "MarkerSize", 3);
hold on;
try
    alpha_only = zeros(size(lam_range));
    for k = 1:length(lam_range)
        alpha_w = mat_ingaas_pde.absorption_coefficient(lam_range(k) * 1e-9);
        dz_trans = sim.pde_model.dead_zone_transmission(lam_range(k) * 1e-9, dead_zone_layers);
        absorption_integrand = alpha_w .* exp(-alpha_w .* xx_abs);
        alpha_only(k) = sim.pde_model.QE * sim.pde_model.PCE * (1 - sim.pde_model.reflectivity) * dz_trans * trapz(xx_abs, absorption_integrand);
    end
    plot(lam_range(valid_pde), alpha_only(valid_pde) * 100, "r--", "LineWidth", 1.0);
    legend("PDE (with trigger)", "Absorption only", "Location", "best");
catch
    legend("PDE", "Location", "best");
end
xline(1310, "k:", "1310 nm", "HandleVisibility", "off");
xline(1550, "k:", "1550 nm", "HandleVisibility", "off");
xlabel("Wavelength (nm)"); ylabel("PDE / Absorption (%)");
title(sprintf("PDE vs Wavelength (V_{ex}=%.0f V)", Vex_pde));
grid on; hold off;
plot.PlotUtils.save_fig(fig, "pde_vs_wavelength.png", plot_dir);
close(fig);

%% ====================================================================
%  PLOT 11: Generation Rate Profile (SRH/BTBT/TAT vs Depth)
%  ====================================================================
fprintf('--- Plot: Generation Rate Profile ---\n');
Vex_gr = 3.0;
Vb_gr = Vbr + Vex_gr;
try
    [~, E_gr] = sim.get_fields(Vb_gr);
    E_abs_gr = abs(E_gr);
    J_srh = zeros(size(x)); J_btbt = zeros(size(x)); J_tat = zeros(size(x));
    for i = 1:sim.current.num_components
        comp = sim.current.get_component(i);
        J_comp = comp.compute(x, E_abs_gr);
        n = comp.get_name();
        if n == "SRH"
            J_srh = J_srh + J_comp;
        elseif n == "BTBT"
            J_btbt = J_btbt + J_comp;
        elseif n == "TAT"
            J_tat = J_tat + J_comp;
        end
    end
    q_val = core.Constants.Q;
    G_srh = abs(J_srh) / q_val;
    G_btbt = abs(J_btbt) / q_val;
    G_tat = abs(J_tat) / q_val;

    fig = figure("Visible", "off");
    semilogy(x*1e4, G_srh + 1, "b-", "LineWidth", 1.5, "DisplayName", "SRH"); hold on;
    semilogy(x*1e4, G_btbt + 1, "r-", "LineWidth", 1.5, "DisplayName", "BTBT");
    semilogy(x*1e4, G_tat + 1, "g-", "LineWidth", 1.5, "DisplayName", "TAT");
    semilogy(x*1e4, G_srh + G_btbt + G_tat + 1, "k--", "LineWidth", 1.0, "DisplayName", "Total");
    hold off;
    xlabel("Depth (\mum)"); ylabel("Generation Rate (cm^{-3} s^{-1})");
    title(sprintf("Dark Current Generation Rate (V_{ex}=%.0f V)", Vex_gr));
    legend("Location", "best"); grid on;
    plot.PlotUtils.save_fig(fig, "generation_rate_profile.png", plot_dir);
    close(fig);
catch ME
    fprintf('  Generation rate profile FAILED: %s\n', ME.message);
end

%% ====================================================================
%  PLOT 12: PDE vs Detector Area
%  ====================================================================
fprintf('--- Plot: PDE vs Detector Area ---\n');
area_range = logspace(-1, 1.5, 21);
pde_area = NaN(length(area_range), 2);
area_wls = [1310e-9, 1550e-9];
Vex_area = 3.0;
Vb_area = Vbr + Vex_area;
try
    [~, E_area, Pe_area, Ph_area, ~, xr_area] = sim.get_fields(Vb_area);
    Ptr_area = Pe_area + Ph_area - Pe_area .* Ph_area;
    [dz_layers_a, ~] = sim.pde_model.find_absorber(sim.device.layers, "InGaAs");
    dz_thick_a = 0.0;
    for d = 1:length(dz_layers_a)
        dz_thick_a = dz_thick_a + dz_layers_a(d).thickness;
    end
    idx_abs_a = find_intrinsic(layers_array, "InGaAs");
    x_abs_start_a = sum([layers_array(1:idx_abs_a-1).thickness]);
    L_abs_a = max(min(xr_area - dz_thick_a, layers_array(idx_abs_a).thickness), 0);
    x_abs_stop_a = x_abs_start_a + L_abs_a;
    mask_abs_a = (x >= x_abs_start_a - 1e-16) & (x <= x_abs_stop_a + 1e-16);
    xx_abs_a = x(mask_abs_a) - x_abs_start_a;
    Ptr_abs_a = Ptr_area(mask_abs_a);
    dx_a = x(2) - x(1);

    for k = 1:length(area_range)
        sim.detector_area = area_range(k);
        for w = 1:length(area_wls)
            dz_trans_a = sim.pde_model.dead_zone_transmission(area_wls(w), dz_layers_a);
            pde_area(k, w) = sim.pde_model.pde_integral(area_wls(w), xx_abs_a, Ptr_abs_a, dz_trans_a, "dx", dx_a, "material_name", "InGaAs");
        end
    end
    sim.detector_area = 4.91e-6;

    fig = figure("Visible", "off");
    semilogx(area_range, pde_area(:,1)*100, "b-o", "LineWidth", 1.5, "MarkerSize", 4, "DisplayName", "1310 nm"); hold on;
    semilogx(area_range, pde_area(:,2)*100, "r-s", "LineWidth", 1.5, "MarkerSize", 4, "DisplayName", "1550 nm");
    hold off;
    xlabel("Detector Area (\mum²)"); ylabel("PDE (%)");
    title(sprintf("PDE vs Detector Area (V_{ex}=%.0f V)", Vex_area));
    legend("Location", "best"); grid on;
    plot.PlotUtils.save_fig(fig, "pde_vs_area.png", plot_dir);
    close(fig);
catch ME
    fprintf('  PDE vs area FAILED: %s\n', ME.message);
end

%% ====================================================================
%  Summary
%  ====================================================================
elapsed = toc;
fprintf('\n=== Simulation Complete (%.1f s) ===\n', elapsed);
fprintf('  Vbr = %.1f V\n', Vbr);
fprintf('  Plots saved to: %s\n', plot_dir);

%% ====================================================================
%  LOCAL FUNCTIONS
%  ====================================================================
function sim_T = build_simulator_at_T(dat, layers_array, T)
    mat_map = containers.Map();
    orig_keys = dat.materials.keys;
    for i = 1:length(orig_keys)
        k = orig_keys{i};
        orig_m = dat.materials(k);
        new_m = core.Material(orig_m.data, "T", T);
        mat_map(k) = new_m;
    end

    for i = 1:length(dat.absorption)
        matName = dat.absorption(i).material;
        if mat_map.isKey(matName)
            m = mat_map(matName);
            m.set_absorption(dat.absorption(i));
            mat_map(matName) = m;
        end
    end

    dev_T = core.Device(layers_array, mat_map, "no_of_nodes", dat.device.nx);
    sim_T = simulator.SPADSimulator(dev_T, "detector_area", 4.91e-6);
end

function idx = find_intrinsic(layers_array, mat_name)
    idx = [];
    for i = 1:length(layers_array)
        if layers_array(i).material == mat_name && layers_array(i).doping_A < 1e16
            idx = i; return;
        end
    end
end

function L = collection_width(E, x, abs_start, abs_thickness, min_field)
    if nargin < 5, min_field = 500; end
    abs_end = abs_start + abs_thickness;
    in_abs = (x >= abs_start - 1e-16) & (x <= abs_end + 1e-16);
    if ~any(in_abs)
        L = 0.0; return;
    end
    idx = find(in_abs);
    for i = idx'
        if ~(E(i) < 0 && abs(E(i)) > min_field)
            prev = i - 1;
            if prev >= idx(1)
                L = max(x(prev) - abs_start, 0.0);
                return;
            end
            L = 0.0;
            return;
        end
    end
    L = max(x(idx(end)) - abs_start, 0.0);
    L = min(L, abs_thickness);
end
