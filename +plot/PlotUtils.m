classdef PlotUtils
    methods (Static)
        function save_fig(fig, filename, plot_dir)
            arguments
                fig (1,1) matlab.ui.Figure
                filename (1,1) string
                plot_dir (1,1) string
            end
            path = fullfile(plot_dir, filename);
            [d, ~] = fileparts(path);
            if ~isfolder(d)
                mkdir(d);
            end
            saveas(fig, path);
            fprintf("  saved  %s\n", path);
        end

        function fig = electric_field(x, E_list, V_list, opts)
            arguments
                x (:,1) double
                E_list cell
                V_list (:,1) double
                opts.Vbr (1,1) double = NaN
                opts.layer_bounds_um (:,1) double = []
                opts.layer_names cell = {}
            end
            fig = figure("Visible", "off");
            hold on;
            colors = lines(length(E_list));
            for k = 1:length(E_list)
                if ~isnan(opts.Vbr) && opts.Vbr > 0
                    vex = V_list(k) - opts.Vbr;
                    lbl = sprintf("Vex = %.0f V", vex);
                else
                    lbl = sprintf("V = %.1f V", V_list(k));
                end
                plot(x * 1e4, -E_list{k} / 1e5, "Color", colors(k,:), "LineWidth", 1.5, "DisplayName", lbl);
            end

            region_colors = [0.58 0.40 0.74; 0.84 0.15 0.15; 1.0 0.50 0.06; ...
                             0.17 0.63 0.17; 0.12 0.47 0.71; 0.55 0.34 0.29; 0.09 0.48 0.81];
            region_names = {"p+ Contact", "Multiplication", "Charge Sheet", ...
                            "Grading", "Absorber", "n- Buffer", "n+ Substrate"};
            if ~isempty(opts.layer_bounds_um) && ~isempty(opts.layer_names)
                all_bounds = [x(1)*1e4, opts.layer_bounds_um(:)', x(end)*1e4];
                for i = 1:length(opts.layer_names)
                    x0 = all_bounds(i); x1 = all_bounds(i+1);
                    ci = min(i, size(region_colors,1));
                    ax = gca;
                    yl = ylim;
                    y_pos = yl(2) * (0.92 - 0.10*mod(i-1,3));
                    mid = (x0 + x1) / 2;
                    text(mid, y_pos, opts.layer_names{i}, "HorizontalAlignment", "center", ...
                        "FontSize", 7, "FontWeight", "bold", "Color", region_colors(ci,:), ...
                        "BackgroundColor", [1 1 1 0.75], "EdgeColor", region_colors(ci,:), ...
                        "Margin", 2);
                    if i < length(opts.layer_names)
                        xline(x1, ":", "Color", [0.5 0.5 0.5 0.4], "LineWidth", 0.8, "HandleVisibility", "off");
                    end
                end
            end

            xlim([2 5]);
            xlabel("Depth (\mum)"); ylabel("Electric Field (×10⁵ V/cm)");
            title("Electric Field Profile"); legend("Location", "best");
            grid on; hold off;
        end

        function fig = potential(x, phi_list, V_list)
            fig = figure("Visible", "off");
            hold on;
            for k = 1:length(phi_list)
                plot(x * 1e4, phi_list{k}, "DisplayName", sprintf("V = %.1f V", V_list(k)));
            end
            xlabel("Depth (um)"); ylabel("Potential (V)");
            title("Potential Profile"); legend("Location", "best");
            grid on; hold off;
        end

        function fig = iv(V, I_dark, opts)
            arguments
                V (:,1) double
                I_dark (:,1) double
                opts.I_light (:,1) double = []
                opts.Vbr (1,1) double = NaN
            end
            fig = figure("Visible", "off");
            semilogy(V, abs(I_dark), "k-", "LineWidth", 1.5);
            if ~isempty(opts.I_light)
                hold on;
                semilogy(V, abs(opts.I_light), "r-", "LineWidth", 1.5);
                hold off;
                legend("Dark", "Light");
            end
            if ~isnan(opts.Vbr)
                xline(opts.Vbr, "--", sprintf("Vbr=%.1fV", opts.Vbr));
            end
            xlabel("Bias Voltage (V)"); ylabel("|I| (A)");
            title("I-V Characteristic"); grid on;
        end

        function fig = dark_current_components(Vex, I_srh, I_btbt, I_tat, opts)
            arguments
                Vex (:,1) double
                I_srh (:,1) double
                I_btbt (:,1) double
                I_tat (:,1) double
                opts.Vbr (1,1) double = NaN
            end
            fig = figure("Visible", "off");
            semilogy(Vex, abs(I_srh), "DisplayName", "SRH"); hold on;
            semilogy(Vex, abs(I_btbt), "DisplayName", "BTBT");
            semilogy(Vex, abs(I_tat), "DisplayName", "TAT"); hold off;
            xlabel("Excess Bias (V)"); ylabel("Current (A)");
            title("Dark Current Components"); legend("Location", "best");
            grid on;
        end

        function fig = trigger_probability(x, Pe_list, Ph_list, V_list, opts)
            arguments
                x (:,1) double
                Pe_list cell
                Ph_list cell
                V_list (:,1) double
                opts.Vbr (1,1) double = NaN
            end
            fig = figure("Visible", "off");
            subplot(2,1,1); hold on;
            for k = 1:length(Pe_list)
                plot(x * 1e4, Pe_list{k}, "DisplayName", sprintf("V=%.1fV", V_list(k)));
            end
            xlabel("Depth (um)"); ylabel("P_e"); title("Electron Trigger Probability");
            legend("Location", "best"); grid on; hold off;
            subplot(2,1,2); hold on;
            for k = 1:length(Ph_list)
                plot(x * 1e4, Ph_list{k}, "DisplayName", sprintf("V=%.1fV", V_list(k)));
            end
            xlabel("Depth (um)"); ylabel("P_h"); title("Hole Trigger Probability");
            legend("Location", "best"); grid on; hold off;
        end

        function fig = afterpulsing(holdoff, P_ap)
            fig = figure("Visible", "off");
            semilogx(holdoff, P_ap * 100);
            xlabel("Hold-off Time (s)"); ylabel("P_ap (%)");
            title("Afterpulsing Probability"); grid on;
        end

        function fig = excess_noise(M, F, opts)
            arguments
                M (:,1) double
                F (:,1) double
                opts.k_eff (1,1) double = 0.0
            end
            fig = figure("Visible", "off");
            plot(M, F, "o-");
            xlabel("Multiplication Factor M"); ylabel("Excess Noise Factor F");
            title(sprintf("Excess Noise (k_{eff}=%.3f)", opts.k_eff)); grid on;
        end

        function fig = ionization_vs_field(E, alpha_dict, beta_dict, opts)
            arguments
                E (:,1) double
                alpha_dict struct
                beta_dict struct
                opts.material_name (1,1) string = "InP"
            end
            fig = figure("Visible", "off");
            subplot(2,1,1);
            names = fieldnames(alpha_dict);
            hold on;
            for k = 1:length(names)
                loglog(E, alpha_dict.(names{k}), "DisplayName", names{k});
            end
            xlabel("Field (V/cm)"); ylabel("alpha (cm^{-1})");
            title(sprintf("Ionization Coefficients - %s", opts.material_name));
            legend("Location", "best"); grid on; hold off;

            subplot(2,1,2);
            names = fieldnames(beta_dict);
            hold on;
            for k = 1:length(names)
                loglog(E, beta_dict.(names{k}), "DisplayName", names{k});
            end
            xlabel("Field (V/cm)"); ylabel("beta (cm^{-1})");
            legend("Location", "best"); grid on; hold off;
        end

        function fig = param_sweep(values, Vbr_arr, opts)
            arguments
                values (:,1) double
                Vbr_arr (:,1) double
                opts.xlabel (1,1) string = "Parameter"
                opts.ylabel (1,1) string = "Breakdown Voltage (V)"
                opts.title (1,1) string = ""
            end
            fig = figure("Visible", "off");
            plot(values, Vbr_arr, "o-");
            xlabel(opts.xlabel); ylabel(opts.ylabel);
            title(opts.title); grid on;
        end

        function fig = pde_spectrum(wavelengths, pde_spectra, vex_list)
            arguments
                wavelengths (:,1) double
                pde_spectra cell
                vex_list (:,1) double
            end
            fig = figure("Visible", "off");
            hold on;
            for k = 1:length(pde_spectra)
                plot(wavelengths * 1e9, pde_spectra{k} * 100, ...
                    "DisplayName", sprintf("Vex=%.0fV", vex_list(k)));
            end
            xlabel("Wavelength (nm)"); ylabel("PDE (%)");
            title("PDE Spectrum"); legend("Location", "best"); grid on; hold off;
        end

        function fig = avalanche_map(x_um, Vex_arr, Pe_2d, opts)
            arguments
                x_um (:,1) double
                Vex_arr (:,1) double
                Pe_2d (:,:) double
                opts.Vbr (1,1) double = NaN
            end
            fig = figure("Visible", "off");
            imagesc(x_um, Vex_arr, Pe_2d);
            xlabel("Depth (um)"); ylabel("Excess Bias (V)");
            title("Avalanche Probability Map");
            colorbar; colormap("hot");
        end

        function fig = punch_breakdown(panels)
            arguments
                panels cell
            end
            n_panels = length(panels);
            fig = figure("Visible", "off");
            for i = 1:n_panels
                subplot(2, 3, i);
                p = panels{i};
                plot(p.values, p.V_pt, "s-", "DisplayName", "V_pt"); hold on;
                plot(p.values, p.V_br, "o-", "DisplayName", "V_br"); hold off;
                xlabel(p.xlabel); ylabel("Voltage (V)");
                title(p.label); legend("Location", "best"); grid on;
            end
        end

        function fig = quench(t, Vspad, I, opts)
            arguments
                t (:,1) double
                Vspad (:,1) double
                I (:,1) double
                opts.Vbr (1,1) double = NaN
                opts.Vbias (1,1) double = NaN
            end
            fig = figure("Visible", "off");
            subplot(2,1,1);
            plot(t * 1e12, Vspad); xlabel("Time (ps)"); ylabel("V_{spad} (V)");
            title("Quenching Waveform - Voltage"); grid on;
            if ~isnan(opts.Vbr)
                yline(opts.Vbr, "--", sprintf("Vbr=%.1fV", opts.Vbr));
            end
            subplot(2,1,2);
            plot(t * 1e12, I * 1e6); xlabel("Time (ps)"); ylabel("I (uA)");
            title("Quenching Waveform - Current"); grid on;
        end
    end
end
