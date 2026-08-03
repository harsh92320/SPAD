classdef Loaders
    methods (Static)
        function [data, absData] = load_all(data_dir)
            arguments
                data_dir (1,1) string
            end
            if ~endsWith(data_dir, "/")
                data_dir = data_dir + "/";
            end
            device = utils.Loaders.load_device(data_dir + "device_sagcm.xml");
            materials_map = utils.Loaders.load_materials(data_dir + "materials.xml");
            absorption = utils.Loaders.load_absorption(data_dir + "absorption.xml");
            plots_config = utils.Loaders.load_plot_config(data_dir + "plots_config.xml");
            data = struct("device", device, "materials", materials_map, ...
                "absorption", absorption, "plots_config", plots_config);
            if nargout > 1
                absData = absorption;
            end
        end

        function device = load_device(path)
            arguments
                path (1,1) string
            end
            doc = xmlread(path);
            root = doc.getDocumentElement();

            name = char(root.getElementsByTagName("name").item(0).getTextContent());
            nx = str2double(root.getElementsByTagName("nx").item(0).getTextContent());
            T = str2double(root.getElementsByTagName("temperature").item(0).getTextContent());

            layersEl = root.getElementsByTagName("layers").item(0);
            layerNodes = layersEl.getElementsByTagName("layer");
            nLayers = layerNodes.getLength();

            layers = struct('thickness', cell(nLayers,1), ...
                'doping_type', cell(nLayers,1), ...
                'doping_A', cell(nLayers,1), ...
                'material', cell(nLayers,1), ...
                'name', cell(nLayers,1));

            for i = 0:nLayers-1
                layer = layerNodes.item(i);
                layers(i+1).thickness = utils.Loaders.getFloatChild(layer, "thickness");
                layers(i+1).doping_type = char(layer.getElementsByTagName("doping_type").item(0).getTextContent());
                layers(i+1).doping_A = utils.Loaders.getFloatChild(layer, "doping_A");
                layers(i+1).material = char(layer.getElementsByTagName("material").item(0).getTextContent());
                layers(i+1).name = "Layer_" + string(i+1);
            end

            device = struct("name", name, "nx", nx, "temperature", T, "layers", layers);
        end

        function materials = load_materials(path)
            arguments
                path (1,1) string
            end
            doc = xmlread(path);
            root = doc.getDocumentElement();
            matNodes = root.getElementsByTagName("material");
            nMat = matNodes.getLength();

            materials = containers.Map();

            for i = 0:nMat-1
                matEl = matNodes.item(i);
                mat = utils.Loaders.parseMaterialElement(matEl);
                materials(mat.name) = core.Material(mat);
            end
        end

        function [mat, name] = parseMaterialElement(matEl)
            name = char(matEl.getAttribute("name"));

            eps_r = utils.Loaders.getPropertyValue(matEl, "eps_r");
            Eg_0K = utils.Loaders.getPropertyValue(matEl, "Eg_0K");
            E_trap = utils.Loaders.getPropertyValue(matEl, "E_trap");
            if isnan(E_trap)
                E_trap = Eg_0K / 2.0;
            end

            varshni = matEl.getElementsByTagName("varshni").item(0);
            if ~isempty(varshni)
                varshni_alpha = utils.Loaders.getFloatChild(varshni, "alpha");
                varshni_beta  = utils.Loaders.getFloatChild(varshni, "beta");
            else
                varshni_alpha = NaN; varshni_beta = NaN;
            end

            dosEl = matEl.getElementsByTagName("dos").item(0);
            Nc_300K = utils.Loaders.getFloatChild(dosEl, "Nc_300K");
            Nv_300K = utils.Loaders.getFloatChild(dosEl, "Nv_300K");
            gamma   = utils.Loaders.getFloatChild(dosEl, "gamma");

            mobEl = matEl.getElementsByTagName("mobility").item(0);
            mu_n = utils.Loaders.getFloatChild(mobEl, "mu_n");
            mu_p = utils.Loaders.getFloatChild(mobEl, "mu_p");

            vsEl = matEl.getElementsByTagName("saturation_velocity").item(0);
            vsat_n = utils.Loaders.getFloatChild(vsEl, "vsat_n");
            vsat_p = utils.Loaders.getFloatChild(vsEl, "vsat_p");

            emEl = matEl.getElementsByTagName("effective_mass").item(0);
            mc = utils.Loaders.getFloatChild(emEl, "mc");
            mh = utils.Loaders.getFloatChild(emEl, "mh");

            lifeEl = matEl.getElementsByTagName("lifetime").item(0);
            tau_n = utils.Loaders.getFloatChild(lifeEl, "tau_n");
            tau_p = utils.Loaders.getFloatChild(lifeEl, "tau_p");

            ionE = utils.Loaders.parseIonization(matEl, "electron");
            ionH = utils.Loaders.parseIonization(matEl, "hole");

            mat = struct( ...
                "name", name, ...
                "eps_r", eps_r, ...
                "Eg_0K", Eg_0K, ...
                "E_trap", E_trap, ...
                "varshni_alpha", varshni_alpha, ...
                "varshni_beta", varshni_beta, ...
                "Nc_300K", Nc_300K, ...
                "Nv_300K", Nv_300K, ...
                "dos_gamma", gamma, ...
                "mu_n", mu_n, ...
                "mu_p", mu_p, ...
                "vsat_n", vsat_n, ...
                "vsat_p", vsat_p, ...
                "mc", mc, ...
                "mh", mh, ...
                "tau_n", tau_n, ...
                "tau_p", tau_p, ...
                "ionization_e", ionE, ...
                "ionization_h", ionH);
        end

        function params = parseIonization(matEl, carrier)
            ionNodes = matEl.getElementsByTagName("ionization");
            params = struct("lambda0", [], "ER0", [], "hw_meV", [], "Eth", []);
            for j = 0:ionNodes.getLength()-1
                ionEl = ionNodes.item(j);
                c = char(ionEl.getAttribute("carrier"));
                if strcmp(c, carrier)
                    lambda0 = utils.Loaders.getFloatChild(ionEl, "lambda0");
                    ER0     = utils.Loaders.getFloatChild(ionEl, "ER0");
                    hw_meV  = utils.Loaders.getFloatChild(ionEl, "hw_meV");
                    Eth     = utils.Loaders.getFloatChild(ionEl, "Eth");
                    params = struct("lambda0", lambda0, "ER0", ER0, ...
                        "hw_meV", hw_meV, "Eth", Eth);
                    break;
                end
            end
        end

        function absorption = load_absorption(path)
            arguments
                path (1,1) string
            end
            doc = xmlread(path);
            root = doc.getDocumentElement();
            matNodes = root.getElementsByTagName("material");
            nMat = matNodes.getLength();

            absorption = struct('material', cell(1, nMat), ...
                'wavelengths', cell(1, nMat), 'alphas', cell(1, nMat));

            for i = 0:nMat-1
                matEl = matNodes.item(i);
                matName = char(matEl.getAttribute("name"));

                wlText = char(matEl.getElementsByTagName("wavelengths").item(0).getTextContent());
                alText = char(matEl.getElementsByTagName("alphas").item(0).getTextContent());

                wavelengths = sscanf(wlText, "%f") * 1e-9;
                alphas = sscanf(alText, "%f");

                absorption(i+1) = struct("material", matName, ...
                    "wavelengths", wavelengths, "alphas", alphas);
            end
        end

        function config = load_plot_config(path)
            arguments
                path (1,1) string
            end
            doc = xmlread(path);
            root = doc.getDocumentElement();
            plotNodes = root.getElementsByTagName("plot");
            nPlots = plotNodes.getLength();

            names = strings(nPlots, 1);
            enabled = false(nPlots, 1);
            for i = 0:nPlots-1
                plotEl = plotNodes.item(i);
                names(i+1) = char(plotEl.getAttribute("name"));
                enabled(i+1) = strcmpi(char(plotEl.getAttribute("enabled")), "true");
            end
            config = struct("names", {names}, "enabled", enabled);
        end
    end

    methods (Static, Access = private)
        function val = getFloatChild(parent, tagName)
            el = parent.getElementsByTagName(tagName).item(0);
            if isempty(el)
                val = NaN;
                return;
            end
            val = str2double(el.getTextContent());
        end

        function val = getPropertyValue(matEl, propName)
            propNodes = matEl.getElementsByTagName("property");
            for j = 0:propNodes.getLength()-1
                propEl = propNodes.item(j);
                if strcmp(char(propEl.getAttribute("name")), propName)
                    val = str2double(propEl.getTextContent());
                    return;
                end
            end
            val = NaN;
        end
    end
end
