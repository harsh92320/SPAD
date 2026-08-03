classdef CurrentDecomposition < avalanche.CurrentComponent
    properties (Access = private)
        srh  = []
        btbt = []
        tat  = []
    end

    properties
        enable_srh  (1,1) logical = true
        enable_btbt (1,1) logical = true
        enable_tat  (1,1) logical = true
    end

    methods
        function add(obj, comp)
            arguments
                obj
                comp (1,1) avalanche.CurrentComponent
            end
            if isa(comp, "avalanche.SRHCurrent")
                obj.srh = comp;
            elseif isa(comp, "avalanche.BTBTCurrent")
                obj.btbt = comp;
            elseif isa(comp, "avalanche.TATCurrent")
                obj.tat = comp;
            else
                error("SPAD:ConfigError", "Unknown current component type: %s", class(comp));
            end
        end

        function enable_all(obj)
            obj.enable_srh = true;
            obj.enable_btbt = true;
            obj.enable_tat = true;
        end

        function disable_all(obj)
            obj.enable_srh = false;
            obj.enable_btbt = false;
            obj.enable_tat = false;
        end

        function J = compute(obj, x, F)
            J = zeros(size(x));
            for i = 1:length(obj.enabled_components)
                J = J + obj.enabled_components{i}.compute(x, F);
            end
        end

        function n = get_name(obj)
            n = "CurrentDecomposition";
        end

        function c = enabled_components(obj)
            c = {};
            if ~isempty(obj.srh) && obj.enable_srh
                c{end+1} = obj.srh;
            end
            if ~isempty(obj.btbt) && obj.enable_btbt
                c{end+1} = obj.btbt;
            end
            if ~isempty(obj.tat) && obj.enable_tat
                c{end+1} = obj.tat;
            end
        end

        function result = compute_individual(obj, x, F)
            result = struct("SRH", [], "BTBT", [], "TAT", []);
            if ~isempty(obj.srh)
                result.SRH = obj.srh.compute(x, F);
            end
            if ~isempty(obj.btbt)
                result.BTBT = obj.btbt.compute(x, F);
            end
            if ~isempty(obj.tat)
                result.TAT = obj.tat.compute(x, F);
            end
        end

        function n = num_components(obj)
            c = obj.enabled_components();
            n = length(c);
        end

        function comp = get_component(obj, idx)
            c = obj.enabled_components();
            if idx <= length(c)
                comp = c{idx};
            else
                comp = [];
            end
        end

        function contrib = decompose(obj, x, F)
            saved = [obj.enable_srh, obj.enable_btbt, obj.enable_tat];
            obj.enable_all();
            total = obj.compute(x, F);

            contrib = struct("SRH", [], "BTBT", [], "TAT", []);

            obj.enable_srh = false;
            contrib.SRH = total - obj.compute(x, F);
            obj.enable_srh = true;

            obj.enable_btbt = false;
            contrib.BTBT = total - obj.compute(x, F);
            obj.enable_btbt = true;

            obj.enable_tat = false;
            contrib.TAT = total - obj.compute(x, F);
            obj.enable_tat = true;

            [obj.enable_srh, obj.enable_btbt, obj.enable_tat] = deal(saved(1), saved(2), saved(3));
        end
    end
end
