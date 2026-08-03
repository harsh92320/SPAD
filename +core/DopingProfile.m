classdef DopingProfile
    properties (Access = private)
        specs (:,1) struct = struct('type', {}, 'A', {}, 'm', {}, 'x0', {}, 'x_start', {}, 'x_end', {})
    end

    methods
        function obj = DopingProfile(specs)
            arguments
                specs (:,1) struct = struct('type', {}, 'A', {}, 'm', {}, 'x0', {}, 'x_start', {}, 'x_end', {})
            end
            if ~isempty(specs)
                obj.specs = specs;
            end
        end

        function val = nd(obj, x)
            arguments
                obj
                x
            end
            val = obj.eval(x, "donor");
        end

        function val = na(obj, x)
            arguments
                obj
                x
            end
            val = obj.eval(x, "acceptor");
        end

        function val = net_doping(obj, x)
            val = obj.nd(x) - obj.na(x);
        end
    end

    methods (Access = private)
        function val = eval(obj, x, dtype)
            scalar_input = isscalar(x);
            if scalar_input
                x = x(:);
            end
            val = zeros(size(x));
            for i = 1:length(obj.specs)
                s = obj.specs(i);
                if s.type ~= dtype
                    continue;
                end
                mask = (x >= s.x_start) & (x <= s.x_end);
                if ~any(mask)
                    continue;
                end
                arg = s.m * (x(mask) - s.x0);
                arg = max(min(arg, 700), -700);
                val(mask) = val(mask) + s.A * exp(arg);
            end
            if scalar_input
                val = val(1);
            end
        end
    end

    methods (Static)
        function obj = from_layers(layers)
            arguments
                layers (:,1) core.Layer
            end
            n = length(layers);
            specs = struct('type', cell(n,1), 'A', cell(n,1), ...
                'm', cell(n,1), 'x0', cell(n,1), ...
                'x_start', cell(n,1), 'x_end', cell(n,1));
            x_start = 0.0;
            for i = 1:n
                lyr = layers(i);
                x_end = x_start + lyr.thickness;
                if isempty(lyr.doping_x0) || lyr.doping_x0 == 0
                    x0 = x_start;
                else
                    x0 = lyr.doping_x0;
                end
                specs(i).type = lyr.doping_type;
                specs(i).A = lyr.doping_A;
                specs(i).m = lyr.doping_m;
                specs(i).x0 = x0;
                specs(i).x_start = x_start;
                specs(i).x_end = x_end;
                x_start = x_end;
            end
            obj = core.DopingProfile(specs);
        end
    end
end
