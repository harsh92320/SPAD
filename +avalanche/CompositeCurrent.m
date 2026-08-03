classdef CompositeCurrent < avalanche.CurrentComponent
    properties (Access = private)
        components
    end

    methods
        function obj = CompositeCurrent()
            obj.components = {};
        end

        function add(obj, comp)
            arguments
                obj
                comp (1,1) avalanche.CurrentComponent
            end
            obj.components{end+1} = comp;
        end

        function J = compute(obj, x, F)
            J = zeros(size(x));
            for i = 1:length(obj.components)
                J = J + obj.components{i}.compute(x, F);
            end
        end

        function n = get_name(obj)
            n = "Composite";
        end

        function c = get.components(obj)
            c = obj.components;
        end
    end
end
