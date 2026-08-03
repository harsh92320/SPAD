classdef Grid1D < handle
    properties
        L  (1,1) double = 1.0
        N  (1,1) double = 2
        dx (1,1) double = 1.0
        x  (:,1) double = zeros(2,1)
    end

    properties (Dependent)
        no_of_nodes (1,1) double
    end

    methods
        function obj = Grid1D(L, N)
            arguments
                L (1,1) double {mustBePositive} = 1.0
                N (1,1) double {mustBeInteger, mustBeGreaterThan(N, 2)} = 100
            end
            obj.L = L;
            obj.N = N;
            obj.dx = L / (N - 1);
            obj.x = linspace(0, L, N)';
        end

        function n = get.no_of_nodes(obj)
            n = obj.N;
        end

        function g = gradient(obj, phi)
            arguments
                obj
                phi (:,1) double
            end
            g = -gradient(phi, obj.dx);
        end
    end
end
