classdef Device < handle
    properties (SetAccess = private)
        layers    (:,1) core.Layer
        materials containers.Map
    end

    properties (SetAccess = private)
        no_of_nodes (1,1) double = 200
        grid        (:,1) core.Grid1D
        doping      (:,1) core.DopingProfile
        material    (:,1) core.MaterialGrid
        nd_on_grid          (:,1) double
        na_on_grid          (:,1) double
        net_doping_on_grid  (:,1) double
    end

    properties (Dependent)
        T (1,1) double
        L (1,1) double
    end

    methods
        function obj = Device(layers, materials, opts)
            arguments
                layers   (:,1) core.Layer
                materials containers.Map
                opts.no_of_nodes (1,1) double {mustBeInteger, mustBePositive} = 200
            end
            obj.layers = layers;
            obj.materials = materials;
            obj.no_of_nodes = opts.no_of_nodes;

            total_L = sum([layers.thickness]);
            obj.grid = core.Grid1D(total_L, opts.no_of_nodes);
            obj.doping = core.DopingProfile.from_layers(layers);
            obj.material = core.MaterialGrid.build(layers, materials, obj.grid);

            obj.nd_on_grid = obj.doping.nd(obj.grid.x);
            obj.na_on_grid = obj.doping.na(obj.grid.x);
            obj.net_doping_on_grid = obj.nd_on_grid - obj.na_on_grid;
        end

        function val = get.T(obj)
            keys = obj.materials.keys;
            first = obj.materials(keys{1});
            val = first.T;
        end

        function val = get.L(obj)
            val = sum([obj.layers.thickness]);
        end
    end
end
