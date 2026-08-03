classdef Layer
    properties (SetAccess = private)
        thickness  (1,1) double
        doping_type (1,1) string
        doping_A   (1,1) double
        doping_m   (1,1) double
        doping_x0  (1,1) double
        material   (1,1) string
        name       (1,1) string
    end

    methods
        function obj = Layer(thickness, opts)
            arguments
                thickness (1,1) double {mustBePositive}
                opts.doping_type (1,1) string = "acceptor"
                opts.doping_A   (1,1) double {mustBeNonnegative} = 1e15
                opts.doping_m   (1,1) double = 0.0
                opts.doping_x0  (1,1) double = 0.0
                opts.material   (1,1) string = "Si"
                opts.name       (1,1) string = ""
            end
            obj.thickness = thickness;
            obj.doping_type = opts.doping_type;
            obj.doping_A = opts.doping_A;
            obj.doping_m = opts.doping_m;
            obj.doping_x0 = opts.doping_x0;
            obj.material = opts.material;
            obj.name = opts.name;
        end

        function tf = is_donor(obj)
            tf = obj.doping_type == "donor";
        end

        function tf = is_acceptor(obj)
            tf = obj.doping_type == "acceptor";
        end
    end
end
