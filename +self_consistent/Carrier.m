classdef Carrier < handle
    properties
        x (1,1) double
        typ (1,1) string = "electron"
        v (1,1) double = 0.0
        dead_space (1,1) double = 0.0
        alive (1,1) logical = true
        E (1,1) double = 0.0
        age (1,1) double = 0.0
        ionized (1,1) logical = false
    end

    methods
        function obj = Carrier(opts)
            arguments
                opts.x (1,1) double = 0.0
                opts.typ (1,1) string = "electron"
                opts.v (1,1) double = 0.0
                opts.dead_space (1,1) double = 0.0
                opts.alive (1,1) logical = true
                opts.E (1,1) double = 0.0
                opts.age (1,1) double = 0.0
                opts.ionized (1,1) logical = false
            end
            obj.x = opts.x;
            obj.typ = opts.typ;
            obj.v = opts.v;
            obj.dead_space = opts.dead_space;
            obj.alive = opts.alive;
            obj.E = opts.E;
            obj.age = opts.age;
            obj.ionized = opts.ionized;
        end

        function tf = is_electron(obj)
            tf = obj.typ == "electron";
        end

        function tf = is_hole(obj)
            tf = obj.typ == "hole";
        end

        function val = dead_space_remaining(obj)
            val = obj.dead_space;
        end

        function set_dead_space_remaining(obj, val)
            obj.dead_space = val;
        end

        function reset_dead_space(obj, ld)
            obj.dead_space = ld;
            obj.ionized = true;
        end

        function move(obj, dx, dt)
            obj.x = obj.x + dx;
            obj.age = obj.age + dt;
        end

        function exit_check(obj, x_left, x_right)
            if obj.x < x_left || obj.x > x_right
                obj.alive = false;
            end
        end
    end
end
