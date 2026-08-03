classdef MonteCarloTransport < handle
    properties
        T (1,1) double = 300.0
        n_particles (1,1) double = 1000
        dt (1,1) double = 1e-15
        n_steps (1,1) double = 1000
    end

    methods
        function obj = MonteCarloTransport(opts)
            arguments
                opts.T (1,1) double = 300.0
                opts.n_particles (1,1) double = 1000
                opts.dt (1,1) double = 1e-15
                opts.n_steps (1,1) double = 1000
            end
            obj.T = opts.T;
            obj.n_particles = opts.n_particles;
            obj.dt = opts.dt;
            obj.n_steps = opts.n_steps;
        end

        function x = init_particles(~, n_particles, x_min, x_max)
            x = x_min + (x_max - x_min) * rand(n_particles, 1);
        end

        function v = init_velocities(obj, n_particles)
            vth = sqrt(core.Constants.KB * obj.T / (0.26 * core.Constants.M0));
            v = vth * randn(n_particles, 1);
        end
    end
end
