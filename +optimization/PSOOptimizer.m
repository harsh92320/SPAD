classdef PSOOptimizer < handle
    properties
        n (1,1) double
        dim (1,1) double
        bounds (:,2) double
        w (1,1) double = 0.7
        c1 (1,1) double = 1.5
        c2 (1,1) double = 1.5
        max_iter (1,1) double = 50
        x (:,:) double
        v (:,:) double
        p_best (:,:) double
        p_best_val (:,1) double
        g_best (:,1) double
        g_best_val (1,1) double = -inf
        history (:,1) double = []
    end

    methods
        function obj = PSOOptimizer(particles, dims, bounds_mat, opts)
            arguments
                particles (1,1) double
                dims (1,1) double
                bounds_mat (:,2) double
                opts.w (1,1) double = 0.7
                opts.c1 (1,1) double = 1.5
                opts.c2 (1,1) double = 1.5
                opts.max_iter (1,1) double = 50
            end
            obj.n = particles;
            obj.dim = dims;
            obj.bounds = bounds_mat;
            obj.w = opts.w;
            obj.c1 = opts.c1;
            obj.c2 = opts.c2;
            obj.max_iter = opts.max_iter;

            obj.x = zeros(particles, dims);
            obj.v = zeros(particles, dims);
            for d = 1:dims
                lo = bounds_mat(d, 1); hi = bounds_mat(d, 2);
                obj.x(:, d) = lo + rand(particles, 1) * (hi - lo);
                obj.v(:, d) = (rand(particles, 1) - 0.5) * (hi - lo) * 0.1;
            end

            obj.p_best = obj.x;
            obj.p_best_val = -inf(particles, 1);
            obj.g_best = obj.x(1, :)';
            obj.g_best_val = -inf;
        end

        function [g_best_out, g_best_val_out, hist_out] = optimize(obj, cost_function)
            for it = 1:obj.max_iter
                for i = 1:obj.n
                    [val, ~] = cost_function(obj.x(i, :));
                    if val > obj.p_best_val(i)
                        obj.p_best_val(i) = val;
                        obj.p_best(i, :) = obj.x(i, :);
                    end
                    if val > obj.g_best_val
                        obj.g_best_val = val;
                        obj.g_best = obj.x(i, :)';
                    end
                end
                obj.history(end+1) = obj.g_best_val;
                fprintf("PSO iter %3d/%d  best J = %.4e\n", it, obj.max_iter, obj.g_best_val);

                r1 = rand(obj.n, obj.dim);
                r2 = rand(obj.n, obj.dim);
                obj.v = obj.w * obj.v ...
                    + obj.c1 * r1 .* (obj.p_best - obj.x) ...
                    + obj.c2 * r2 .* (obj.g_best' - obj.x);
                obj.x = obj.x + obj.v;
                for d = 1:obj.dim
                    obj.x(:, d) = max(min(obj.x(:, d), obj.bounds(d, 2)), obj.bounds(d, 1));
                end
            end

            g_best_out = obj.g_best;
            g_best_val_out = obj.g_best_val;
            hist_out = obj.history;
        end
    end
end
