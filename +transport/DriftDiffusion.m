classdef DriftDiffusion < handle
    properties
        material
        use_high_field_diffusion (1,1) logical = true
    end

    methods
        function obj = DriftDiffusion(material, opts)
            arguments
                material
                opts.use_high_field_diffusion (1,1) logical = true
            end
            obj.material = material;
            obj.use_high_field_diffusion = opts.use_high_field_diffusion;
        end

        function v = drift_velocity(obj, E, carrier_type)
            E_abs = abs(E);
            if carrier_type == "electron"
                mu = obj.material.mu_n;
                vsat = obj.material.vsat_n;
                sgn = -sign(E);
            else
                mu = obj.material.mu_p;
                vsat = obj.material.vsat_p;
                if E ~= 0
                    sgn = sign(E);
                else
                    sgn = 0.0;
                end
            end
            if E_abs < 1e-10
                v = 0.0;
                return;
            end
            v = sgn * mu * E_abs / (1.0 + E_abs / vsat);
        end

        function D = diffusion_coefficient(obj, E, carrier_type)
            if carrier_type == "electron"
                mu = obj.material.mu_n;
                vsat = obj.material.vsat_n;
            else
                mu = obj.material.mu_p;
                vsat = obj.material.vsat_p;
            end
            vth = core.Constants.VT(obj.material.T);
            D0 = mu * vth;
            if ~obj.use_high_field_diffusion || abs(E) < 1e-10
                D = D0;
                return;
            end
            D = D0 * (1.0 + 2.0 * (abs(E) / vsat)^2);
        end

        function dx = step(obj, carrier, E_local, dt, x_left, x_right)
            carrier.E = E_local;
            v_d = obj.drift_velocity(E_local, carrier.typ);
            carrier.v = v_d;
            D = obj.diffusion_coefficient(E_local, carrier.typ);
            dx_step = v_d * dt + sqrt(2.0 * D * dt) * randn();
            carrier.move(dx_step, dt);
            if carrier.dead_space > 0
                carrier.dead_space = carrier.dead_space - abs(dx_step);
                if carrier.dead_space < 0
                    carrier.dead_space = 0.0;
                end
            end
            carrier.exit_check(x_left, x_right);
            dx = dx_step;
        end
    end
end
