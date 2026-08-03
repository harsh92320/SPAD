classdef TunnelingModel < handle
    properties
        T    (1,1) double = 300.0
        N_T  (1,1) double = 1e12
        Eg_mulp  (1,1) double = 1.35
        mc_mulp  (1,1) double = 0.041
        mh_mulp  (1,1) double = 0.4
    end

    properties (Access = private)
        A     (1,1) double
        B_btbt (1,1) double
    end

    methods
        function obj = TunnelingModel(opts)
            arguments
                opts.T    (1,1) double {mustBePositive} = 300.0
                opts.N_T  (1,1) double {mustBeNonnegative} = 1e12
                opts.Eg_mulp (1,1) double {mustBePositive} = 1.35
                opts.mc_mulp (1,1) double {mustBePositive} = 0.041
                opts.mh_mulp (1,1) double {mustBePositive} = 0.4
            end
            obj.T = opts.T;
            obj.N_T = opts.N_T;
            obj.Eg_mulp = opts.Eg_mulp;
            obj.mc_mulp = opts.mc_mulp;
            obj.mh_mulp = opts.mh_mulp;

            q_val = core.Constants.Q;
            hbar_val = core.Constants.HBAR;
            m0_val = core.Constants.M0;

            Eg_J = obj.Eg_mulp * q_val;
            mc_kg = obj.mc_mulp * m0_val;
            mh_kg = obj.mh_mulp * m0_val;
            mR = mc_kg * mh_kg / (mc_kg + mh_kg);

            obj.A = q_val^3 * sqrt(2.0 * mR / Eg_J) / (4.0 * pi^3 * hbar_val^2);
            obj.B_btbt = pi * sqrt(mR / 2.0) * Eg_J^1.5 / (2.0 * q_val * hbar_val);
        end

        function J = btbt_current(obj, F)
            arguments
                obj
                F (:,1) double
            end
            F_SI = F * 100.0;
            J_SI = zeros(size(F_SI));
            mask = F_SI > 1e7;
            J_SI(mask) = obj.A * F_SI(mask).^2 .* exp(-obj.B_btbt ./ F_SI(mask));
            J = J_SI * 1e-6;
        end

        function J = tat_current(obj, F, opts)
            arguments
                obj
                F (:,1) double
                opts.Eg_mulp (1,1) double = obj.Eg_mulp
                opts.mc_mulp (1,1) double = obj.mc_mulp
                opts.mh_mulp (1,1) double = obj.mh_mulp
                opts.ni_val (1,1) double = 1e10
                opts.tau_val (1,1) double = 1e-6
                opts.a_frac (1,1) double = 0.75
                opts.N_T (1,1) double = 5e15
            end
            q_val = core.Constants.Q;

            E_B_e = (1.0 - opts.a_frac) * opts.Eg_mulp;
            E_B_h = opts.a_frac * opts.Eg_mulp;

            gamma_e = avalanche.TunnelingModel.hurkx_gamma(F, opts.mc_mulp, E_B_e, obj.T);
            gamma_h = avalanche.TunnelingModel.hurkx_gamma(F, opts.mh_mulp, E_B_h, obj.T);
            Gamma_total = gamma_e + gamma_h;

            G_SRH = opts.ni_val / (2.0 * opts.tau_val);
            J = q_val * G_SRH * Gamma_total;
        end
    end

    methods (Static)
        function Gamma = hurkx_gamma(F, m_eff, E_barrier_eV, T)
            arguments
                F            (:,1) double
                m_eff        (1,1) double
                E_barrier_eV (1,1) double
                T            (1,1) double = 300.0
            end

            if E_barrier_eV <= 0.0 || T <= 0.0
                Gamma = zeros(size(F));
                return;
            end

            m0_val = core.Constants.M0;
            q_val = core.Constants.Q;
            hbar_val = core.Constants.HBAR;
            kB_J_K = core.Constants.KB;

            m_kg = m_eff * m0_val;
            E_J = E_barrier_eV * q_val;
            kT_J = kB_J_K * T;
            dE_over_kT = E_J / kT_J;

            F_SI = F * 100.0;

            F0_SI = (4.0 * sqrt(2.0 * m_kg) * E_J^1.5) / (3.0 * q_val * hbar_val);

            Gamma = zeros(size(F_SI));
            x = F_SI / (sqrt(2.0) * F0_SI);

            exp_x2 = exp(x.^2);
            erfc_neg = erfc(-x);
            prod = exp_x2 .* erfc_neg;

            overflow = ~isfinite(prod);
            prod(overflow) = 2.0 * exp_x2(overflow);

            Gamma = dE_over_kT * sqrt(core.Constants.PI / 2.0) .* x .* prod;
            Gamma = max(min(Gamma, 1e20), 0.0);
            Gamma(F < 100.0) = 0.0;
        end
    end
end
