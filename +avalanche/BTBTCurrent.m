classdef BTBTCurrent < avalanche.CurrentComponent
    properties
        Eg_mulp (1,1) double = 1.0
        mc_mulp (1,1) double = 1.0
        mh_mulp (1,1) double = 1.0
        T  (1,1) double = 300.0
        N_T (1,1) double = 1e12
    end

    properties (Access = private)
        tunnel
    end

    methods
        function obj = BTBTCurrent(Eg_mulp, mc_mulp, mh_mulp, opts)
            arguments
                Eg_mulp (1,1) double {mustBePositive}
                mc_mulp (1,1) double {mustBePositive}
                mh_mulp (1,1) double {mustBePositive}
                opts.T  (1,1) double = 300.0
                opts.N_T (1,1) double = 1e12
            end
            obj.Eg_mulp = Eg_mulp;
            obj.mc_mulp = mc_mulp;
            obj.mh_mulp = mh_mulp;
            obj.T = opts.T;
            obj.N_T = opts.N_T;
            obj.tunnel = avalanche.TunnelingModel(...
                T=opts.T, N_T=opts.N_T, ...
                Eg_mulp=Eg_mulp, mc_mulp=mc_mulp, mh_mulp=mh_mulp);
        end

        function J = compute(obj, x, F)
            J = obj.tunnel.btbt_current(F);
        end

        function n = get_name(obj)
            n = "BTBT";
        end
    end
end
