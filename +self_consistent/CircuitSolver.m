classdef CircuitSolver < handle
    properties
        Vbias (1,1) double
        Rq (1,1) double = 1e5
        Cspad (1,1) double = 1e-15
        Vbr (1,1) double = 0.0
        I_av (1,1) double = 0.0
        Vspad (1,1) double
    end

    properties (Dependent)
        tau (1,1) double
        Vex (1,1) double
        is_quenched (1,1) logical
    end

    methods
        function obj = CircuitSolver(opts)
            arguments
                opts.Vbias (1,1) double
                opts.Rq (1,1) double = 1e5
                opts.Cspad (1,1) double = 1e-15
                opts.Vbr (1,1) double = 0.0
            end
            obj.Vbias = opts.Vbias;
            obj.Rq = opts.Rq;
            obj.Cspad = opts.Cspad;
            obj.Vbr = opts.Vbr;
            obj.Vspad = opts.Vbias;
        end

        function val = get.tau(obj)
            val = obj.Rq * obj.Cspad;
        end

        function val = get.Vex(obj)
            val = obj.Vspad - obj.Vbr;
        end

        function tf = get.is_quenched(obj)
            tf = obj.Vspad < obj.Vbr;
        end

        function update(obj, I_av_in, dt)
            obj.I_av = I_av_in;
            dV = (obj.Vbias - obj.Vspad) / obj.Rq - obj.I_av;
            obj.Vspad = obj.Vspad + (dt / obj.Cspad) * dV;
        end

        function V = recharge_voltage(obj, t, V0)
            arguments
                obj
                t (1,1) double
                V0 (1,1) double = []
            end
            if isempty(V0)
                V0 = obj.Vspad;
            end
            V = obj.Vbias - (obj.Vbias - V0) * exp(-t / obj.tau);
        end

        function tq = quench_time(obj, V0, Vtarget)
            arguments
                obj
                V0 (1,1) double = []
                Vtarget (1,1) double = []
            end
            if isempty(V0)
                V0 = obj.Vspad;
            end
            if isempty(Vtarget)
                Vtarget = obj.Vbr + 0.1;
            end
            num = obj.Vbias - V0;
            den = max(obj.Vbias - Vtarget, 1e-30);
            if num <= 0 || den <= 0 || num / den <= 0
                tq = 0.0;
            else
                tq = obj.tau * log(num / den);
            end
        end
    end
end
