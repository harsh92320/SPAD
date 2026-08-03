classdef AfterpulsingModel
    properties
        trap_counts    (1,:) double = [1, 2, 3]
        trap_lifetimes (1,:) double = [1e-8, 1e-7, 1e-6]
        trap_probs     (1,:) double = [0.1, 0.2, 0.3]
        N_T  = []
        tau_c = []
        Vbr (1,1) double = 76.0
    end

    methods
        function obj = AfterpulsingModel(opts)
            arguments
                opts.trap_counts    (1,:) double = [1, 2, 3]
                opts.trap_lifetimes (1,:) double = [1e-8, 1e-7, 1e-6]
                opts.trap_probs     (1,:) double = [0.1, 0.2, 0.3]
                opts.N_T  = []
                opts.tau_c = []
                opts.Vbr (1,1) double = 76.0
            end
            obj.trap_counts = opts.trap_counts;
            obj.trap_lifetimes = opts.trap_lifetimes;
            obj.trap_probs = opts.trap_probs;
            obj.N_T = opts.N_T;
            obj.tau_c = opts.tau_c;
            obj.Vbr = opts.Vbr;
        end

        function val = compute(obj, holdoff)
            if ~isempty(obj.N_T) && ~isempty(obj.tau_c)
                val = obj.afterpulsing_probability(holdoff);
                return;
            end
            val = 0.0;
            for i = 1:length(obj.trap_counts)
                val = val + obj.trap_probs(i) * exp(-holdoff / obj.trap_lifetimes(i));
            end
        end

        function val = afterpulsing_probability(obj, holdoff)
            if isempty(obj.N_T) || isempty(obj.tau_c)
                val = obj.compute(holdoff);
                return;
            end
            val = 1.0 - exp(-obj.N_T * obj.tau_c * (1.0 - exp(-holdoff / obj.tau_c)));
        end

        function dcr_eff = effective_dcr(obj, raw_dcr, holdoff)
            dcr_eff = raw_dcr * (1.0 + obj.afterpulsing_probability(holdoff));
        end

        function h = holdoff_optimal(obj, opts)
            arguments
                obj
                opts.target_ap (1,1) double = 0.01
            end
            nt = obj.N_T;
            if isempty(nt)
                nt = 1e12;
            end
            tc = obj.tau_c;
            if isempty(tc)
                tc = 1e-6;
            end
            if nt * tc < 1e-30
                h = 0.0;
                return;
            end
            arg = 1.0 + log(1.0 - opts.target_ap) / (nt * tc);
            if arg <= 0
                h = tc * 10.0;
                return;
            end
            h = -tc * log(max(arg, 1e-30));
        end
    end
end
