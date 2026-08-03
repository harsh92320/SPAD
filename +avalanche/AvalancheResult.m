classdef AvalancheResult
    properties
        triggered (1,1) logical
        Q_av (1,1) double
    end
    methods
        function obj = AvalancheResult(triggered, Q_av)
            obj.triggered = triggered;
            obj.Q_av = Q_av;
        end
    end
end
