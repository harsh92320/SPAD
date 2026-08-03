classdef Exceptions
    methods (Static)
        function throwConfigError(msg)
            error("SPAD:ConfigError", "ConfigError: %s", msg);
        end

        function throwPhysicsError(msg)
            error("SPAD:PhysicsError", "PhysicsError: %s", msg);
        end

        function throwConvergenceError(msg)
            error("SPAD:ConvergenceError", "ConvergenceError: %s", msg);
        end
    end
end
