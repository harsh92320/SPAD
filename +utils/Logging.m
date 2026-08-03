classdef Logging < handle
    properties (SetAccess = private)
        name (1,1) string
    end

    properties (Access = private)
        logLevel (1,1) double = 1
    end

    properties (Constant, Access = private)
        DEBUG = 0
        INFO  = 1
        WARN  = 2
        ERROR = 3
    end

    methods
        function obj = Logging(name)
            arguments
                name (1,1) string = "spad"
            end
            obj.name = name;
        end

        function debug(obj, msg, varargin)
            if obj.logLevel <= obj.DEBUG
                fprintf("[%s] DEBUG    %s\n", obj.name, sprintf(msg, varargin{:}));
            end
        end

        function info(obj, msg, varargin)
            if obj.logLevel <= obj.INFO
                fprintf("[%s] INFO     %s\n", obj.name, sprintf(msg, varargin{:}));
            end
        end

        function warn(obj, msg, varargin)
            if obj.logLevel <= obj.WARN
                fprintf("[%s] WARNING  %s\n", obj.name, sprintf(msg, varargin{:}));
            end
        end

        function error(obj, msg, varargin)
            if obj.logLevel <= obj.ERROR
                fprintf("[%s] ERROR    %s\n", obj.name, sprintf(msg, varargin{:}));
            end
        end

        function setLevel(obj, level)
            arguments
                obj
                level (1,1) double
            end
            obj.logLevel = level;
        end
    end
end
