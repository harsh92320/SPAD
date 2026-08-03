classdef FieldCache < handle
    properties
        cache containers.Map
        maxlen (1,1) double
        keys (:,1) double = []
    end

    methods
        function obj = FieldCache(opts)
            arguments
                opts.maxlen (1,1) double = 200
            end
            obj.cache = containers.Map("KeyType", "double", "ValueType", "any");
            obj.maxlen = opts.maxlen;
        end

        function val = get(obj, Vbias)
            Vkey = round(Vbias, 6);
            if obj.cache.isKey(Vkey)
                val = obj.cache(Vkey);
            else
                val = [];
            end
        end

        function put(obj, Vbias, value)
            Vkey = round(Vbias, 6);
            obj.cache(Vkey) = value;
            obj.keys = [obj.keys; Vkey];
            if length(obj.keys) > obj.maxlen
                k0 = obj.keys(1);
                obj.cache.remove(k0);
                obj.keys = obj.keys(2:end);
            end
        end

        function phi_guess = interpolate_guess(obj, Vbias)
            if obj.cache.Count == 0
                phi_guess = [];
                return;
            end
            all_keys = obj.keys;
            [~, idx] = min(abs(all_keys - Vbias));
            nearest = all_keys(idx);
            if abs(nearest - Vbias) < 3.0
                val = obj.cache(nearest);
                phi_guess = val{1};
            else
                phi_guess = [];
            end
        end

        function clear(obj)
            obj.cache.remove(obj.cache.keys);
            obj.keys = [];
        end

        function n = count(obj)
            n = obj.cache.Count;
        end
    end
end
