classdef TimingJitter
    methods (Static)
        function t_detect = extract_detection_times(result)
            if isfield(result, "t_detect")
                t_detect = result.t_detect;
            else
                t_detect = [];
            end
        end

        function s = statistics(t_detect)
            if isempty(t_detect)
                s = struct("mean", NaN, "std", NaN, "min", NaN, "max", NaN, "N", 0);
                return;
            end
            s = struct("mean", mean(t_detect), "std", std(t_detect), ...
                "min", min(t_detect), "max", max(t_detect), "N", length(t_detect));
        end

        function p = percentiles(t_detect, prct)
            arguments
                t_detect (:,1) double
                prct (1,:) double = [10, 50, 90]
            end
            if isempty(t_detect)
                p = struct();
                for i = 1:length(prct)
                    p.(sprintf("t%d", round(prct(i)))) = NaN;
                end
                return;
            end
            vals = prctile(t_detect, prct);
            p = struct();
            for i = 1:length(prct)
                p.(sprintf("t%d", round(prct(i)))) = vals(i);
            end
        end

        function w = fwhm(t_detect, opts)
            arguments
                t_detect (:,1) double
                opts.bins (1,1) double = 100
            end
            if length(t_detect) < 2
                w = NaN;
                return;
            end
            [counts, edges] = histcounts(t_detect, opts.bins);
            half_max = max(counts) / 2.0;
            above_edges = edges(1:end-1);
            above = above_edges(counts >= half_max);
            if length(above) < 2
                w = NaN;
                return;
            end
            w = above(end) - above(1);
        end
    end
end
