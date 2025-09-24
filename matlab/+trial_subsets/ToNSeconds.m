classdef ToNSeconds < trial_subsets.TrialSubset
    properties
        NSeconds (1,1) double
    end

    methods
        function obj = ToNSeconds(n, opts)
            arguments
                n (1,1) double
                opts.of (1,1) trial_subsets.TrialSubset = trial_subsets.All
            end

            obj.NSeconds = n;
            obj.Supersets = opts.of;
            obj.Name = sprintf("%s, up to %g seconds", opts.of.Name, n);
        end

        function mask = get_mask(obj, s_behav)
            % take first N after applying other filters
            mask = true(length(s_behav.trial_times), 1);

            % apply superset filters
            for superset = obj.Supersets
                mask = mask & superset.get_mask(s_behav);
            end
            
            % add trials until we hit NSeconds seconds and set rest of mask to false
            included_trials = find(mask);                
            cum_time = 0;
            last_to_keep = [];
            for kT = 1:length(included_trials)
                tt = s_behav.trial_times{included_trials(kT)};
                cum_time = cum_time + tt(end) - tt(1);
                if cum_time >= obj.NSeconds
                    last_to_keep = included_trials(kT);
                    break
                end
            end

            if ~isempty(last_to_keep)
                mask(last_to_keep + 1:end) = false;
            end
        end

        function filter = get_particular_filter(~, ~)
            % implement abstract method as no-op since it's not used in this case
            filter = [];
        end
    end
end