classdef FirstN < trial_subsets.TrialSubset
    properties
        N (1,1) double {mustBeInteger}
    end

    methods
        function obj = FirstN(n, opts)
            arguments
                n (1,1) double {mustBeInteger}
                opts.of (1,1) trial_subsets.TrialSubset = trial_subsets.All
            end

            obj.N = n;
            obj.Supersets = opts.of;
            obj.Name = sprintf("first %d of %s", n, opts.of.Name);
        end

        function mask = get_mask(obj, s_behav)
            if ~isempty(obj.Supersets)
                % take first N after applying other filters
                mask = true(length(s_behav.trial_times), 1);

                % apply superset filters
                for superset = obj.Supersets
                    mask = mask & superset.get_mask(s_behav);
                end
                
                % find the nth (or last) included trial and set rest of mask to false
                first_n_included = find(mask, obj.N);
                last_to_keep = first_n_included(end);
                mask(last_to_keep + 1:end) = false;
            else
                mask = false(length(s_behav.trial_times), 1);
                mask(1:obj.N) = true;
            end
        end

        function filter = get_particular_filter(~, ~)
            % implement abstract method as no-op since it's not used in this case
            filter = [];
        end
    end
end