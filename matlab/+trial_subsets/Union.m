classdef Union < trial_subsets.TrialSubset
    properties
        Subsets (1,:) trial_subsets.TrialSubset = trial_subsets.TrialSubset.empty(1, 0)
    end
    
    methods
        function obj = Union(subsets)
            arguments (Repeating)
                subsets (1,1) trial_subsets.TrialSubset
            end

            obj.Subsets = horzcat(subsets{:});
            obj.Name = strjoin([obj.Subsets.Name], " OR ");
        end

        function filter = get_particular_filter(obj, s_behav)
            filter = false(length(s_behav.trial_times), 1);
            % combine subset filters
            for subset = obj.Subsets
                filter = filter | subset.get_mask(s_behav);
            end
        end
    end
end