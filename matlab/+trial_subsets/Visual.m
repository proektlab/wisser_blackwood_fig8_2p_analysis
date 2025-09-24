classdef Visual < trial_subsets.TrialSubset
    methods
        function obj = Visual
            obj.Name = "visual";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = cellfun(@(tt) all(tt(1:end-1) == 'N') & tt(end) ~= 'N', ...
                s_behav.trial_types);
        end
    end
end