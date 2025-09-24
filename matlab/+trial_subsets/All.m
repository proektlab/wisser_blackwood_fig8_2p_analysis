classdef All < trial_subsets.TrialSubset
    methods
        function obj = All()
            obj.Name = "all";
        end

        function filter = get_particular_filter(~, s_behav)
            % don't include any trial that doesn't have a freeze time
            filter = ~isnan(s_behav.freeze_times);
        end
    end
end