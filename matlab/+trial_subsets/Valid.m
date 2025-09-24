classdef Valid < trial_subsets.TrialSubset
    methods
        function obj = Valid()
            obj.Name = "valid response";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = ~isnan(s_behav.correct);
        end
    end
end