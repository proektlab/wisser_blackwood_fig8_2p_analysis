classdef GoodQuality < trial_subsets.TrialSubset
    methods
        function obj = GoodQuality
            obj.Name = "good quality";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = s_behav.good_quality == 1;
        end
    end
end