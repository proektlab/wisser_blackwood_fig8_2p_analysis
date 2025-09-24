classdef LeftTurn < trial_subsets.TrialSubset
    methods
        function obj = LeftTurn()
            obj.Name = "left turn";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = s_behav.responses == 0;
        end
    end
end