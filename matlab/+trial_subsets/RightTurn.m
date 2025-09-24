classdef RightTurn < trial_subsets.TrialSubset
    methods
        function obj = RightTurn()
            obj.Name = "right turn";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = s_behav.responses == 1;
        end
    end
end