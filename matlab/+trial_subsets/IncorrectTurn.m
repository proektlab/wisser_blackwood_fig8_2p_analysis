classdef IncorrectTurn < trial_subsets.TrialSubset
    methods
        function obj = IncorrectTurn()
            obj.Name = "incorrect turn";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = s_behav.correct == false;
        end
    end
end