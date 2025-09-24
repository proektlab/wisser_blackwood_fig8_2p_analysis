classdef CorrectTurn < trial_subsets.TrialSubset
    methods
        function obj = CorrectTurn()
            obj.Name = "correct turn";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = s_behav.correct == true;
        end
    end
end