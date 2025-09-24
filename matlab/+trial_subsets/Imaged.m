classdef Imaged < trial_subsets.TrialSubset
    methods
        function obj = Imaged()
            obj.Name = "imaged";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = s_behav.was_imaged;

            % also exclude trials that don't have a trial end event
            mouse_id = s_behav.variables.mouseID;
            session_id = s_behav.imaging_session_id;
            events = load_events(mouse_id, session_id);
            trials_with_end = events{events.type == "Trial" & events.on_off == "off", "imaging_trial_number"};
            imaged_trial_has_end = false(sum(s_behav.was_imaged), 1);
            imaged_trial_has_end(trials_with_end + 1) = true;
            filter(filter) = imaged_trial_has_end;
        end
    end
end