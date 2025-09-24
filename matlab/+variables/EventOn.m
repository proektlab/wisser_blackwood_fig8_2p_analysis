classdef EventOn < variables.Variable
    properties
        EventLine (1,1) eventLine = eventLine.Trial
    end

    methods
        function obj = EventOn(event_line)
            arguments
                % eventLine class is an enum defined in cue-learning-virmen-expcode (private repo)
                % as of jan/2025 it is just: Trial=1, Cue=2, Reward=3, Punishment=4
                event_line (1,1) eventLine  % double (1-based) will be automatically converted
            end
            obj.EventLine = event_line;
            event_name = string(event_line);  % string representation of enum
            obj.Name = event_name;
            obj.Unit = "";
        end

        function [vals, frames] = get_vals(obj, s_behav, k_trial, trial_scan_mapping)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            % find frames between on event and off event
            frames = 1:length(s_behav.trial_times{k_trial});
            event_table = trial_scan_mapping.events;
            if ~istable(event_table)
                error('Cannot get EventOn values for non-imaged trial');
            end
            events = sortrows(event_table(event_table.type == string(obj.EventLine), :), "vr_frame");

            % assume off to start and apply events in order
            vals = false(size(frames));
            for kE = 1:height(events)
                if events{kE, "on_off"} == "on"
                    vals(floor(events{kE, "vr_frame"}):end) = true;
                else
                    vals(floor(events{kE, "vr_frame"}):end) = false;
                end
            end
        end
    end
end
