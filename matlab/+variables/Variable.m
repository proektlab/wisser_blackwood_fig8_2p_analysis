classdef (Abstract) Variable < matlab.mixin.Heterogeneous
    % Defines something that can be read from VR result structs and that calcium data can be plotted
    % against. Examples:
    %  - time relative to start of trial
    %  - distance from start of trial
    %  - distance from specific cue
    %  - velocity in a certain direction or overall speed
    % Calling the method get_vals(s_behav, k_trial) with a VR results struct and a trial number
    %   returns the variable for that trial and the corresponding VR frames.
    
    properties
        Name string
        Unit string
    end

    methods
        function label = get_label(obj)
            % Get y-axis label for this variable
            if obj.Unit == ""
                label = obj.Name;
            else
                label = sprintf("%s (%s)", obj.Name, obj.Unit);
            end
        end
    end

    methods (Abstract)
        [vals, frames] = get_vals(obj, s_behav, k_trial, trial_scan_mapping)
        % trial_scan_mapping is an entry of the output from get_vr_times_for_scans_per_trial,
        % i.e. a scalar struct with vector frame_scans and griddedInterpolant scan2frame.
    end
end

