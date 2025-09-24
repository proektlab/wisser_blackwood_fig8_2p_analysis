classdef TimeFromStart < variables.Variable
    properties
        MaxTime double {mustBeScalarOrEmpty}
        MaxFrame double {mustBePositive, mustBeInteger, mustBeScalarOrEmpty}
        FillMissingFrames (1,1) logical
    end

    methods
        function obj = TimeFromStart(opts)
            arguments
                opts.max_time double {mustBeScalarOrEmpty} = []
                opts.max_frame double {mustBePositive, mustBeInteger, mustBeScalarOrEmpty} = []
                opts.fill_missing_frames (1,1) logical = false  % fill up to max_frame with nans
            end
            obj.Name = "Time from trial start";
            obj.Unit = "s";
            obj.MaxTime = opts.max_time;
            obj.MaxFrame = opts.max_frame;

            if opts.fill_missing_frames && isempty(opts.max_frame)
                error('max_frame must be provided (positive integer) to use fill_missing_frames');
            end

            obj.FillMissingFrames = opts.fill_missing_frames;
        end

        function [vals, frames] = get_vals(obj, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            vals = s_behav.trial_times{k_trial}(:);
            vals = vals - vals(1); % depends on version whether it starts at 0

            b_include = true(size(vals));
            if ~isempty(obj.MaxTime)
                b_include = b_include & vals <= obj.MaxTime;
            end

            if ~isempty(obj.MaxFrame)
                b_include(obj.MaxFrame + 1:end) = false;
            end

            vals = vals(b_include);
            frames = find(b_include);

            if obj.FillMissingFrames && ~isempty(obj.MaxFrame) && frames(end) < obj.MaxFrame
                % fill in with nans to get up to requested number of frames
                vals = [vals; nan(obj.MaxFrame - frames(end), 1)];
                frames = (1:obj.MaxFrame)';
            end
        end
    end
end