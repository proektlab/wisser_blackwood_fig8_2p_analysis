classdef TimeFromEnd < variables.Variable
    properties
        TimeRange double
        FrameRange double
        FillMissingFrames (1,1) logical
    end

    methods
        function obj = TimeFromEnd(opts)
            arguments
                opts.time_range (1,2) double = [-inf, inf]  % relative to freeze time
                opts.frame_range (1,2) double = [-inf, inf]
                    % relative to freeze frame
                opts.fill_missing_frames (1,1) logical = false  % fill up to max_frame with nans
            end
            obj.Name = "Time relative to trial end (freeze time)";
            obj.Unit = "s";
            obj.TimeRange = opts.time_range;
            obj.FrameRange = opts.frame_range;

            if opts.fill_missing_frames && ~all(mod(opts.frame_range, 1) == 0)
                error('frame_range must be a finite pair of integers to use fill_missing_frames');
            end

            obj.FillMissingFrames = opts.fill_missing_frames;
        end

        function [vals, frames] = get_vals(obj, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            % get freeze frame based on position info
            freeze_frame = get_freeze_frames(s_behav, k_trial);
            if isnan(freeze_frame)
                % no end time - return nothing
                if obj.FillMissingFrames
                    warning('Freeze time is nan on session %d, trial %d - returning empty array for TimeFromEnd', ...
                        s_behva.imaging_session_id, k_trial);
                end
                frames = zeros(0, 1);
                vals = zeros(0, 1);
                return
            end
            
            vals = s_behav.trial_times{k_trial}(:);
            vals = vals - vals(freeze_frame);
            frames = (1:length(vals))';
            frames_rel = frames - freeze_frame;

            b_include = vals >= obj.TimeRange(1) & vals <= obj.TimeRange(end);
            b_include = b_include & frames_rel >= obj.FrameRange(1) & frames_rel <= obj.FrameRange(2);

            vals = vals(b_include);
            frames = frames(b_include);

            if obj.FillMissingFrames
                % fill in with nans to get up to requested number of frames
                frames_filled = freeze_frame + (obj.FrameRange(1):obj.FrameRange(2))';
                vals_filled = nan(size(frames_filled));
                for kF = 1:length(frames)
                    assert(ismember(frames(kF), frames_filled), 'frames_filled should be a superset of frames');
                    vals_filled(frames_filled == frames(kF)) = vals(kF);
                end

                vals = vals_filled;
                frames = frames_filled;
            end
        end
    end
end