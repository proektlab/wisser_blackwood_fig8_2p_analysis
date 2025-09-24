classdef TimeFromCue < variables.Variable
    properties
        TimeRange (1,2) double
        FrameRange (1,2) double
        FillMissingFrames (1,1) logical
    end

    methods
        function obj = TimeFromCue(opts)
            arguments
                opts.time_range (1,2) double = [-inf, inf]
                opts.frame_range (1,2) double = [-inf, inf]  % relative to cue frame
                opts.fill_missing_frames (1,1) logical = false  % fill to frame_range with nans
            end
            obj.Name = "Time before/after cue was passed";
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

            % get y positions 
            ypos_var = variables.YPosFromCue;
            [ypos, ypos_frames] = ypos_var.get_vals(s_behav, k_trial);
            first_passed = find(ypos >= 0, 1);
            if isempty(first_passed)
                % cue was never passed - return nothing
                if obj.FillMissingFrames
                    warning('Cue not passed on session %d, trial %d - returning empty array for TimeFromCue', ...
                        s_behav.imaging_session_id, k_trial);
                end
                frames = zeros(0, 1);
                vals = zeros(0, 1);
                return
            end

            if first_passed == 1
                % just say cue passed exactly on the first frame
                passed_frame = ypos_frames(1);
            else
                % interpolate to get fractional frame when ypos == 0
                passed_frame = interp1(ypos(first_passed+[-1, 0]), ypos_frames(first_passed+[-1, 0]), 0);
            end           

            % get times
            t_from_start_var = variables.TimeFromStart;
            [t_from_start, t_frames] = t_from_start_var.get_vals(s_behav, k_trial);
            assert(length(ypos_frames) == length(t_frames) && all(ypos_frames(:) == t_frames(:)), ...
                'Both YPosFromCue and TimeFromStart should give values for all frames');
            
            % make relative to when cue was passed
            t_from_start_cue = interp1(t_frames, t_from_start, passed_frame);
            vals = t_from_start(:) - t_from_start_cue;
            frames = t_frames(:);
            frames_rel = frames - passed_frame;

            % enforce options
            b_use = vals >= obj.TimeRange(1) & vals <= obj.TimeRange(end);
            b_use = b_use & frames_rel >= obj.FrameRange(1) & frames_rel <= obj.FrameRange(end);

            vals = vals(b_use);
            frames = frames(b_use);

            if obj.FillMissingFrames
                frames_filled = round(passed_frame + (obj.FrameRange(1):obj.FrameRange(2)))';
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