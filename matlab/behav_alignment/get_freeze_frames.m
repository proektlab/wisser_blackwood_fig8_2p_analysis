function freeze_frames = get_freeze_frames(session_results, trial_mask_or_inds)
% Find which frame end_trial_and_freeze was called on for each trial, i.e. when
% the trial end event was sent (if any)
% Input is a scalar struct from saved concatenated behavioral results.

if ~exist('trial_mask_or_inds', 'var') || isempty(trial_mask_or_inds)
    trial_mask_or_inds = true(length(session_results.trial_pos), 1);
end

if islogical(trial_mask_or_inds)
    trial_inds = find(trial_mask_or_inds);
else
    trial_inds = trial_mask_or_inds;
end

if isfield(session_results, 'freeze_frames')
    freeze_frames = session_results.freeze_frames(trial_inds);
    return
end

if isfield(session_results, 'freeze_time_rel')
    % just get the frame corresponding to each time
    freeze_frames_cell = arrayfun(@(tt, ftr) find(tt{1} >= ftr, 1), ...
        session_results.trial_times(trial_inds), session_results.freeze_time_rel(trial_inds), 'uni', false);
else
    % otherwise, guess based on when the position stopped changing
    pos_aug = cellfun(@(pos, ang) [pos, ang(:)], ...
        session_results.trial_pos(trial_inds), session_results.trial_angles(trial_inds), 'uni', false);
    
    pos_aug_diff = cellfun(@diff, pos_aug, 'uni', false);
    freeze_frames_cell = cellfun(@(pad) find(~all(pad == 0, 2), 1, 'last'), pos_aug_diff, 'uni', false);
end

freeze_frames_cell(cellfun('isempty', freeze_frames_cell)) = {nan};
freeze_frames = cell2mat(freeze_frames_cell);

end

