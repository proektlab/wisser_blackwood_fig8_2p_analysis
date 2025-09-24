function [s, imaged_trial_mask] = get_vr_times_for_scans_per_trial(mouse_id, sess_id_or_name, rec_type, s_behav, trial_mask)
% for each trial in a session, get a function to convert scan numbers to VR frame numbers,
% as well as the scan number corresponding to each VR frame.
% Also get a table of events that occurred during the trial 
% (including name, line number, on/off, scan/line and VR frame).
% eventLine class is an enum defined in cue-learning-virmen-expcode (private repo)
% as of jan/2025 it is just: Trial=1, Cue=2, Reward=3, Punishment=4
% Here, each plane is considered a separate "scan".
% results are in the fields 'scan2frame' and 'frame_scans' of a struct array.
% second output imaged_trial_mask is a vector of the same length as trial_mask
%   that is false for any trial that is either not included in trial_mask or not imaged.

arguments
    mouse_id (1,1) string
    sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}
    rec_type (1,1) string = "learning_ppc"
    s_behav (1,1) struct = load_vr_data(mouse_id, sess_id_or_name, rec_type=rec_type)
    trial_mask logical {mustBeVector} = true(length(s_behav.trial_times), 1)
end

% get trial mask to apply on the full set of VR trials
trial_numbers = find(trial_mask);
n_trials = length(trial_numbers);
imaging_trial_numbers = nan(n_trials, 1);

% apply trial mask to subset of trials that were imaged
trial_mask_of_imaged = trial_mask(s_behav.was_imaged);
imaged_trial_mask = s_behav.was_imaged & trial_mask;  % intersection of trial_mask and was_imaged
imaging_trial_numbers(s_behav.was_imaged(trial_mask)) = find(trial_mask_of_imaged) - 1;

% get which frame end of trial/freeze point was reached for each trial
freeze_frames = get_freeze_frames(s_behav, trial_mask);

s = struct('scan2frame', cell(n_trials, 1), ...
           'frame_scans', cell(n_trials, 1), ...
           'events', cell(n_trials, 1));

events = load_events(mouse_id, sess_id_or_name, rec_type=rec_type);

for kT = 1:n_trials  % kT is of trials included in trial_mask
    trial_num = trial_numbers(kT);  % trial_num is over all trials
    % skip un-imaged trials and those with no freeze time (just the last trial in the session)
    if ~s_behav.was_imaged(trial_num) || isnan(s_behav.freeze_times(trial_num))
        imaged_trial_mask(trial_num) = false;
        continue
    end
    assert(~isnan(imaging_trial_numbers(kT)), 'trial number should not be nan for imaged trials');
    freeze_frame = freeze_frames(kT);

    % re-base trial times to freeze time so we can use the freeze event time to match to scans below
    tt = s_behav.trial_times{trial_num};
    trial_times_rel_to_freeze = tt - tt(freeze_frame);

    % load events
    event_table = events(events.imaging_trial_number == imaging_trial_numbers(kT), :);

    % locate which scan/line each trial freeze frame occurred on
    % this is super hacky because the time from trial_start_time to
    % the first VR frame wasn't properly saved
    trial_off_event = event_table(event_table.type == "Trial" & event_table.on_off == "off", :);
    if isempty(trial_off_event)
        imaged_trial_mask(trial_num) = false;
        continue;
    end

    freeze_scan_frac = trial_off_event.scan_frac;
    trial_scan_times = s_behav.trial_scans_ms{trial_num}; %time since trial started (as defined in virmen code)...
    % for every laser scan time at start of frame
    freeze_from_start_ms = interp1(1:length(trial_scan_times), trial_scan_times, freeze_scan_frac, 'linear');
    frames_rel_to_start_ms = trial_times_rel_to_freeze * 1000 + freeze_from_start_ms;
    
    % now translate milliseconds relative to start into scan numbers
    frame_scans = interp1(trial_scan_times, 1:length(trial_scan_times), frames_rel_to_start_ms, 'linear');
    b_valid = ~isnan(frame_scans);  % discard nans which are past the end of scanning

    % make function to translate scan numbers back to VR frame numbers
    scan2frame = griddedInterpolant(frame_scans(b_valid), find(b_valid));

    % add interpolated vr_frame to events table
    event_table.vr_frame = scan2frame(event_table.scan_frac);

    s(kT).frame_scans = frame_scans;
    s(kT).scan2frame = scan2frame;
    s(kT).events = event_table;
end

end
