function events = load_events(mouse_id, sess_id_or_name, opts)
% Get a table of events received by the microscope during a scanning session, either by 
% collating from each scan info file or by loading the table if it has already been saved.

arguments
    mouse_id (1,1) string
    sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}
    opts.rec_type (1,1) string = "learning_ppc"
    opts.resave (1,1) logical = false
end

% get numeric ID (irrespective of imaging analysis (tag)) to load VR data
session_id = parse_session_name(sess_id_or_name);

[~, scans_dir, ~] = get_data_dirs(mouse_id, opts.rec_type);
events_file = fullfile(scans_dir, sprintf('%s_%03d_events.mat', mouse_id, session_id));
if ~opts.resave && exist(events_file, 'file')
    load(events_file, 'events');
    if isstruct(events)
        events = from_struct(events);
    end
    return;
end

% not saved, so load and compile events from each scan file 
scan_files = ls(fullfile(scans_dir, sprintf('%s_%03d_???.mat', mouse_id, session_id)));
scan_files = sortrows(scan_files);  % ascending order of trial number
n_trials = size(scan_files, 1);

if n_trials == 0
    error('No trials found');
end

events = cell(n_trials, 1);
for kT = 1:n_trials
    imaging_trial_number = kT - 1;
    assert(strcmp(scan_files(kT, :), sprintf('%s_%03d_%03d.mat', mouse_id, session_id, ...
        imaging_trial_number)), 'Scan info filename does not match expected trial number');
    scan_file = fullfile(scans_dir, scan_files(kT, :));
    load(scan_file, 'info');

    % note - eventLine is an enum which is defined under Z:\eblackwood\experiment_code
    [all_types, all_on_off] = arrayfun(@eventLine.code2events, info.event_id(:), 'uni', false);
    events_per_time = cellfun('length', all_on_off);
    types = vertcat(all_types{:});
    on_off = vertcat(all_on_off{:});
    
    event_table = table;
    event_table.type = types;
    event_table.on_off = on_off;
    event_table.frame = repelem(info.frame, events_per_time, 1);
    event_table.line = repelem(info.line, events_per_time, 1);
    event_table.scan_frac = frameline2scanfrac(info, event_table.frame, event_table.line);
    event_table.imaging_trial_number = repmat(imaging_trial_number, length(types), 1);

    events{kT} = event_table;
end

events = vertcat(events{:});
events_table = events;
events = to_struct(events_table);
save(events_file, 'events');
events = events_table;

end


function events_struct = to_struct(events_table)
% convert events table to struct array so it can be loaded in python
events_table.type = cellstr(string(events_table.type));
events_table.on_off = cellstr(events_table.on_off);
events_struct = table2struct(events_table);
end

function events_table = from_struct(events_struct)
% inverse of to_struct
events_table = struct2table(events_struct);
events_table.type = cellfun(@eventLine, events_table.type);
events_table.on_off = cellfun(@string, events_table.on_off);
end
