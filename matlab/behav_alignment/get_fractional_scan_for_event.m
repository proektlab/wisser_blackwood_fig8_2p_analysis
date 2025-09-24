function scan_frac = get_fractional_scan_for_event(scan_info, event_line, on_off)
% For a given event type (e.g. start or end of trial), get fractional
% scan number when it occurred
% eventLine class is an enum defined in cue-learning-virmen-expcode (private repo)
% as of jan/2025 it is just: Trial=1, Cue=2, Reward=3, Punishment=4

arguments
    scan_info (1,1) struct
    event_line (1,1) eventLine
    on_off (1,1) string {mustBeMember(on_off, ["on", "off"])}
end

if on_off == "on"
    event_bit = event_line.get_event_on_bit();
else
    event_bit = event_line.get_event_off_bit();
end

event_ind = find(bitget(scan_info.event_id, event_bit));
if ~isscalar(event_ind)
    scan_frac = [];
    return
end

scan_num = scan_info.frame(event_ind);
line_num = scan_info.line(event_ind);

% convert to decimal (fraction through the scan)
scan_frac = frameline2scanfrac(scan_info, scan_num, line_num);

end