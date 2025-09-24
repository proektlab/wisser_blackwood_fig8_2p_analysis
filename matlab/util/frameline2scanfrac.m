function scan_frac = frameline2scanfrac(scan_info, frame, line)
% convert event times in frame/line numbers to fractional frame
arguments
    scan_info (1,1) struct
    frame double
    line double
end

if scan_info.scanmode == 0  % bidirectional
    lines_per_scan = scan_info.recordsPerBuffer * 2;
else
    lines_per_scan = scan_info.recordsPerBuffer;
end
scan_frac = frame + (line ./ lines_per_scan) + 1;  % account for 0-based frames

end