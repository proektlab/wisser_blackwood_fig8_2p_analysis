function description = caiman_var_description(var_name, opts)
% Get a string that describes what var_name (CaImAn output variable) is.

arguments
    var_name (1,1) string
    opts.use_tex (1,1) logical = true
end

if opts.use_tex
    dff_str = "\DeltaF/F";
else
    dff_str = "df/f";
end

switch var_name
    case "F_dff"
        description = dff_str + " from raw signal";
    case "F_dff_denoised"
        description = dff_str + " from denoised signal";
    case "C"
        description = "Denoised calcium dynamics";
    case "S"
        description = "Estimated spike train";
end

end

