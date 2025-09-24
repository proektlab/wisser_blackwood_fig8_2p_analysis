function [fieldname, friendly_name] = resolve_metric_field(metric_name)
% Get canonical name for a metric (SNR, r-value, cnn, or another column of the cells table)
arguments
    metric_name (1,1) string
end

switch lower(metric_name)
    case {"snr", "snr_comp"}
        fieldname = "snr";
        friendly_name = "SNR";
    case {"r", "r_value", "r_values", "spatial_corr"}
        fieldname = "spatial_corr";
        friendly_name = "spatial correlation";
    case {"cnn", "cnn_preds", "cnn_score"}
        fieldname = "cnn_score";
        friendly_name = "CNN score";
    case {"mean_dff"}
        fieldname = "mean_dff";
        friendly_name = "mean dF/F";
    otherwise
        fieldname = metric_name;
        friendly_name = metic_name;
end

end