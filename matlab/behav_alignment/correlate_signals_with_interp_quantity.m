function corrs = correlate_signals_with_interp_quantity(signals, interp_quantity)
% compute a vector of correlation coefficients between signals for each ROI and a
% quantity that has been separately interpolated for each ROI.
% both inputs should be n_neurons x n_times.

n_rois = size(signals, 1);
corrs = arrayfun(@(k_roi) corr(signals(k_roi, :)', interp_quantity(k_roi, :)', 'Rows', 'complete'), 1:n_rois);

end