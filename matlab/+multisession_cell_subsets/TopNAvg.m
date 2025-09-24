classdef TopNAvg < multisession_cell_subsets.MultisessionCellSubset
    % From the given superset of ROIs, take the top N that have the highest average score on the
    % given metric across sessions.
    properties
        N (1,1) double {mustBeInteger, mustBePositive} = 1
        Metric (1,1) string
        Superset (1,1) multisession_cell_subsets.MultisessionCellSubset ...
            = multisession_cell_subsets.InAll
    end
    
    methods
        function obj = TopNAvg(n, metric, opts)
            arguments
                n (1,1) double
                metric (1,1) string
                opts.of (1,1) multisession_cell_subsets.MultisessionCellSubset ...
                    = multisession_cell_subsets.InAll
            end

            obj.N = n;
            obj.Superset = opts.of;
            [obj.Metric, friendly_name] = resolve_metric_field(metric);
            obj.Name = sprintf('Top %d %s by mean %s', obj.N, obj.Superset.Name, friendly_name);
        end

        function union_inds = get_union_inds(obj, multisession_data, session_names)
            arguments
                obj
                multisession_data (1,1) struct
                session_names (:,1) string
            end
            
            % allocate table of metric values
            metric_vals = nan(height(multisession_data.all_cells), length(session_names));

            mouse_id = multisession_data.mouse_id;
            rec_type = multisession_data.rec_type;

            for kS = 1:length(session_names)
                % load just the metric of interest from celldata for this session
                b_this_session = multisession_data.sessions.sess_name == session_names(kS);
                sess_id = multisession_data.sessions.sess_id(b_this_session);
                tag = multisession_data.sessions.tag(b_this_session);
                metadata = load_session_metadata(mouse_id, sess_id, rec_type=rec_type, tag=tag, ...
                    uuid=multisession_data.sessions.cnmf_uuid(b_this_session));

                % get values at indices corresponding to the superset union indices
                sess_matchings = multisession_data.matchings(...
                    multisession_data.matchings.sess_name == session_names(kS), :);
                metric_vals(sess_matchings.union_cell_id, kS) = metadata.cells.(obj.Metric)(sess_matchings.session_cell_id);
            end

            % restrict to superset
            inds_superset = obj.Superset.get_union_inds(multisession_data, session_names);
            metric_vals = metric_vals(inds_superset, :);
            
            % take mean of metric and find top N
            metric_mean = mean(metric_vals, 2);
            [metrics_sorted, sortinds] = sort(metric_mean, "descend", MissingPlacement="last");
            sortinds = sortinds(1:obj.N);
            % remove any that are NaN
            sortinds(isnan(metrics_sorted(1:obj.N))) = [];

            % finally take indices from the superset in the order decided by the metric
            union_inds = inds_superset(sortinds);
        end
    end
end

