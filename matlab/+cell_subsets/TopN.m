classdef TopN < cell_subsets.CellSubset
    properties
        N (1,1) double {mustBeInteger, mustBePositive} = 1
        Metric (1,1) string
        Superset (1,1) cell_subsets.CellSubset = cell_subsets.Accepted
    end

    methods
        function obj = TopN(n, metric, opts)
            arguments
                n (1,1) double
                metric (1,1) string
                opts.of (1,1) cell_subsets.CellSubset = cell_subsets.Accepted
            end
            
            obj.N = n;
            obj.Superset = opts.of;
            [obj.Metric, friendly_name] = resolve_metric_field(metric);
            obj.Name = sprintf('Top %d %s by %s', obj.N, obj.Superset.Name, friendly_name);
        end

        function inds = get_inds(obj, metadata)
            arguments
                obj
                metadata (1,1) struct
            end

            inds_superset = obj.Superset.get_inds(metadata);
            subtable = metadata.cells(inds_superset, ["cell_id", obj.Metric]);
            subtable = sortrows(subtable, obj.Metric, "descend", MissingPlacement="last");
            inds = subtable.cell_id(1:min(height(subtable), obj.N));
        end
    end
end