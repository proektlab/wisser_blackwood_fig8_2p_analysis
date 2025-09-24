classdef RandomN < multisession_cell_subsets.MultisessionCellSubset
    % Random N cells chosen from the given superset
    properties
        N (1,1) double {mustBeInteger, mustBePositive} = 1
        Superset (1,1) multisession_cell_subsets.MultisessionCellSubset = multisession_cell_subsets.InAll
    end

    methods
        function obj = RandomN(n, opts)
            arguments
                n (1,1) double {mustBeInteger, mustBePositive}
                opts.of (1,1) multisession_cell_subsets.MultisessionCellSubset = multisession_cell_subsets.InAll
            end

            obj.N = n;
            obj.Superset = opts.of;
            obj.Name = sprintf('%d units randomly selected from %s', obj.N, obj.Superset.Name);
        end

        function union_inds = get_union_inds(obj, multisession_data, session_names)
            arguments
                obj
                multisession_data (1,1) struct
                session_names (:,1) string
            end

            inds_superset = obj.Superset.get_union_inds(multisession_data, session_names);
            union_inds = datasample(inds_superset, obj.N, 'Replace', false);
        end
    end
end