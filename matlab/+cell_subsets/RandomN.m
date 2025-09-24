classdef RandomN < cell_subsets.CellSubset
    properties
        N (1,1) double {mustBeInteger, mustBePositive} = 1
        Superset (1,1) cell_subsets.CellSubset = cell_subsets.Accepted
        Consistent (1,1) logical = false
        ConsistentInds dictionary = configureDictionary("struct", "cell")
    end

    methods
        function obj = RandomN(n, opts)
            arguments
                n (1,1) double {mustBeInteger, mustBePositive}
                opts.of (1,1) cell_subsets.CellSubset = cell_subsets.Accepted
                opts.consistent (1,1) logical = false  % if true, use the same indices each time
            end
            
            obj.N = n;
            obj.Superset = opts.of;
            obj.Name = sprintf('%d units randomly selected from %s', obj.N, obj.Superset.Name);
            obj.Consistent = opts.consistent;
        end

        function inds = get_inds(obj, metadata)
            arguments
                obj
                metadata (1,1) struct
            end

            inds_superset = obj.Superset.get_inds(metadata);
            this_session = struct(...
                'mouse_id', metadata.mouse_id, ...
                'sess_id', metadata.sess_id, ...
                'tag', metadata.tag);
            if ~obj.Consistent || ~isKey(obj.ConsistentInds, this_session)
                inds = datasample(inds_superset, obj.N, 'Replace', false);
                if obj.Consistent
                    obj.ConsistentInds{this_session} = inds;
                end
            else
                inds = obj.ConsistentInds{this_session};
            end
        end
    end
end