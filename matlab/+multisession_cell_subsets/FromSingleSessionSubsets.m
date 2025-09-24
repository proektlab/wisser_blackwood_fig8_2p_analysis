classdef (Abstract) FromSingleSessionSubsets < multisession_cell_subsets.MultisessionCellSubset
    % Abstract base class for MultisessionCellSubsets that compute a single-sesssion cell subset
    % on each session and then combine them in some way.
    properties
        CellSubset (1,1) cell_subsets.CellSubset = cell_subsets.All
    end
    
    methods (Sealed)
        function union_inds = get_union_inds(obj, multisession_data, session_names)
            arguments
                obj
                multisession_data (1,1) struct
                session_names (:,1) string
            end

            mouse_id = multisession_data.mouse_id;
            rec_type = multisession_data.rec_type;
            session_union_masks = false(height(multisession_data.all_cells), length(session_names));

            for kS = 1:length(session_names)
                b_this_session = multisession_data.sessions.sess_name == session_names(kS);
                sess_id = multisession_data.sessions.sess_id(b_this_session);
                tag = multisession_data.sessions.tag(b_this_session);
                session_metadata = load_session_metadata(mouse_id, sess_id, rec_type=rec_type, ...
                    tag=tag, uuid=multisession_data.sessions.cnmf_uuid(b_this_session));

                % get indices of this session's cells
                session_ids = obj.CellSubset.get_inds(session_metadata);
                
                % convert to mask of union of all cells
                this_session = multisession_data.matchings.sess_name == session_names(kS);
                these_cells = ismember(multisession_data.matchings.session_cell_id, session_ids);
                union_match_ids = multisession_data.matchings.union_cell_id(this_session & these_cells);
                session_union_masks(union_match_ids, kS) = true;
            end
            union_mask = obj.combine_session_union_masks(session_union_masks);
            union_inds = find(union_mask);
        end
    end

    methods (Access=protected, Abstract)
        union_mask = combine_session_union_masks(obj, session_union_masks)
        % Override in subclasses to define how to convert boolean masks over the cell union 
        % from each session into a single mask.
    end
end

