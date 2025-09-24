classdef (Abstract) MultisessionCellSubset < handle & matlab.mixin.Heterogeneous
    % Defines a set of cells to include across a series of sessions that have been aligned
    % using register_ROIs_multisession.
    % Most subclasses should take a subclass of CellSubset, apply it to each session and combine
    % the results in a specific way.
    %
    % Examples:
    %  - All(All): cells that exist in all sessions
    %  - Fraction(All, 0.9): cells that exist in >= 90% of sessions (gaps filled in with NaNs)
    %  - All(Accepted): cells that are accepted in all sessions
    %  - Fraction(Dlx, 0.8): cells identified as Dlx in >= 80% of sessions
    %  - All(X): generic intersection of single-session cell subset X applied to each session
    %  - Intersection(X, Y) (or X & Y): the intersection of different *multisession* subsets X and Y
    %  - Any(X), Union(X, Y) (or X | Y): analogous to above but for union
    %  - TopNAvg: Uses average criteria across sessions to threshold cells
    % 
    % The method get_inds(multisession_data) loads the multisession data and each
    % individual celldata and returns the indices for each session as an n_cells x n_session matrix.
    
    properties
        Name string
    end

    methods (Static, Sealed, Access=protected)
        function cobj = convertObject(~, custom_set)
            % allows a boolean mask or int vector to be implicitly converted to a CustomSet
            % when it is used as the type in argument validation
            cobj = multisession_cell_subsets.CustomSet(custom_set);
        end
    end
    
    methods (Sealed)      
        function [matched_cell_subsets, unmatched_cell_subsets, union_cell_ids, b_match] = get_inds(...
                obj, multisession_data, opts)
            % Input: struct loaded from a multisession analysis mat file
            % Optional input sessions: use only these sessions, in the given order.
            %   Sessions can be given as numbers or as "{id}_{tag}" (e.g. [2, 3], ["5", "6_a"])
            %
            % Output 1: vector of CellSubsets to obtain the MATCHING cells from each session
            %       (in same order as union_cell_ids(b_match))
            % Output 2: vector of CellSubsets to obtain NONMATCHING cells from each session
            %       (i.e. not in all used sessions) (each in same order as union_cell_ids(~b_match))
            % Output 3: cell IDs/indices for the union of cells from all sessions
            % Output 4: boolean mask of which cells from the union are matching
            arguments (Input)
                obj
                multisession_data (1,1) struct
                opts.sessions (:,1) {mustBeA(opts.sessions, ["string", "double"])} = string.empty(1, 0)
                opts.session_tags (:,1) string = "";
                opts.exclude double {mustBeInteger, mustBePositive} = []  % manually exclude some union cell ids
                opts.only_within_day_matched (1,1) logical = false  % exclude cells that don't match all other sessions on the same day
            end

            arguments (Output)
                matched_cell_subsets (:,1) cell_subsets.CellSubset
                unmatched_cell_subsets (:,1) cell_subsets.CellSubset
                union_cell_ids (:,1) double
                b_match (:,1) logical
            end

            if ~isempty(opts.sessions)
                % convert to strings if necessary
                if isscalar(opts.session_tags) && ~isscalar(opts.sessions)
                    % get around not being able to use opts.sessions in default value
                    opts.session_tags = repmat(opts.session_tags, size(opts.sessions));
                end

                opts.sessions = arrayfun(@(sid, tag) sess_id_and_tag_to_name(sid, tag), ...
                    opts.sessions, opts.session_tags);

                if any(~ismember(opts.sessions, multisession_data.sessions.sess_name))
                    error('Requested sessions are not all part of the multisession results');
                end
                session_names = opts.sessions;
            else
                session_names = multisession_data.sessions.sess_name;
            end
            
            if isempty(session_names)
                error('Must use at least one session');
            end

            % get cell indices for union of sessions
            union_cell_ids = obj.get_union_inds(multisession_data, session_names);
            union_cell_ids = setdiff(union_cell_ids, opts.exclude, 'stable');

            % join with matchings table to get indices for each individual session
            union_id_table = table(union_cell_ids(:), VariableNames="union_cell_id");
            session_matches_all = zeros(length(union_cell_ids), length(session_names));
            b_match_all = false(size(session_matches_all));

            for kS = 1:length(session_names)
                sess_name = session_names(kS);
                union_id_table.sess_name = repmat(sess_name, height(union_id_table), 1);
                [session_matches, ileft] = outerjoin(union_id_table, multisession_data.matchings, ...
                    Keys=["sess_name", "union_cell_id"], Type="left", MergeKeys=true);
                session_matches_all(ileft, kS) = session_matches.session_cell_id;
                b_match_all(ileft, kS) = isfinite(session_matches.session_cell_id) & session_matches.session_cell_id ~= 0;
                    % (covers result of outerjoin for both int64s and doubles depending on conversion)
            end
            b_match = all(b_match_all, 2);

            for kS = length(session_names):-1:1
                sess_name = session_names(kS);
                this_matches = session_matches_all(:, kS);
                matched_sess_ids = this_matches(b_match);

                if opts.only_within_day_matched
                    this_day_names = multisession_data.sessions.sess_name(...
                        multisession_data.sessions.date == (...
                        multisession_data.sessions.date(multisession_data.sessions.sess_name == sess_name)));
                    b_this_day = ismember(session_names, this_day_names);
                    unmatched_sess_ids = this_matches(~b_match & all(b_match_all(:, b_this_day), 2));
                else
                    unmatched_sess_ids = this_matches(~b_match & b_match_all(:, kS));
                end

                matched_cell_subsets(kS, 1) = cell_subsets.CustomSet(...
                    matched_sess_ids, sprintf('%s (session %s, matched)', obj.Name, sess_name));
                unmatched_cell_subsets(kS, 1) = cell_subsets.CustomSet(...
                    unmatched_sess_ids, sprintf('%s (session %s, unmatched)', obj.Name, sess_name));
            end
        end

        function obj = and(obj1, obj2)
            % Implement &; return MultisessionCellSubset that is an interesection of the inputs
            arguments
                obj1 (1,1) multisession_cell_subsets.MultisessionCellSubset
                obj2 (1,1) multisession_cell_subsets.MultisessionCellSubset
            end
            obj = multisession_cell_subsets.Intersection(obj1, obj2);
        end

        function obj = or(obj1, obj2)
            % Implement |; return MultisessionCellSubset that is an interesection of the inputs
            arguments
                obj1 (1,1) multisession_cell_subsets.MultisessionCellSubset
                obj2 (1,1) multisession_cell_subsets.MultisessionCellSubset
            end
            obj = multisession_cell_subsets.Union(obj1, obj2);
        end
    end

    methods (Abstract)
        union_inds = get_union_inds(obj, multisession_data, session_names)
        % Subclasses should override this function to specify how to obtain indices into the
        % union of cells from multisession data, typically involving loading and examining
        % cell data from each session.
        % Input 1: struct loaded from a multisession analysis mat file
        % Input 2: session_names - list of session names to use
        % Ouptput: column vector of indices into the union of cells from all sessions.
    end
end

