classdef IncludedIn < trial_subsets.TrialSubset
    % trials that were included in a particular 2P data analysis
    properties (Access=private)
        TrialIndsOfImaged (1,:) double  % from trial_numbers field of celldata
    end

    methods
        function obj = IncludedIn(mouse_id, sess_id_or_name, opts)
            arguments
                mouse_id (1,1) string
                sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}
                opts.tag (1,1) string = ""
                opts.rec_type (1,1) string = "learning_ppc"
                opts.uuid {mustBeScalarOrEmpty} = []
            end
            
            sess_name = sess_id_and_tag_to_name(sess_id_or_name, opts.tag);
            obj.Name = sprintf('%s/%s/%s', opts.rec_type, mouse_id, sess_name);
            obj.Supersets = trial_subsets.Imaged;

            % load celldata and save trial numbers
            metadata = load_session_metadata(mouse_id, sess_name, ...
                rec_type=opts.rec_type, uuid=opts.uuid);
            obj.TrialIndsOfImaged = metadata.trials.imaging_trial_number + 1;
        end

        function filter = get_particular_filter(obj, s_behav)
            % Take imaged trials, then sub-sample them based on saved trial numbers
            imaged_trials = find(s_behav.was_imaged);
            included_trials = imaged_trials(obj.TrialIndsOfImaged);
            filter = false(length(s_behav.trial_times), 1);
            filter(included_trials) = true;
        end

        function inds_of_imaged = get_inds_of_imaged(obj, s_behav)
            % Get the indices from the set of imaged trials corresponding to trials included by this
            % full filter (taking Supersets into account)
            b_imaged = s_behav.was_imaged;
            full_filter = obj.get_mask(s_behav);
            inds_of_imaged = find(full_filter(b_imaged));
        end

        function inds_of_analyzed = get_inds_of_analyzed(obj, s_behav)
            % Get a mask to subsample just the trials that were included in this analysis
            % to get only the trials in this subset (taking Supersets into account)
            analysis_filter = obj.get_particular_filter(s_behav);
            full_filter = obj.get_mask(s_behav);
            inds_of_analyzed = find(full_filter(analysis_filter));
        end
    end
end