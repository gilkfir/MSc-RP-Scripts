classdef C_IEMProbeDecoding < plus_slurm.slurm_job
    methods

        % main function (run)
        function run(obj, sub_id, datadir, outdir)

            %% ADD PATHS FOR FIELTRIPTOOLBOX & ownfuns:

            addpath('/home/sjjgqge/Scratch/git/obob_ownft');
            obob_init_ft; % Initialize obob_ownft

            addpath('/lustre/scratch/scratch/sjjgqge/git/Gil_resources/')
            addpath('/home/sjjgqge/Scratch/git/Gil_resources/cluster_jobs');

            fprintf('Processing Subject: %s\n', sub_id);

            % --- Load data ---
            load(fullfile(datadir, sub_id, 'beh_log.mat'), 'beh_log');
            load(fullfile(datadir, sub_id, 'clean_all_blocks.mat'), 'all_blocks_woC');
            load(fullfile(datadir, sub_id, 'preprocessed', 'behBLOCKS.mat'), 'behBLOCKS');
            fn = fieldnames(behBLOCKS);

            %% PART 1: PREPARE TRAINING DATA (LOCALIZER)
            fprintf('--- Part 1: Preparing Training Data ---\n');
            all_blocks_woC_cut = cell(1, 12, length(localizer_positions));
            for block = 1:12
                this_rate = beh_log(block, 2);
                this_block_raw = all_blocks_woC{1, block};

                % Preprocess the entire block's data
                cfg_preproc = [];
                cfg_preproc.lpfiltord = 6;
                cfg_preproc.lpfreq = 40;
                cfg_preproc.channel = 'MEG';
                this_block_preproc = ft_preprocessing(cfg_preproc, this_block_raw);

                behavioural_block = behBLOCKS.(fn{block});
                this_trialN = size(this_block_preproc.trialinfo, 1);

                for position = 1:length(localizer_positions)
                    this_position = localizer_positions(position);
                    trial_times = zeros(this_trialN, 2);
                    cfg = [];
                    for trial = 1:this_trialN
                        this_entrainerN = behavioural_block.n_entrainers(1, this_block_preproc.trialinfo(trial, 3));
                        if this_rate == 4/3
                            trial_times(trial, :) = [-(this_entrainerN - this_position) * 0.75, -(this_entrainerN - this_position) * 0.75 + 0.5];
                        else
                            trial_times(trial, :) = [-(this_entrainerN - this_position) * 0.5, -(this_entrainerN - this_position) * 0.5 + 0.5];
                        end
                    end
                    cfg.toilim = trial_times;
                    all_blocks_woC_cut{1, block, this_position} = ft_redefinetrial(cfg, this_block_preproc);
                end
            end

            indices = cell(length(all_blocks_woC_cut), length(degrees), length(localizer_positions));
            for block = 1:length(all_blocks_woC_cut)
                this_block_beh = behBLOCKS.(fn{block});
                orientations_beh = this_block_beh.orientation;
                for position = 1:length(localizer_positions)
                    [~, loc] = ismember(orientations_beh(:, position), degrees);
                    for i = 1:length(degrees)
                        indices{block, i, position} = find(loc == i);
                    end
                end
            end

            used_position = localizer_positions;
            train_data = cell(1, length(degrees));
            for orientation = 1:length(degrees)
                for block = 1:length(all_blocks_woC_cut)
                    for this_position = 1:length(used_position)
                        this_block_epoched = all_blocks_woC_cut{1, block, this_position};
                        this_block_epoched.trialinfo(:, end+1) = this_position;
                        these_indices = indices{block, orientation, this_position};
                        if isempty(these_indices) || all(ismember(this_block_epoched.trialinfo(:, 3), these_indices) == 0)
                            continue
                        else
                            cfg = [];
                            cfg.trials = ismember(this_block_epoched.trialinfo(:, 3), these_indices);
                            new_trials = ft_selectdata(cfg, this_block_epoched);
                            if isempty(train_data{1, orientation})
                                train_data{1, orientation} = new_trials;
                            else
                                train_data{1, orientation} = ft_appenddata(cfg, train_data{1, orientation}, new_trials);
                            end
                        end
                    end
                end
                train_data{1, orientation}.trialinfo(:, end+1) = degrees(orientation);
            end

            %% PART 2: PREPARE TESTING DATA (2x2 DESIGN)
            fprintf('--- Part 2: Preparing Testing Data ---\n');
            data_CongTime_CongOri = [];
            data_CongTime_IncongOri = [];
            data_IncongTime_CongOri = [];
            data_IncongTime_IncongOri = [];

            for block = 1:12
                this_block_raw = all_blocks_woC{1, block};
                behavioural_block = behBLOCKS.(fn{block});

                cfg_preproc = [];
                cfg_preproc.lpfiltord = 6;
                cfg_preproc.lpfreq = 40;
                cfg_preproc.channel = 'MEG';
                this_block_preproc = ft_preprocessing(cfg_preproc, this_block_raw);

                num_trials = length(this_block_preproc.trial);
                this_rate = beh_log(block, 2);
                orientations = behavioural_block.orientation(1:num_trials, :);
                n_entrainers_per_trial = behavioural_block.n_entrainers(1:num_trials);
                timing_conditions = behavioural_block.cond_tim_dir(1:num_trials);
                timing_conditions = timing_conditions(:);

                if this_rate == 4/3
                    cycle_duration = 0.75;
                else
                    cycle_duration = 0.5;
                end
                probe_t_on_time = 4 * cycle_duration;
                half_cycle_offset = cycle_duration / 2;
                this_pre_probe = 0.5;
                this_post_probe = 1.0;

                trial_specific_times = zeros(num_trials, 2);
                for i = 1:num_trials
                    this_condition = timing_conditions(i);
                    probe_center_time = 0;
                    if this_condition == 0
                        probe_center_time = probe_t_on_time;
                    elseif this_condition == -1
                        probe_center_time = probe_t_on_time - half_cycle_offset;
                    elseif this_condition == 1
                        probe_center_time = probe_t_on_time + half_cycle_offset;
                    end
                    trial_specific_times(i, :) = [ (probe_center_time - this_pre_probe) (probe_center_time + this_post_probe) ];
                end

                is_time_congruent = (timing_conditions == 0);
                is_orientation_congruent = false(num_trials, 1);
                for i = 1:num_trials
                    this_n_entrainers = n_entrainers_per_trial(i);
                    trial_orientations = orientations(i, :);
                    final_entrainer_ori = trial_orientations(this_n_entrainers);
                    actual_probe_ori = trial_orientations(end);
                    rotation_step = final_entrainer_ori - trial_orientations(this_n_entrainers - 1);
                    expected_probe_ori = mod(final_entrainer_ori + rotation_step, 180);
                    if actual_probe_ori == expected_probe_ori
                        is_orientation_congruent(i) = true;
                    end
                end

                idx_CongTime_CongOri = find(is_time_congruent & is_orientation_congruent);
                idx_CongTime_IncongOri = find(is_time_congruent & ~is_orientation_congruent);
                idx_IncongTime_CongOri = find(~is_time_congruent & is_orientation_congruent);
                idx_IncongTime_IncongOri = find(~is_time_congruent & ~is_orientation_congruent);

                cfg = [];
                cfg.keepsampleinfo = 'no';

                if ~isempty(idx_CongTime_CongOri)
                    cfg.trials = idx_CongTime_CongOri;
                    cfg.toilim = trial_specific_times(idx_CongTime_CongOri, :);
                    temp_data = ft_redefinetrial(cfg, this_block_preproc);

                    probe_oris = orientations(idx_CongTime_CongOri, end);
                    temp_data.trialinfo(:, end+1) = probe_oris; % add testing labels...

                    center_times = trial_specific_times(cfg.trials, 1) + this_pre_probe;
                    for k = 1:length(temp_data.trial)
                        temp_data.time{k} = temp_data.time{k} - center_times(k);
                    end

                    if isempty(data_CongTime_CongOri); data_CongTime_CongOri = temp_data; else; data_CongTime_CongOri = ft_appenddata([], data_CongTime_CongOri, temp_data); end
                end
                if ~isempty(idx_CongTime_IncongOri)
                    cfg.trials = idx_CongTime_IncongOri;
                    cfg.toilim = trial_specific_times(idx_CongTime_IncongOri, :);
                    temp_data = ft_redefinetrial(cfg, this_block_preproc);

                    probe_oris = orientations(idx_CongTime_IncongOri, end);
                    temp_data.trialinfo(:, end+1) = probe_oris; % add testing labels...

                    center_times = trial_specific_times(cfg.trials, 1) + this_pre_probe;
                    for k = 1:length(temp_data.trial)
                        temp_data.time{k} = temp_data.time{k} - center_times(k);
                    end
                    if isempty(data_CongTime_IncongOri); data_CongTime_IncongOri = temp_data; else; data_CongTime_IncongOri = ft_appenddata([], data_CongTime_IncongOri, temp_data); end
                end
                if ~isempty(idx_IncongTime_CongOri)
                    cfg.trials = idx_IncongTime_CongOri;
                    cfg.toilim = trial_specific_times(idx_IncongTime_CongOri, :);
                    temp_data = ft_redefinetrial(cfg, this_block_preproc);
                    probe_oris = orientations(idx_IncongTime_CongOri, end);
                    temp_data.trialinfo(:, end+1) = probe_oris; % add testing labels...
                    center_times = trial_specific_times(cfg.trials, 1) + this_pre_probe;
                    for k = 1:length(temp_data.trial)
                        temp_data.time{k} = temp_data.time{k} - center_times(k);
                    end
                    if isempty(data_IncongTime_CongOri); data_IncongTime_CongOri = temp_data; else; data_IncongTime_CongOri = ft_appenddata([], data_IncongTime_CongOri, temp_data); end
                end
                if ~isempty(idx_IncongTime_IncongOri)
                    cfg.trials = idx_IncongTime_IncongOri;
                    cfg.toilim = trial_specific_times(idx_IncongTime_IncongOri, :);
                    temp_data = ft_redefinetrial(cfg, this_block_preproc);

                    probe_oris = orientations(idx_IncongTime_IncongOri, end);
                    temp_data.trialinfo(:, end+1) = probe_oris; % add testing labels...

                    center_times = trial_specific_times(cfg.trials, 1) + this_pre_probe;
                    for k = 1:length(temp_data.trial)
                        temp_data.time{k} = temp_data.time{k} - center_times(k);
                    end
                    if isempty(data_IncongTime_IncongOri); data_IncongTime_IncongOri = temp_data; else; data_IncongTime_IncongOri = ft_appenddata([], data_IncongTime_IncongOri, temp_data); end
                end
            end

            %% PART 3: DECODING ANALYSIS (TRAIN ON LOCALIZER, TEST ON 2x2)
            fprintf('--- Part 3: Running Decoding Analysis ---\n');
            cfg0 = []; % Clear cfg0 to avoid carrying over old settings
            cfg0.train.timeRange = [-Inf, Inf];
            cfg0.train.tau = 17;
            cfg0.train.timeSteps = 3;
            cfg0.train.gamma = 'pre-compute';
            cfg0.train.train_fun = 'train_temporal';
            cfg0.train.train.train_fun = 'trainfun_pimBH';
            cfg0.train.train.train.numC = 32;
            cfg0.train.train.train.tuning_curve = @(X) abs(cos(X)).^5;
            cfg0.decode.timeRange = [-Inf, Inf];
            cfg0.decode.tau = 17;
            cfg0.decode.timeSteps = 3;
            cfg0.decode.decode_fun = 'decode_temporal_generalization';
            cfg0.decode.decode.decode_fun = 'decodefun_pimBH';
            cfg0.orientations = [0 15 30 45 60 75 90 105 120 135 150 165];

            cfg_append = [];
            cfg_append.keepsampleinfo = 'no';
            dataGratingloc = ft_appenddata(cfg_append, train_data{:});

            numN_train = size(dataGratingloc.trial,2);
            numF = length(dataGratingloc.label);
            numT_train_raw = length(dataGratingloc.time{1,1});
            trial_train_raw = zeros(numF, numT_train_raw, numN_train);
            for i = 1:numN_train
                trial_train_raw(:, :, i) = dataGratingloc.trial{i};
            end
            time_train = dataGratingloc.time{1,1};
            phi = dataGratingloc.trialinfo(:,end)';

            T_train = find(time_train >= cfg0.train.timeRange(1), 1):cfg0.train.timeSteps:find(time_train <= cfg0.train.timeRange(2), 1, 'last');
            T_train = T_train((T_train > (floor(cfg0.train.tau/2)+1)) & (T_train < (numT_train_raw - floor(cfg0.train.tau/2))));
            numT_train = length(T_train);

            X_train = zeros(numF, numT_train, numN_train);
            for it_train = 1:numT_train
                t_train = T_train(it_train);
                X_train(:, it_train, :) = mean(trial_train_raw(:, (1:cfg0.train.tau) - floor(cfg0.train.tau/2) - 1 + t_train, :), 2);
                mX_train = mean(X_train(:, it_train, :), 3);
                X_train(:, it_train, :) = X_train(:, it_train, :) - repmat(mX_train, [1, 1, numN_train]);
            end

            gamma = zeros(numT_train, 1);
            for it_train = 1:numT_train
                [gamma(it_train), ~] = shrinkage_parameters(squeeze(X_train(:, it_train, :)));
            end
            cfg0.train.train.gamma = gamma;

            X_train_cell = cell(numN_train, 1);
            for in_train = 1:numN_train
                X_train_cell{in_train} = X_train(:, :, in_train);
            end

            decoders = feval(cfg0.train.train_fun, cfg0.train.train, X_train_cell, phi);
            time_train = time_train(T_train); % Final training time vector
            clear X_train X_train_cell trial_train_raw dataGratingloc;

            results_2x2 = struct();
            for cond_idx = 1:4
                switch cond_idx
                    case 1; data_this_condition = data_CongTime_CongOri; condition_name = 'CongTime_CongOri';
                    case 2; data_this_condition = data_CongTime_IncongOri; condition_name = 'CongTime_IncongOri';
                    case 3; data_this_condition = data_IncongTime_CongOri; condition_name = 'IncongTime_CongOri';
                    case 4; data_this_condition = data_IncongTime_IncongOri; condition_name = 'IncongTime_IncongOri';
                end
                fprintf('--- Decoding Condition: %s ---\n', condition_name);

                possible_rates = [4/3, 2];
                for loop_rate = 1:length(possible_rates)
                    rate_info = beh_log(data_this_condition.trialinfo(:, 2), 2);
                    rate_indices = find(rate_info == possible_rates(loop_rate));
                    if isempty(rate_indices); continue; end

                    cfg_select = [];
                    cfg_select.trials = rate_indices;
                    dataMaintask = ft_selectdata(cfg_select, data_this_condition);

                    numN_decode = size(dataMaintask.trial, 2);
                    numT_decode_raw = length(dataMaintask.time{1,1});
                    trial_decode_raw = zeros(numF, numT_decode_raw, numN_decode);
                    for i = 1:numN_decode
                        trial_decode_raw(:, :, i) = dataMaintask.trial{i};
                    end
                    time_decode = dataMaintask.time{1,1};

                    T_decode = find(time_decode >= cfg0.decode.timeRange(1), 1):cfg0.decode.timeSteps:find(time_decode <= cfg0.decode.timeRange(2), 1, 'last');
                    T_decode = T_decode((T_decode > (floor(cfg0.decode.tau/2)+1)) & (T_decode < (numT_decode_raw - floor(cfg0.decode.tau/2))));
                    numT_decode = length(T_decode);

                    X_decode = zeros(numF, numT_decode, numN_decode);
                    for it_decode = 1:numT_decode
                        t_decode = T_decode(it_decode);
                        X_decode(:, it_decode, :) = mean(trial_decode_raw(:, (1:cfg0.decode.tau) - floor(cfg0.decode.tau/2) - 1 + t_decode, :), 2);
                        mX_decode = mean(X_decode(:, it_decode, :), 3);
                        X_decode(:, it_decode, :) = X_decode(:, it_decode, :) - repmat(mX_decode, [1, 1, numN_decode]);
                    end

                    X_decode_cell = cell(numN_decode, 1);
                    for in_decode = 1:numN_decode
                        X_decode_cell{in_decode} = X_decode(:, :, in_decode);
                    end

                    results_temp = feval(cfg0.decode.decode_fun, cfg0.decode.decode, X_decode_cell, decoders);

                    numC = cfg0.train.train.train.numC;
                    Y = zeros(numC, numT_decode, numT_train, numN_decode);
                    for in = 1:numN_decode
                        Y(:, :, :, in) = reshape(cell2mat(results_temp{in}'), [numC, numT_decode, numT_train]);
                    end

                    phi_decode = dataMaintask.trialinfo(:, end);
                    Yshifted = zeros(size(Y));
                    for in = 1:numN_decode
                        Yshifted(:, :, :, in) = Y(mod((1:numC) + floor(phi_decode(in)/(180/8)*(numC/8)) - 1 + floor(numC/2), numC) + 1, :, :, in);
                    end

                    Ymean_this_condition = mean(Yshifted, 4);

                    kernel = exp(1i * (0:(numC-1)) * 2 * (pi/numC));
                    Z = kernel * reshape(Ymean_this_condition, [numC, numT_decode * numT_train]);
                    Z = reshape(Z, [numT_decode, numT_train]);
                    r = -1 * (abs(Z) .* cos(angle(Z)));

                    % Calculate the mean performance over testing time
                    mean_perf_over_time = mean(r, 2); % Average across the training time dimension

                    % Store results in the structured output
                    if possible_rates(loop_rate) == 4/3
                        rate_name = 'slow';
                    else
                        rate_name = 'fast';
                    end

                    results_2x2.(condition_name).(rate_name).tempgen = r;
                    results_2x2.(condition_name).(rate_name).mean_performance = mean_perf_over_time; % Use descriptive name
                    results_2x2.(condition_name).(rate_name).Ymean = Ymean_this_condition;
                    results_2x2.(condition_name).(rate_name).Yshifted_trials = Yshifted;
                    results_2x2.(condition_name).(rate_name).phi = phi_decode;

                    time_decode_final = time_decode(T_decode); % Final testing time vector for this rate
                end
            end

            %% save...
            save(fullfile(outdir, [sub_id '.mat']), 'results_2x2', 'time_train', 'time_decode_final', 'cfg0');

        end % of run-function

    end % of methods
end % of classdef