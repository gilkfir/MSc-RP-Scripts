%% clear...
clear all
close all

%% add packages...
addpath('~/git/obob_ownft');
obob_init_ft;

%% set vars...
datadir = fullfile(pwd, 'data', 'probe');
all_files = dir(datadir);
all_files = {all_files(3:end).name};
all_files = setdiff(all_files, {'.DS_Store'});

%% get data...
all_tg = struct();
for sub = 1:length(all_files)
    load(fullfile(datadir, all_files{sub}), 'results_2x2', 'time_train_final', 'time_decode_final')
    fncond = fieldnames(results_2x2);
    all_tg_crop = struct();
    for fnc = 1:length(fncond)
        tgs = results_2x2.(fncond{fnc}).slow.tempgen;
        tgf = results_2x2.(fncond{fnc}).fast.tempgen;
        combined_tg = cat(3, tgs, tgf);
        mean_tg = mean(combined_tg, 3);
        all_tg.(fncond{fnc})(sub,:,:) = mean_tg;
    end    
end %for

%%
train_time_window = [0.17, 0.28];
plot_order = {'CongTime_CongOri', 'CongTime_IncongOri', 'IncongTime_CongOri', 'IncongTime_IncongOri'};
plot_titles = {'Congruent Time, Congruent Ori', 'Congruent Time, Incongruent Ori', 'Incongruent Time, Congruent Ori', 'Incongruent Time, Incongruent Ori'};
plot_colors = {'b', 'c', 'r', 'm'}; % Blue, Cyan, Red, Magenta for each condition
plot_styles = {'-', '--', '-', '--'}; % Solid and dashed lines

% --- Create the Figure ---
figure('Position', [100, 100, 1200, 900]);
sgtitle('Group Mean Decoding Performance', 'FontSize', 18, 'FontWeight', 'bold');

% Find the training time indices to average over
toi = find(time_train_final >= train_time_window(1) & time_train_final <= train_time_window(2));

% --- Loop and Plot ---
for i = 1:length(plot_order)
    subplot(2, 2, i);
    hold on;

    % Get the data for this condition [subjects x test_time x train_time]
    data_full = all_tg.(plot_order{i});
    
    % Average over the training time window to get a [subjects x test_time] matrix
    data_curve = squeeze(nanmean(data_full(:, :, toi), 3));

    outdir = fullfile(pwd, 'data', 'probe_across_time');
    if ~exist(outdir, 'dir')
        mkdir(outdir)
    end %if
    save(fullfile(outdir, [plot_order{i} '.mat']), 'data_curve', 'time_decode_final')
    
    % Calculate mean and standard error across subjects
    mean_curve = nanmean(data_curve, 1);
    sem_curve = nanstd(data_curve, 0, 1) / sqrt(size(data_curve, 1));
    
    % --- Manually Plot Shaded Error Bars with fill() ---
    
    % Define the coordinates for the shaded area patch
    y_patch = [mean_curve + sem_curve, fliplr(mean_curve - sem_curve)];
    x_patch = [time_decode_final, fliplr(time_decode_final)];
    
    % Remove any NaN values to prevent plotting errors
    x_patch(isnan(y_patch)) = [];
    y_patch(isnan(y_patch)) = [];

    % Plot the shaded region
    fill(x_patch, y_patch, plot_colors{i}, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    
    % Plot the mean line on top
    plot(time_decode_final, mean_curve, 'LineStyle', plot_styles{i}, 'Color', plot_colors{i}, 'LineWidth', 2);
        
    % Add labels and reference lines
    grid on;
    title(plot_titles{i});
    xline(0, '--k');
    yline(0, ':k');
    xlabel('Time (s)');
    ylabel('Classifier Evidence');
end

%% check 'train-time' of interest based on congruent...
mean_matrix_3d = mean(all_tg.IncongTime_IncongOri, 1);
mean_tg_matrix = squeeze(mean_matrix_3d);

figure;
imagesc(time_decode_final, time_train_final, mean_tg_matrix);
set(gca, 'YDir', 'normal');
axis square;
colorbar;
colormap('jet');

title('Group Mean Temporal Generalization (Congruent)');
xlabel('Testing Time (s)');
ylabel('Training Time (s)'); 
% ylim([0.17 0.28])
hold on;
xline(0, '--k', 'LineWidth', 1.5, 'Label', 'Probe Onset');
yline(0, '--k', 'LineWidth', 1.5);
hold off;
