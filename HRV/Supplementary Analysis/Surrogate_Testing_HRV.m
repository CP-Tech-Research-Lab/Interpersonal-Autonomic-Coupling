%% Significance Testing with Causal Surrogates (HF-HRV)
clc
clearvars

data = readtable('SURROGATE_HF_HRV.csv');
data.CONDITION = string(data.CONDITION);
data.SURROGATE = string(data.SURROGATE);

conditions = ["Observing", "Sending", "Paired Watching"];
n_cond = length(conditions);

p         = nan(n_cond, 1);
h         = nan(n_cond, 1);
mean_orig = nan(n_cond, 1);
se_orig   = nan(n_cond, 1);
mean_surr = nan(n_cond, 1);
se_surr   = nan(n_cond, 1);
W_val     = nan(n_cond, 1);
r_es      = nan(n_cond, 1);

for cond = 1:n_cond
    cond_name = conditions(cond);
    
    sub_orig = sortrows(data(data.CONDITION == cond_name & data.SURROGATE == "Original", :), 'ID');
    sub_surr = sortrows(data(data.CONDITION == cond_name & data.SURROGATE == "Surrogate", :), 'ID');
    
    orig_vals = sub_orig.IPCC;
    surr_vals = sub_surr.IPCC;
    N = length(orig_vals);
    
    % One-tailed Wilcoxon signed-rank test (Original > Surrogate)
    [p(cond), h(cond), stats] = signrank(orig_vals, surr_vals, 'tail', 'right');
    
    W_val(cond) = stats.signedrank;
    r_es(cond)  = abs(stats.zval) / sqrt(N);
    
    % Group-level Mean and SEM across subjects (N = 48)
    mean_orig(cond) = mean(orig_vals);
    se_orig(cond)   = std(orig_vals, 0) / sqrt(N);
    
    mean_surr(cond) = mean(surr_vals);
    se_surr(cond)   = std(surr_vals, 0) / sqrt(N);
end

% Benjamini-Hochberg FDR correction
p_fdr = mafdr(p, 'BHFDR', true);

%% Plot Results
figure('Color', 'w', 'Position', [100, 100, 700, 500]);
hold on;
offset = 0.08;

errorbar((1:n_cond) - offset, mean_orig, se_orig, 'o', ...
    'LineWidth', 1.5, 'MarkerSize', 7, ...
    'MarkerFaceColor', [0.1 0.4 0.7], 'Color', [0.1 0.4 0.7], ...
    'DisplayName', 'Original');

errorbar((1:n_cond) + offset, mean_surr, se_surr, 's', ...
    'LineWidth', 1.5, 'MarkerSize', 7, ...
    'MarkerFaceColor', [0.8 0.3 0.1], 'Color', [0.8 0.3 0.1], ...
    'DisplayName', 'Surrogate');

set(gca, 'XTick', 1:n_cond, 'XTickLabel', conditions, 'FontSize', 11);
xlim([0.5, n_cond + 0.5]);
xlabel('Condition', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('IPCC (Mean \pm SEM)', 'FontSize', 12, 'FontWeight', 'bold');
title('Original vs. Surrogate', 'FontSize', 13, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 10);
grid on;
box off;
ylim([0, 0.1]);

exportgraphics(gcf, 'Surrogates_HRV.png', 'Resolution', 600);

%% Print Summary Table
fprintf('%-20s | %-22s | %-22s | %-12s | %-10s | %-10s | %-12s | %-12s\n', ...
    'Condition', 'Mean ± SEM (Orig)', 'Mean ± SEM (Surr)', 'Diff', 'W', 'r (ES)', 'P-value', 'P-value (FDR)');
fprintf('%s\n', repmat('-', 1, 141));

diff_val = mean_orig - mean_surr;

for idx = 1:n_cond
    fprintf('%-20s | %10.4f ± %6.4f | %10.4f ± %6.4f | %12.4f | %10.2f | %10.4f | %12.4f | %12.4f\n', ...
        conditions(idx), ...
        mean_orig(idx), se_orig(idx), ...
        mean_surr(idx), se_surr(idx), ...
        diff_val(idx), ...
        W_val(idx), ...
        r_es(idx), ...
        p(idx), ...
        p_fdr(idx));
end
