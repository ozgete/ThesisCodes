function Tsum = plot_saved_jsq_outputs(datafile, outputdir)
%PLOT_SAVED_JSQ_OUTPUTS Recreate all original figures without re-simulation.
%
%   plot_saved_jsq_outputs()
%   plot_saved_jsq_outputs('jsq_des_crn_iid_screened_results.mat')
%
% Loads the exact saved arrays and reproduces the 10 original figures and
% the summary CSV. No service events or Monte Carlo replications are run.
% All local plot functions below are copied from the original simulation
% function, so styles and nominal beta axes remain the same.
%
% The Chapter 3 thesis-style plots are generated separately by
% redraw_profiles_original_style(datafile).

if nargin < 1 || isempty(datafile)
    datafile = 'jsq_des_crn_iid_screened_results.mat';
end
if nargin < 2 || isempty(outputdir)
    outputdir = 'figures_from_saved_mat';
end

if exist(datafile, 'file') ~= 2
    error('MAT file not found: %s', datafile);
end

S = load(datafile);
required = {'p','beta_values','policies','R','avg_exact','xi2_avg', ...
    'eta_win','tail_exact','x3_exact','Beff','Stab', ...
    'mJR','ciJR','mJS','ciJS','mJR_snap','ciJR_snap', ...
    'TrajDiff_JR','rec_t_ref','tail_Xplus1_samples', ...
    'tail_Xplus2_samples','tail_beta_index'};
for k = 1:numel(required)
    if ~isfield(S, required{k})
        error('Required saved variable missing: %s', required{k});
    end
end

p = S.p;
beta_values = S.beta_values;
policies = S.policies;
R = double(S.R);
metric_names = {'X_1','X_2','X_3','X_{+1}','X_{+2}'};
pStab = 100 * mean(S.Stab, 2);
mBeff = mean(S.Beff, 2);

if exist(outputdir, 'dir') ~= 7
    mkdir(outputdir);
end
original_dir = pwd;
restore_dir = onCleanup(@() cd(original_dir)); 
cd(outputdir);

% Exactly the same 10 plots as the main simulation script.
plot_difference_panels(beta_values, S.mJR, S.ciJR, metric_names, ...
    'Exact time averages: JFSQ - RR  (negative favours JFSQ)', ...
    'iid_fig_exact_JFSQ_minus_RR.png');

plot_difference_panels(beta_values, S.mJS, S.ciJS, metric_names, ...
    'Exact time averages: JFSQ - SSF  (negative favours JFSQ)', ...
    'iid_fig_exact_JFSQ_minus_SSF.png');

plot_absolute_waiting(beta_values, S.avg_exact, policies, R, ...
    'iid_fig_absolute_Xplus2_by_policy.png');

plot_exact_vs_snapshot(beta_values, S.mJR, S.ciJR, ...
    S.mJR_snap, S.ciJR_snap, ...
    'JFSQ - RR: exact vs snapshot averages', ...
    'iid_fig_exact_vs_snapshot_JFSQ_RR.png');

plot_tail_diagnostics(beta_values, S.tail_exact, S.x3_exact, ...
    policies, R, 'iid_fig_tail_diagnostics.png');

% The original helper accepts mu but does not use it for this plot.
plot_profiles(beta_values, S.xi2_avg, S.eta_win, policies, p, [], ...
    'iid_fig_profiles_beta_1.png');

plot_relaxation(S.rec_t_ref, beta_values, S.TrajDiff_JR, p, ...
    'iid_fig_relaxation_JFSQ_RR.png');

plot_capacity(beta_values, pStab, mBeff, ...
    'iid_fig_capacity_check.png');

ix = double(S.tail_beta_index);
plot_empirical_tail(S.tail_Xplus1_samples, policies, ...
    sprintf('Empirical tail: X_{+1}, \\beta=%.2f', beta_values(ix)), ...
    'y', 'Empirical tail probability', ...
    'iid_fig_empirical_tail_Xplus1.png');

plot_empirical_tail(S.tail_Xplus2_samples, policies, ...
    sprintf('Empirical tail: X_{+2}, \\beta=%.2f', beta_values(ix)), ...
    'y', 'Empirical tail probability', ...
    'iid_fig_empirical_tail_Xplus2.png');

% Reconstruct the original summary table from saved values.
bb = beta_values(:);
Tsum = table(bb, pStab, mBeff, ...
    S.mJR(:,4), S.ciJR(:,4), S.mJR(:,5), S.ciJR(:,5), ...
    S.mJS(:,4), S.ciJS(:,4), S.mJS(:,5), S.ciJS(:,5), ...
    S.mJR_snap(:,5), S.ciJR_snap(:,5), ...
    'VariableNames', {'beta','pct_stable','mean_beff', ...
    'JFSQ_minus_RR_Xplus1_exact','ci_JR_Xplus1_exact', ...
    'JFSQ_minus_RR_Xplus2_exact','ci_JR_Xplus2_exact', ...
    'JFSQ_minus_SSF_Xplus1_exact','ci_JS_Xplus1_exact', ...
    'JFSQ_minus_SSF_Xplus2_exact','ci_JS_Xplus2_exact', ...
    'JFSQ_minus_RR_Xplus2_snapshot','ci_JR_Xplus2_snapshot'});

writetable(Tsum, 'jsq_des_crn_iid_screened_summary.csv');
disp(Tsum);
fprintf('\nCreated 10 PNG figures and 1 summary CSV in: %s\n', pwd);
end

%% =========================================================================
function [M, CI] = mean_ci(D, R)
% D is nBeta x R x nMetric.

M = squeeze(mean(D, 2));
S = squeeze(std(D, 0, 2));
CI = 1.96 * S / sqrt(R);

end


%% ========================================================================
function plot_difference_panels(beta_values, M, CI, names, ttl, filename)

figure('Color','w','Position',[100 100 1100 650]);

for j = 1:numel(names)
    subplot(2,3,j);
    hold on; grid on; box on;
    plot([min(beta_values) max(beta_values)], [0 0], 'k--', ...
        'HandleVisibility','off');
    errorbar(beta_values, M(:,j), CI(:,j), '-o', ...
        'LineWidth', 1.4, 'CapSize', 4);
    xlabel('\beta');
    ylabel('mean paired difference');
    title(names{j});
end

sgtitle(ttl);
saveas(gcf, filename);

end

%% ========================================================================
function plot_absolute_waiting(beta_values, avg_exact, policies, R, filename)

figure('Color','w');
hold on; grid on; box on;

for ip = 1:numel(policies)
    Y = squeeze(avg_exact(:,:,ip,5));
    M = mean(Y, 2);
    CI = 1.96 * std(Y, 0, 2) / sqrt(R);
    errorbar(beta_values, M, CI, '-o', 'LineWidth', 1.4, 'CapSize', 4, ...
        'DisplayName', policies{ip});
end

xlabel('\beta');
ylabel('exact avg X_{+2}');
title('Waiting jobs by policy: exact time average');
legend('Location','northeast','Box','off');

saveas(gcf, filename);

end

%% ========================================================================
function plot_exact_vs_snapshot(beta_values, M_exact, CI_exact, M_snap, CI_snap, ttl, filename)

figure('Color','w');
hold on; grid on; box on;

% Xplus2 is metric 5.
errorbar(beta_values, M_exact(:,5), CI_exact(:,5), '-o', ...
    'LineWidth', 1.5, 'CapSize', 4, 'DisplayName', 'exact time average');

errorbar(beta_values, M_snap(:,5), CI_snap(:,5), '--s', ...
    'LineWidth', 1.5, 'CapSize', 4, 'DisplayName', 'snapshot average');

plot([min(beta_values) max(beta_values)], [0 0], 'k--', ...
    'HandleVisibility','off');

xlabel('\beta');
ylabel('JFSQ - RR difference in X_{+2}');
title(ttl);
legend('Location','best','Box','off');

saveas(gcf, filename);

end

%% ========================================================================
function plot_tail_diagnostics(beta_values, tail_exact, x3_exact, policies, R, filename)

figure('Color','w','Position',[100 100 1000 430]);

subplot(1,2,1);
hold on; grid on; box on;
for ip = 1:numel(policies)
    Y = squeeze(tail_exact(:,:,ip));
    M = mean(Y, 2);
    CI = 1.96 * std(Y, 0, 2) / sqrt(R);
    errorbar(beta_values, M, CI, '-o', 'LineWidth', 1.4, 'CapSize', 4, ...
        'DisplayName', policies{ip});
end
xlabel('\beta');
ylabel('exact avg');
title('Tail above level 2: X_{+2} - X_2');
legend('Location','best','Box','off');

subplot(1,2,2);
hold on; grid on; box on;
for ip = 1:numel(policies)
    Y = squeeze(x3_exact(:,:,ip));
    M = mean(Y, 2);
    CI = 1.96 * std(Y, 0, 2) / sqrt(R);
    errorbar(beta_values, M, CI, '-o', 'LineWidth', 1.4, 'CapSize', 4, ...
        'DisplayName', policies{ip});
end
xlabel('\beta');
ylabel('exact avg');
title('Scaled queues with at least 3 jobs: X_3');
legend('Location','best','Box','off');

sgtitle('Tail diagnostics');
saveas(gcf, filename);

end

%% ========================================================================
function plot_profiles(beta_values, xi2_avg, eta_win, policies, p, mu, filename)

[~, ib_show] = min(abs(beta_values - 1.0));

if p.epsilon == 0
    fprintf('Skipping measure-valued profile plot because epsilon=0 (homogeneous sanity-check case).\n');
    return;
end

mu_min = 1 - p.epsilon;
mu_max = 1 + p.epsilon;
edges = linspace(mu_min, mu_max, p.nb + 1);
centers = 0.5 * (edges(1:end-1) + edges(2:end));

xi2_prof = squeeze(mean(xi2_avg(ib_show,:,:,:), 2));  % policy x bin
eta_prof = squeeze(mean(eta_win(ib_show,:,:,:), 2));  % policy x bin

figure('Color','w','Position',[100 100 1000 420]);

subplot(1,2,1);
hold on; grid on; box on;
for ip = 1:numel(policies)
    plot(centers, xi2_prof(ip,:), '-o', 'LineWidth', 1.4, ...
        'DisplayName', policies{ip});
end
xlabel('service rate \mu');
ylabel('exact avg scaled count per bin');
title(sprintf('\\xi_2 profile, \\beta=%.2f', beta_values(ib_show)));
legend('Location','best','Box','off');

subplot(1,2,2);
hold on; grid on; box on;
for ip = 1:numel(policies)
    plot(centers, eta_prof(ip,:), '-o', 'LineWidth', 1.4, ...
        'DisplayName', policies{ip});
end

% Nominal RR prediction for Uniform[mu_min,mu_max]: bin mass is
% proportional to mu because the bin widths are equal.
pred = centers / sum(centers);
plot(centers, pred, 'k--', 'LineWidth', 1.2, ...
    'DisplayName', 'RR theory \propto \mu');

xlabel('service rate \mu');
ylabel('post-burn-in idleness mass');
title(sprintf('\\eta profile, \\beta=%.2f', beta_values(ib_show)));
legend('Location','best','Box','off');

sgtitle('Measure-valued profiles');
saveas(gcf, filename);

end

%% ========================================================================
function plot_relaxation(rec_t, beta_values, TrajDiff_JR, p, filename)

selected_betas = [0.1 0.5 1.0];

% Average over replications.
Mtraj = squeeze(mean(TrajDiff_JR, 2));    % beta x time x metric

figure('Color','w','Position',[100 100 1000 430]);

metric_ids = [2 5];
metric_labels = {'X_2', 'X_{+2}'};

for jj = 1:2
    subplot(1,2,jj);
    hold on; grid on; box on;

    for b = 1:numel(selected_betas)
        [~, ib] = min(abs(beta_values - selected_betas(b)));
        y = squeeze(Mtraj(ib,:,metric_ids(jj)));
        plot(rec_t, y, 'LineWidth', 1.4, ...
            'DisplayName', sprintf('\\beta=%.2f', beta_values(ib)));
    end

    plot([p.T_burn p.T_burn], ylim, 'k--', 'HandleVisibility','off');
    xlabel('time');
    ylabel('mean trajectory difference: JFSQ - RR');
    title(sprintf('Relaxation diagnostic for %s', metric_labels{jj}));
    legend('Location','best','Box','off');
end

sgtitle('Burn-in / relaxation diagnostic');
saveas(gcf, filename);

end


%% ========================================================================
function plot_empirical_tail(samples_by_policy, policies, ttl, xlab, ylab, filename)
%PLOT_EMPIRICAL_TAIL
% Plot y -> P(sample > y) using post-burn-in snapshot samples.
%
% samples_by_policy is nPolicy x nSamples. Each row contains approximate
% stationary samples for one policy at one selected beta.

all_samples = samples_by_policy(:);
all_samples = all_samples(~isnan(all_samples));

if isempty(all_samples)
    warning('No samples available for empirical tail plot: %s', filename);
    return;
end

lo = floor(min(all_samples));
hi = ceil(max(all_samples));

% Waiting jobs X_{+2} is nonnegative, so avoid negative x-axis when possible.
if lo > -0.5
    lo = 0;
end

if hi <= lo
    hi = lo + 1;
end

y_grid = linspace(lo, hi, 250);

figure('Color','w','Position',[100 100 900 650]);
hold on; grid on; box on;

for ip = 1:numel(policies)
    x = samples_by_policy(ip, :);
    x = x(~isnan(x));
    tail_prob = zeros(size(y_grid));

    for j = 1:numel(y_grid)
        tail_prob(j) = mean(x > y_grid(j));
    end

    plot(y_grid, tail_prob, 'LineWidth', 1.6, 'DisplayName', policies{ip});
end

xlabel(xlab);
ylabel(ylab);
title(ttl);
ylim([0 1]);
legend('Location','northeast','Box','off');

saveas(gcf, filename);

end

%% ========================================================================
function plot_capacity(beta_values, pStab, mBeff, filename)

figure('Color','w','Position',[120 120 780 420]);
hold on; grid on; box on;

yyaxis left
plot(beta_values, pStab, '-o', 'LineWidth', 1.5);
ylabel('% stable replications');
ylim([0 105]);

yyaxis right
plot(beta_values, mBeff, '--s', 'LineWidth', 1.5);
ylabel('mean effective slack');

xlabel('\beta');
title('Capacity / effective-\beta diagnostic');

saveas(gcf, filename);

end
