function redraw_profiles_original_style(datafile)
%REDRAW_PROFILES_ORIGINAL_STYLE
% Redraws the measure-valued summaries as two separate figures:
%   figure 1 : eta idleness by service rate
%   figure 2 : xi_2 occupancy by service rate
%
% Uses different line styles and markers to make overlapping policies easier
% to distinguish.

if nargin < 1
    datafile = "jsq_des_crn_iid_screened_results.mat";
end

S = load(datafile);

p = S.p;
policies = S.policies;
beta_values = S.beta_values;

[~, ib_show] = min(abs(beta_values - 1.0));

if p.epsilon == 0
    error('epsilon=0: service-rate profile plot is not meaningful in the homogeneous case.');
end

mu_min = 1 - p.epsilon;
mu_max = 1 + p.epsilon;
edges = linspace(mu_min, mu_max, p.nb + 1);
centers = 0.5 * (edges(1:end-1) + edges(2:end));

xi2_prof = squeeze(mean(S.xi2_avg(ib_show,:,:,:), 2));  % policy x bin
eta_prof = squeeze(mean(S.eta_win(ib_show,:,:,:), 2));   % policy x bin

% MATLAB-style colours, kept close to your original figure.
cols = [
    0.0000 0.4470 0.7410;   % JFSQ blue
    0.8500 0.3250 0.0980;   % JFIQ orange
    0.9290 0.6940 0.1250;   % RR yellow
    0.4940 0.1840 0.5560;   % LISF purple
    0.4660 0.6740 0.1880    % SSF green
];

% Different styles to separate overlapping curves.
lineStyles = {'-', '--', ':', '-.', '-'};
markers    = {'o', 's', '^', 'd', 'v'};

% -------------------------------------------------------------------------
% Figure 1: eta
% -------------------------------------------------------------------------
figure('Color','w','Position',[100 100 650 480]);
hold on; grid on; box on;

for ip = 1:numel(policies)
    plot(centers, eta_prof(ip,:), ...
        'LineStyle', lineStyles{ip}, ...
        'Marker', markers{ip}, ...
        'Color', cols(ip,:), ...
        'LineWidth', 1.5, ...
        'MarkerSize', 5, ...
        'MarkerFaceColor', 'none', ...
        'DisplayName', policies{ip});
end

% Theory benchmark: eta(dmu) proportional to mu F(dmu).
pred = centers / sum(centers);

plot(centers, pred, 'k--', ...
    'LineWidth', 1.3, ...
    'DisplayName', 'theory $\propto \mu F(d\mu)$');

xlabel('service rate $\mu$','Interpreter','latex');
ylabel('idleness mass','Interpreter','latex');
title('$\eta$ idleness by service rate, $\beta=1$','Interpreter','latex');
xlim([mu_min mu_max]);

legend('Location','northeast', ...
    'Box','off', ...
    'Interpreter','latex');

exportgraphics(gcf, 'iid_fig_eta_beta_1_original_readable.png', 'Resolution', 300);
exportgraphics(gcf, 'iid_fig_eta_beta_1_original_readable.pdf', 'ContentType', 'vector');

% -------------------------------------------------------------------------
% Figure 2: xi_2
% -------------------------------------------------------------------------
figure('Color','w','Position',[150 150 650 480]);
hold on; grid on; box on;

for ip = 1:numel(policies)
    plot(centers, xi2_prof(ip,:), ...
        'LineStyle', lineStyles{ip}, ...
        'Marker', markers{ip}, ...
        'Color', cols(ip,:), ...
        'LineWidth', 1.5, ...
        'MarkerSize', 5, ...
        'MarkerFaceColor', 'none', ...
        'DisplayName', policies{ip});
end

xlabel('service rate $\mu$','Interpreter','latex');
ylabel('scaled occupancy mass','Interpreter','latex');
title('$\xi_2$ occupancy by service rate, $\beta=1$','Interpreter','latex');
xlim([mu_min mu_max]);

legend('Location','northeast', ...
    'Box','off', ...
    'Interpreter','latex');

exportgraphics(gcf, 'iid_fig_xi2_beta_1_original_readable.png', 'Resolution', 300);
exportgraphics(gcf, 'iid_fig_xi2_beta_1_original_readable.pdf', 'ContentType', 'vector');

fprintf('Saved figures:\n');
fprintf('  iid_fig_eta_beta_1_original_readable.png\n');
fprintf('  iid_fig_eta_beta_1_original_readable.pdf\n');
fprintf('  iid_fig_xi2_beta_1_original_readable.png\n');
fprintf('  iid_fig_xi2_beta_1_original_readable.pdf\n');

end