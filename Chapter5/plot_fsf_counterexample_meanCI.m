%% ========================================================================
%  POST-PROCESSING FOR THE FSF SHORT-WINDOW NUMERICAL ILLUSTRATION
%
%  This script does NOT rerun the simulation.
%
%  It loads the stored replication-level output from
%
%      fsf_counterexample_results.mat
%
%  and produces the two figures used in the thesis:
%
%    1. Fast-idleness area
%    2. Short-window routing modulus
%
%  Each plotted point is the sample mean across replications.
%  Error bars show approximate 95% confidence intervals.
% ========================================================================

clear;
clc;
close all;

%% ========================================================================
% 1. LOAD STORED SIMULATION OUTPUT
% ========================================================================

resultFile = 'fsf_counterexample_results.mat';

if ~isfile(resultFile)
    error(['Cannot find ', resultFile, '. ', ...
        'First run the simulation and save the output using:\n', ...
        'results = fsf_routing_counterexample_DES();\n', ...
        'save(''fsf_counterexample_results.mat'',''results'');']);
end

S = load(resultFile,'results');
results = S.results;

p        = results.params;
policies = results.policies;

% Replication-level Experiment A output.
A_area    = results.nScaling.area;
A_modulus = results.nScaling.routingModulus;

R = size(A_area,3);

fprintf('\nNumber of replications: %d\n',R);

%% ========================================================================
% 2. MEANS AND 95%% CONFIDENCE INTERVALS
% ========================================================================

% Sample means.
A_meanArea    = mean(A_area,3);
A_meanModulus = mean(A_modulus,3);

% Standard errors.
A_seArea = std(A_area,0,3) ./ sqrt(R);

A_seModulus = std(A_modulus,0,3) ./ sqrt(R);

% Student-t critical value for a two-sided 95% confidence interval.
%
% tinv requires the Statistics and Machine Learning Toolbox.
% For the current experiment R = 20, t_{0.975,19} = 2.093.
if exist('tinv','file') == 2

    tCrit = tinv(0.975,R-1);

elseif R == 20

    tCrit = 2.093;

else

    warning(['tinv is unavailable. Using the normal approximation ', ...
        '1.96 for the 95%% confidence interval.']);

    tCrit = 1.96;

end

A_ciArea = tCrit .* A_seArea;

A_ciModulus = tCrit .* A_seModulus;

%% ========================================================================
% 3. PRINT MEANS
% ========================================================================

fprintf('\n============================================================\n');
fprintf('Mean fast-idleness area, J = %d\n',p.Jfixed);
fprintf('============================================================\n');

print_table_local( ...
    p.nVec,policies,A_meanArea,'n');

fprintf('\n============================================================\n');
fprintf('Mean routing modulus, J = %d\n',p.Jfixed);
fprintf('============================================================\n');

print_table_local( ...
    p.nVec,policies,A_meanModulus,'n');

%% ========================================================================
% 4. FAST-IDLENESS AREA
% ========================================================================

figure( ...
    'Name','Fast-idleness area: mean and 95% CI', ...
    'Color','w');

hold on;

for ip = 1:numel(policies)

    y  = A_meanArea(:,ip);
    ci = A_ciArea(:,ip);

    % On a logarithmic y-axis the lower endpoint must be positive.
    % Clip only the displayed lower error bar if necessary.
    lowerBound = max(y-ci,realmin);
    lowerError = y-lowerBound;
    upperError = ci;

    errorbar( ...
        p.nVec, ...
        y, ...
        lowerError, ...
        upperError, ...
        '-o', ...
        'LineWidth',1.4, ...
        'MarkerSize',6, ...
        'DisplayName',policy_label_local(policies{ip}));

end

set(gca, ...
    'XScale','log', ...
    'YScale','log', ...
    'FontSize',11);

xlabel('$n$', ...
    'Interpreter','latex');

ylabel( ...
    '$\mathrm{mean}\ \widehat C_1^{\pi,n}(T,\mathbf{A}^F)$', ...
    'Interpreter','latex');

title(sprintf( ...
    'Fast-idleness area, $J=%d$',p.Jfixed), ...
    'Interpreter','latex');

legend( ...
    'Location','best', ...
    'Interpreter','latex');

grid on;
box on;

hold off;

%% ========================================================================
% 5. SHORT-WINDOW ROUTING MODULUS
% ========================================================================

figure( ...
    'Name','Routing modulus: mean and 95% CI', ...
    'Color','w');

hold on;

for ip = 1:numel(policies)

    errorbar( ...
        p.nVec, ...
        A_meanModulus(:,ip), ...
        A_ciModulus(:,ip), ...
        '-o', ...
        'LineWidth',1.4, ...
        'MarkerSize',6, ...
        'DisplayName',policy_label_local(policies{ip}));

end

set(gca, ...
    'XScale','log', ...
    'FontSize',11);

xlabel('$n$', ...
    'Interpreter','latex');

ylabel( ...
    ['$\mathrm{mean}\ w_T(' ...
     '\widehat A_{1,\Sigma}^{\circ,\pi,n},\theta_n)$'], ...
    'Interpreter','latex');

title(sprintf( ...
    'Routing modulus, $J=%d$',p.Jfixed), ...
    'Interpreter','latex');

legend( ...
    'Location','best', ...
    'Interpreter','latex');

grid on;
box on;

hold off;

%% ========================================================================
% 6. STORE POST-PROCESSED QUANTITIES
% ========================================================================

post.meanArea       = A_meanArea;
post.meanModulus    = A_meanModulus;

post.seArea         = A_seArea;
post.seModulus      = A_seModulus;

post.ciArea95       = A_ciArea;
post.ciModulus95    = A_ciModulus;

post.tCritical      = tCrit;
post.nRep           = R;

save( ...
    'fsf_counterexample_postprocessed.mat', ...
    'post');

fprintf('\nPost-processed results saved to:\n');
fprintf('  fsf_counterexample_postprocessed.mat\n');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function print_table_local(x,policies,M,xLabel)

fprintf('%12s',xLabel);

for ip = 1:numel(policies)

    fprintf( ...
        '%22s', ...
        policy_label_local(policies{ip}));

end

fprintf('\n');

for i = 1:numel(x)

    fprintf('%12d',x(i));

    for ip = 1:numel(policies)

        fprintf('%22.6f',M(i,ip));

    end

    fprintf('\n');

end

end


function label = policy_label_local(policy)

switch policy

    case 'most_idle'

        label = 'Most idle';

    case 'cyclic_oscillation'

        label = 'Cyclic oscillation';

    case 'block_switch'

        label = 'Block switch';

    otherwise

        label = policy;

end

end