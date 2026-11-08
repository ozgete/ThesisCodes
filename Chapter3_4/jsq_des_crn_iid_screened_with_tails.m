function jsq_des_crn_iid_screened_with_tails()
%JSQ_DES_CRN_IID_SCREENED_WITH_TAILS
% -------------------------------------------------------------------------
% Simple DES + CRN simulation for heterogeneous JSQ systems.
%
% Main aims:
%   1. Compare JFSQ, JFIQ, RR, LISF, and SSF under common random numbers.
%   2. Use iid service rates screened for stability by default.
%   3. Record both exact time averages and snapshot averages.
%   4. Produce capacity, tail, relaxation, xi_2, eta, and empirical-tail diagnostics.
%
% Policies:
%   JFSQ = fastest among shortest queues
%   JFIQ = fastest idle if idle servers exist; otherwise random among shortest
%   RR   = random among shortest queues
%   LISF = longest idle server if idle servers exist; otherwise random among shortest
%   SSF  = slowest among shortest queues
%
% Metrics:
%   X1      = (Q1 - n)/sqrt(n)          negative scaled idle count
%   X2      = Q2/sqrt(n)                scaled servers with >=2 jobs
%   X3      = Q3/sqrt(n)                scaled servers with >=3 jobs
%   Xplus1  = (total jobs - n)/sqrt(n)
%   Xplus2  = waiting jobs/sqrt(n)
%
% DES structure:
%   setup -> run many replications -> simulate one policy -> collect results
% -------------------------------------------------------------------------

%% 1. Parameters

p.n       = 500;
p.epsilon = 0.3;       % service rates in [1-epsilon, 1+epsilon]
p.T_end   = 3000;
p.T_burn  = 300;
p.n_snap  = 500;
p.nb      = 30;
p.seed    = 12345;

% Initial state targets:
%   X1(0) = (Q1(0)-n)/sqrt(n) approx x1_0
%   X2(0) = Q2(0)/sqrt(n)     approx x2_0
p.x1_0 = -1.5;
p.x2_0 =  1.0;

% Default choice for this version: iid service rates with stability screening.
% This keeps random finite-n service environments while ensuring stability
% at the smallest beta value. Other option: 'quantile'.
p.mu_mode = 'iid_screened';

% Empirical tail plots are drawn for the beta value closest to this.
p.tail_beta = 1.0;

beta_values = [0.1 0.25 0.5 0.75 1.0 1.5 2.0 3.0];
policies    = {'JFSQ','JFIQ','RR','LISF','SSF'};
R           = 50;

if p.T_burn >= p.T_end
    error('T_burn must be smaller than T_end.');
end

%% 2. Storage

nB = numel(beta_values);
nP = numel(policies);
nM = 5;                  % X1, X2, X3, Xplus1, Xplus2
metric_names = {'X_1','X_2','X_3','X_{+1}','X_{+2}'};

avg_exact = nan(nB, R, nP, nM);       % exact integral time average
avg_snap  = nan(nB, R, nP, nM);       % snapshot average
term      = nan(nB, R, nP, nM);       % terminal value

tail_exact = nan(nB, R, nP);          % avg of Xplus2 - X2 = X3 + X4 + ...
x3_exact   = nan(nB, R, nP);          % avg X3

xi2_avg = nan(nB, R, nP, p.nb);       % post-burn-in time-averaged xi2 profile
eta_win = nan(nB, R, nP, p.nb);       % post-burn-in cumulative idleness profile

Beff = nan(nB, R);                    % beta + sqrt(n)(mean(mu)-1)
Stab = false(nB, R);                  % sum(mu) > arrival rate

MuCapacity = nan(R, 1);
MuMean     = nan(R, 1);
MuAttempts = nan(R, 1);

% For relaxation diagnostic: store JFSQ-RR snapshot trajectory differences.
TrajDiff_JR = nan(nB, R, p.n_snap + 1, nM);
rec_t_ref   = [];

iJ = find(strcmp(policies, 'JFSQ'));
iR = find(strcmp(policies, 'RR'));
iS = find(strcmp(policies, 'SSF'));

% Storage for empirical tail plots at beta closest to p.tail_beta.
snap_grid = [0; (1:p.n_snap)' * (p.T_end / p.n_snap)];
keep_snap = snap_grid >= p.T_burn;
nKeepTail = sum(keep_snap);
tail_Xplus1_samples = nan(nP, R * nKeepTail);
tail_Xplus2_samples = nan(nP, R * nKeepTail);
[~, tail_beta_index] = min(abs(beta_values - p.tail_beta));

fprintf('DES CRN simulation: n=%d, eps=%.2f, T=%g, T_burn=%g, R=%d\n', ...
    p.n, p.epsilon, p.T_end, p.T_burn, R);
fprintf('mu_mode = %s\n', p.mu_mode);

tic;

%% 3. Monte Carlo loop

for r = 1:R

    % Common service rates for this replication.
    [mu, attempts] = make_service_rates(p, beta_values, r);
    MuCapacity(r) = sum(mu);
    MuMean(r)     = mean(mu);
    MuAttempts(r) = attempts;

    % Common initial state.
    rsInit = RandStream('mt19937ar', 'Seed', p.seed + 200000 + r);
    Q0 = make_initial_state(p.n, p.x1_0, p.x2_0, rsInit);

    % Common arrival and service random numbers.
    rsCRN = RandStream('mt19937ar', 'Seed', p.seed + r);

    Narr = ceil(1.5 * p.n * p.T_end) + 1000;
    Acum = cumsum(-log(rand(rsCRN, Narr, 1)));

    Bsvc = ceil(3 * p.T_end * (1 + p.epsilon)) + 200;
    Es   = -log(rand(rsCRN, p.n, Bsvc));

    fprintf('rep %2d/%d: mean(mu)=%.6f, cap=%.3f, attempts=%d\n', ...
        r, R, mean(mu), sum(mu), attempts);

    for ib = 1:nB

        beta = beta_values(ib);
        nlambda = p.n - beta * sqrt(p.n);
        Atimes  = Acum / nlambda;

        Beff(ib, r) = sqrt(p.n) * (mean(mu) - nlambda / p.n);
        Stab(ib, r) = sum(mu) > nlambda;

        % Run all policies on the same inputs.
        outs = cell(1, nP);
        for ip = 1:nP
            rr = RandStream('mt19937ar', 'Seed', p.seed + 777000 + r);
            outs{ip} = simulate_one_policy(policies{ip}, p, mu, Q0, Atimes, Es, rr);
        end

        if isempty(rec_t_ref)
            rec_t_ref = outs{iJ}.t;
        end

        % Store policy-specific results.
        for ip = 1:nP
            avg_exact(ib,r,ip,:) = outs{ip}.avg_exact;
            avg_snap(ib,r,ip,:)  = outs{ip}.avg_snap;
            term(ib,r,ip,:)      = outs{ip}.terminal;

            tail_exact(ib,r,ip)  = outs{ip}.tail_exact;
            x3_exact(ib,r,ip)    = outs{ip}.avg_exact(3);

            xi2_avg(ib,r,ip,:)   = outs{ip}.xi2_avg;
            eta_win(ib,r,ip,:)   = outs{ip}.eta_win;

            % Store post-burn-in snapshot samples for empirical tail plots
            % at the selected beta. These approximate stationary samples.
            if ib == tail_beta_index
                cols = (r-1) * nKeepTail + (1:nKeepTail);
                tail_Xplus1_samples(ip, cols) = outs{ip}.Xplus1(keep_snap)';
                tail_Xplus2_samples(ip, cols) = outs{ip}.Xplus2(keep_snap)';
            end
        end

        % JFSQ - RR relaxation trajectories.
        TrajDiff_JR(ib,r,:,1) = outs{iJ}.X1      - outs{iR}.X1;
        TrajDiff_JR(ib,r,:,2) = outs{iJ}.X2      - outs{iR}.X2;
        TrajDiff_JR(ib,r,:,3) = outs{iJ}.X3      - outs{iR}.X3;
        TrajDiff_JR(ib,r,:,4) = outs{iJ}.Xplus1  - outs{iR}.Xplus1;
        TrajDiff_JR(ib,r,:,5) = outs{iJ}.Xplus2  - outs{iR}.Xplus2;
    end

    fprintf('rep %2d/%d done, elapsed %.1fs\n', r, R, toc);
end

%% 4. Aggregate paired differences

D_JR_exact = squeeze(avg_exact(:,:,iJ,:) - avg_exact(:,:,iR,:));
D_JS_exact = squeeze(avg_exact(:,:,iJ,:) - avg_exact(:,:,iS,:));

D_JR_snap  = squeeze(avg_snap(:,:,iJ,:) - avg_snap(:,:,iR,:));
D_JS_snap  = squeeze(avg_snap(:,:,iJ,:) - avg_snap(:,:,iS,:));

[mJR, ciJR] = mean_ci(D_JR_exact, R);
[mJS, ciJS] = mean_ci(D_JS_exact, R);

[mJR_snap, ciJR_snap] = mean_ci(D_JR_snap, R);
[mJS_snap, ciJS_snap] = mean_ci(D_JS_snap, R);

pStab = 100 * mean(Stab, 2);
mBeff = mean(Beff, 2);

%% 5. Plots

plot_difference_panels(beta_values, mJR, ciJR, metric_names, ...
    'Exact time averages: JFSQ - RR  (negative favours JFSQ)', ...
    'iid_fig_exact_JFSQ_minus_RR.png');

plot_difference_panels(beta_values, mJS, ciJS, metric_names, ...
    'Exact time averages: JFSQ - SSF  (negative favours JFSQ)', ...
    'iid_fig_exact_JFSQ_minus_SSF.png');

plot_absolute_waiting(beta_values, avg_exact, policies, R, ...
    'iid_fig_absolute_Xplus2_by_policy.png');

plot_exact_vs_snapshot(beta_values, mJR, ciJR, mJR_snap, ciJR_snap, ...
    'JFSQ - RR: exact vs snapshot averages', ...
    'iid_fig_exact_vs_snapshot_JFSQ_RR.png');

plot_tail_diagnostics(beta_values, tail_exact, x3_exact, policies, R, ...
    'iid_fig_tail_diagnostics.png');

plot_profiles(beta_values, xi2_avg, eta_win, policies, p, mu, ...
    'iid_fig_profiles_beta_1.png');

plot_relaxation(rec_t_ref, beta_values, TrajDiff_JR, p, ...
    'iid_fig_relaxation_JFSQ_RR.png');

plot_capacity(beta_values, pStab, mBeff, ...
    'iid_fig_capacity_check.png');

plot_empirical_tail(tail_Xplus1_samples, policies, ...
    sprintf('Empirical tail: X_{+1}, \\beta=%.2f', beta_values(tail_beta_index)), ...
    'y', 'Empirical tail probability', ...
    'iid_fig_empirical_tail_Xplus1.png');

plot_empirical_tail(tail_Xplus2_samples, policies, ...
    sprintf('Empirical tail: X_{+2}, \\beta=%.2f', beta_values(tail_beta_index)), ...
    'y', 'Empirical tail probability', ...
    'iid_fig_empirical_tail_Xplus2.png');

%% 6. Save summary

bb = beta_values(:);

Tsum = table(bb, pStab, mBeff, ...
    mJR(:,4), ciJR(:,4), mJR(:,5), ciJR(:,5), ...
    mJS(:,4), ciJS(:,4), mJS(:,5), ciJS(:,5), ...
    mJR_snap(:,5), ciJR_snap(:,5), ...
    'VariableNames', {'beta','pct_stable','mean_beff', ...
    'JFSQ_minus_RR_Xplus1_exact','ci_JR_Xplus1_exact', ...
    'JFSQ_minus_RR_Xplus2_exact','ci_JR_Xplus2_exact', ...
    'JFSQ_minus_SSF_Xplus1_exact','ci_JS_Xplus1_exact', ...
    'JFSQ_minus_SSF_Xplus2_exact','ci_JS_Xplus2_exact', ...
    'JFSQ_minus_RR_Xplus2_snapshot','ci_JR_Xplus2_snapshot'});

writetable(Tsum, 'jsq_des_crn_iid_screened_summary.csv');

save('jsq_des_crn_iid_screened_results.mat', ...
    'p', 'beta_values', 'policies', 'R', ...
    'avg_exact', 'avg_snap', 'term', ...
    'tail_exact', 'x3_exact', 'xi2_avg', 'eta_win', ...
    'Beff', 'Stab', 'MuCapacity', 'MuMean', 'MuAttempts', ...
    'D_JR_exact', 'D_JS_exact', 'D_JR_snap', 'D_JS_snap', ...
    'mJR', 'ciJR', 'mJS', 'ciJS', ...
    'mJR_snap', 'ciJR_snap', 'mJS_snap', 'ciJS_snap', ...
    'TrajDiff_JR', 'rec_t_ref', ...
    'tail_Xplus1_samples', 'tail_Xplus2_samples', 'tail_beta_index');

disp(Tsum);

fprintf('\nSaved figures and files:\n');
fprintf('  iid_fig_exact_JFSQ_minus_RR.png\n');
fprintf('  iid_fig_exact_JFSQ_minus_SSF.png\n');
fprintf('  iid_fig_absolute_Xplus2_by_policy.png\n');
fprintf('  iid_fig_exact_vs_snapshot_JFSQ_RR.png\n');
fprintf('  iid_fig_tail_diagnostics.png\n');
fprintf('  iid_fig_profiles_beta_1.png\n');
fprintf('  iid_fig_relaxation_JFSQ_RR.png\n');
fprintf('  iid_fig_capacity_check.png\n');
fprintf('  iid_fig_empirical_tail_Xplus1.png\n');
fprintf('  iid_fig_empirical_tail_Xplus2.png\n');
fprintf('  jsq_des_crn_iid_screened_summary.csv\n');
fprintf('  jsq_des_crn_iid_screened_results.mat\n');

end

%% ========================================================================
function out = simulate_one_policy(policy, p, mu, Q0, Atimes, Es, rr)
%SIMULATE_ONE_POLICY
% Event-driven simulation of one policy.
% Random inputs mu, Q0, Atimes, and Es are supplied from outside.

n      = p.n;
T_end  = p.T_end;
T_burn = p.T_burn;
nb     = p.nb;

sqrtn = sqrt(n);

mu_min = 1 - p.epsilon;
mu_max = 1 + p.epsilon;
bin_edges = linspace(mu_min, mu_max, nb + 1);
if p.epsilon == 0
    % Homogeneous sanity-check case: all servers have the same rate,
    % so all servers are assigned to one bin.
    bin_of = ones(n, 1);
else
    bin_width = (mu_max - mu_min) / nb;
    bin_of = max(1, min(nb, ceil((mu - mu_min) / bin_width)));
end

% Snapshot grid.
snap_dt    = T_end / p.n_snap;
snap_times = (1:p.n_snap)' * snap_dt;

% State.
now_t = 0;
Q = Q0(:);

% Running scalar counters.
Q1 = sum(Q >= 1);
Q2 = sum(Q >= 2);
Q3 = sum(Q >= 3);
total_jobs   = sum(Q);
waiting_jobs = sum(max(Q - 1, 0));

% Running profile counters.
xi2_count = accumarray(bin_of, double(Q >= 2), [nb, 1])';
xi3_count = accumarray(bin_of, double(Q >= 3), [nb, 1])';

% Cumulative idleness.
AI_full = zeros(n, 1);
AI_win  = zeros(n, 1);

% For LISF: idle_since(k) is the time when server k last became idle.
% Busy servers have Inf. Initially idle servers have idle_since=0.
idle_since = zeros(n, 1);
idle_since(Q > 0) = Inf;

% Routing measure alpha_1 diagnostic: arrivals routed when all servers busy.
a1_count = zeros(1, nb);

% Event calendar:
% EC(1)      arrival
% EC(2:n+1)  service completions
% EC(n+2)    snapshot
% EC(n+3)    end
EC = inf(n+3, 1);

aptr = 1;
EC(1) = Atimes(aptr);

Bsvc = size(Es, 2);
sptr = ones(n, 1);
busy0 = find(Q > 0);
for jj = 1:numel(busy0)
    k = busy0(jj);
    EC(k+1) = Es(k, 1) / mu(k);
    sptr(k) = 2;
end

EC(n+2) = snap_dt;
EC(n+3) = T_end;

% Snapshot records.
t       = zeros(p.n_snap + 1, 1);
X1      = zeros(p.n_snap + 1, 1);
X2      = zeros(p.n_snap + 1, 1);
X3      = zeros(p.n_snap + 1, 1);
Xplus1  = zeros(p.n_snap + 1, 1);
Xplus2  = zeros(p.n_snap + 1, 1);

snap_idx = 1;
[t(snap_idx), X1(snap_idx), X2(snap_idx), X3(snap_idx), ...
    Xplus1(snap_idx), Xplus2(snap_idx)] = ...
    scalar_snapshot(now_t, n, Q1, Q2, Q3, total_jobs, waiting_jobs);
snap_idx = 2;

% Exact time-average accumulators over [T_burn, T_end].
area_metric = zeros(1, 5);
area_tail   = 0;
area_xi2    = zeros(1, nb);

% Main event loop.
while now_t < T_end

    [next_t, event_id] = min(EC);
    dt = next_t - now_t;

    % Integrate exact averages over the overlap with [T_burn, T_end].
    dt_keep = max(0, min(next_t, T_end) - max(now_t, T_burn));

    if dt_keep > 0
        current_metric = current_metrics(n, Q1, Q2, Q3, total_jobs, waiting_jobs);
        area_metric = area_metric + dt_keep * current_metric;
        area_tail   = area_tail + dt_keep * (current_metric(5) - current_metric(2));
        area_xi2    = area_xi2 + dt_keep * (xi2_count / sqrtn);
        AI_win      = AI_win + dt_keep * (Q == 0);
    end

    % Full cumulative idleness, useful if one later wants eta over [0,T].
    AI_full = AI_full + dt * (Q == 0);

    now_t = next_t;

    if event_id == 1
        % Arrival.
        shortest = min(Q);
        shortest_set = find(Q == shortest);
        k = choose_server(policy, shortest, shortest_set, mu, idle_since, rr);

        if shortest >= 1
            a1_count(bin_of(k)) = a1_count(bin_of(k)) + 1;
        end

        oldQ = Q(k);
        Q(k) = oldQ + 1;

        [Q1,Q2,Q3,total_jobs,waiting_jobs,xi2_count,xi3_count] = ...
            update_after_arrival(oldQ, bin_of(k), Q1,Q2,Q3,total_jobs, ...
            waiting_jobs, xi2_count, xi3_count);

        if oldQ == 0
            idle_since(k) = Inf;
            if sptr(k) > Bsvc
                error('Service buffer exhausted. Increase Bsvc.');
            end
            EC(k+1) = now_t + Es(k, sptr(k)) / mu(k);
            sptr(k) = sptr(k) + 1;
        end

        aptr = aptr + 1;
        if aptr <= numel(Atimes)
            EC(1) = Atimes(aptr);
        else
            EC(1) = inf;
        end

    elseif event_id == n + 2
        % Snapshot.
        [t(snap_idx), X1(snap_idx), X2(snap_idx), X3(snap_idx), ...
            Xplus1(snap_idx), Xplus2(snap_idx)] = ...
            scalar_snapshot(now_t, n, Q1, Q2, Q3, total_jobs, waiting_jobs);

        snap_idx = snap_idx + 1;
        if snap_idx > p.n_snap + 1
            EC(n+2) = inf;
        else
            EC(n+2) = snap_times(snap_idx - 1);
        end

    elseif event_id == n + 3
        break;

    else
        % Service completion.
        k = event_id - 1;
        oldQ = Q(k);
        Q(k) = oldQ - 1;

        [Q1,Q2,Q3,total_jobs,waiting_jobs,xi2_count,xi3_count] = ...
            update_after_departure(oldQ, bin_of(k), Q1,Q2,Q3,total_jobs, ...
            waiting_jobs, xi2_count, xi3_count);

        if Q(k) > 0
            if sptr(k) > Bsvc
                error('Service buffer exhausted. Increase Bsvc.');
            end
            EC(k+1) = now_t + Es(k, sptr(k)) / mu(k);
            sptr(k) = sptr(k) + 1;
        else
            EC(k+1) = inf;
            idle_since(k) = now_t;
        end
    end
end

% Snapshot average.
keep = t >= T_burn;
avg_snap = [mean(X1(keep)), mean(X2(keep)), mean(X3(keep)), ...
            mean(Xplus1(keep)), mean(Xplus2(keep))];

% Exact average.
avg_exact = area_metric / (T_end - T_burn);
tail_exact = area_tail / (T_end - T_burn);
xi2_avg = area_xi2 / (T_end - T_burn);

% Post-burn-in eta.
h = accumarray(bin_of, AI_win, [nb, 1])';
if sum(h) > 0
    eta_win = h / sum(h);
else
    eta_win = zeros(1, nb);
end

% Terminal metrics.
terminal = current_metrics(n, Q1, Q2, Q3, total_jobs, waiting_jobs);

% Output.
out.policy = policy;
out.t = t;
out.X1 = X1;
out.X2 = X2;
out.X3 = X3;
out.Xplus1 = Xplus1;
out.Xplus2 = Xplus2;

out.avg_exact = avg_exact;
out.avg_snap = avg_snap;
out.terminal = terminal;
out.tail_exact = tail_exact;
out.xi2_avg = xi2_avg;
out.eta_win = eta_win;
out.a1_count = a1_count;
out.final_Q = Q;
out.AI_full = AI_full;

end

%% ========================================================================
function [mu, attempts] = make_service_rates(p, beta_values, r)
%MAKE_SERVICE_RATES
% Default: iid service rates screened for stability at the smallest beta.
% In iid_screened mode, mean(mu) is random and the realised effective slack
% is beta_eff = beta + sqrt(n)*(mean(mu)-1).
% In quantile mode, mean(mu)=1 exactly.

mu_min = 1 - p.epsilon;
mu_max = 1 + p.epsilon;

rsMu = RandStream('mt19937ar', 'Seed', p.seed + 100000 + r);

switch lower(p.mu_mode)

    case 'quantile'
        u = ((1:p.n)' - 0.5) / p.n;
        mu = mu_min + (mu_max - mu_min) * u;
        [~, order] = sort(rand(rsMu, p.n, 1));
        mu = mu(order);
        attempts = 1;

    case 'iid_screened'
        beta_min = min(beta_values);
        max_arrival_rate = p.n - beta_min * sqrt(p.n);
        max_attempts = 10000;

        for attempts = 1:max_attempts
            mu = mu_min + (mu_max - mu_min) * rand(rsMu, p.n, 1);
            if sum(mu) > max_arrival_rate
                return;
            end
        end
        error('Could not draw stable service rates after %d attempts.', max_attempts);

    otherwise
        error('Unknown mu_mode: %s', p.mu_mode);
end

end

%% ========================================================================
function Q0 = make_initial_state(n, x1_0, x2_0, rs)
%MAKE_INITIAL_STATE
% Queue lengths are initially only 0, 1, or 2.

if x1_0 > 0
    error('x1_0 must be <= 0.');
end
if x2_0 < 0
    error('x2_0 must be >= 0.');
end

s = sqrt(n);
Q1 = round(n + x1_0 * s);
Q2 = round(x2_0 * s);

Q1 = max(0, min(n, Q1));
Q2 = max(0, min(Q1, Q2));

Q0 = zeros(n, 1);

if Q1 > 0
    busy = sample_without_replacement(n, Q1, rs);
    Q0(busy) = 1;

    if Q2 > 0
        idx_two = sample_without_replacement(Q1, Q2, rs);
        two = busy(idx_two);
        Q0(two) = 2;
    end
end

end

%% ========================================================================
function idx = sample_without_replacement(n, m, rs)

if m == 0
    idx = [];
    return;
end

[~, order] = sort(rand(rs, n, 1));
idx = order(1:m);

end

%% ========================================================================
function k = choose_server(policy, shortest, S, mu, idle_since, rr)
%CHOOSE_SERVER
% Tie-breaking among the shortest queues.
%
% For JFIQ and LISF, the special rule is used only when the shortest
% queues are idle queues, i.e. shortest==0. When all servers are busy,
% they use random tie-breaking among shortest busy queues.

switch upper(policy)
    case 'JFSQ'
        [~, j] = max(mu(S));
        k = S(j);

    case 'RR'
        j = randi(rr, numel(S));
        k = S(j);

    case 'SSF'
        [~, j] = min(mu(S));
        k = S(j);

    case 'JFIQ'
        if shortest == 0
            [~, j] = max(mu(S));
            k = S(j);
        else
            j = randi(rr, numel(S));
            k = S(j);
        end

    case 'LISF'
        if shortest == 0
            [~, j] = min(idle_since(S));   % earliest idle time = longest idle
            k = S(j);
        else
            j = randi(rr, numel(S));
            k = S(j);
        end

    otherwise
        error('Unknown policy: %s', policy);
end

end

%% ========================================================================
function metric = current_metrics(n, Q1, Q2, Q3, total_jobs, waiting_jobs)

s = sqrt(n);
metric = [ ...
    (Q1 - n) / s, ...
     Q2 / s, ...
     Q3 / s, ...
    (total_jobs - n) / s, ...
     waiting_jobs / s];

end

%% ========================================================================
function [t0, X1, X2, X3, Xplus1, Xplus2] = scalar_snapshot(t0, n, Q1, Q2, Q3, total_jobs, waiting_jobs)

m = current_metrics(n, Q1, Q2, Q3, total_jobs, waiting_jobs);
X1 = m(1);
X2 = m(2);
X3 = m(3);
Xplus1 = m(4);
Xplus2 = m(5);

end

%% ========================================================================
function [Q1,Q2,Q3,total_jobs,waiting_jobs,xi2_count,xi3_count] = ...
    update_after_arrival(oldQ, b, Q1,Q2,Q3,total_jobs,waiting_jobs,xi2_count,xi3_count)

% oldQ -> oldQ + 1
total_jobs = total_jobs + 1;

if oldQ == 0
    Q1 = Q1 + 1;
elseif oldQ == 1
    Q2 = Q2 + 1;
    waiting_jobs = waiting_jobs + 1;
    xi2_count(b) = xi2_count(b) + 1;
elseif oldQ == 2
    Q3 = Q3 + 1;
    waiting_jobs = waiting_jobs + 1;
    xi3_count(b) = xi3_count(b) + 1;
else
    waiting_jobs = waiting_jobs + 1;
end

end

%% ========================================================================
function [Q1,Q2,Q3,total_jobs,waiting_jobs,xi2_count,xi3_count] = ...
    update_after_departure(oldQ, b, Q1,Q2,Q3,total_jobs,waiting_jobs,xi2_count,xi3_count)

% oldQ -> oldQ - 1
total_jobs = total_jobs - 1;

if oldQ == 1
    Q1 = Q1 - 1;
elseif oldQ == 2
    Q2 = Q2 - 1;
    waiting_jobs = waiting_jobs - 1;
    xi2_count(b) = xi2_count(b) - 1;
elseif oldQ == 3
    Q3 = Q3 - 1;
    waiting_jobs = waiting_jobs - 1;
    xi3_count(b) = xi3_count(b) - 1;
else
    waiting_jobs = waiting_jobs - 1;
end

end

%% ========================================================================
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
