function results = fsf_routing_counterexample_DES()
% FSF_ROUTING_COUNTEREXAMPLE_DES
%
% event-driven simulation for the routing-modulus / FSF experiment.
%
% MODEL
% -----
% * J server pools share one common FCFS queue.
% * Pool j contains heterogeneous exponential servers.
% * The total arrival rate is critically loaded:
%
%       lambda^n = Lambda^n - beta*sqrt(n),
%
%   where Lambda^n is the realized total service capacity.
% * The central dispatcher chooses a pool.
% * Inside the selected pool, the local dispatcher always uses FSF:
%   choose the fastest currently idle server.
%
% CENTRAL POLICIES
% ----------------
% 1) most_idle
%       Choose the pool with the largest number of idle servers.
%
% 2) cyclic_oscillation
%       Let theta_n = cTheta/sqrt(n).  During successive theta_n-blocks
%       the preferred pool cycles as
%
%           1, 2, ..., J, 1, 2, ...
%
%       If the preferred pool has no idle server, fall back to the
%       currently most-idle pool.
%
% 3) block_switch
%       Fix one target pool j.  During alternating theta_n-blocks the
%       target pool is made:
%
%           highest priority, lowest priority, highest priority, ...
%
%       This deliberately creates short starvation/replenishment cycles.
%
% MAIN QUANTITIES
% ---------------
% For the target pool j and
%
%       A^F = [mu_min + epsilon, mu_max],
%
% let Y^n(t) be the number of idle fast servers in that pool.
%
% We estimate
%
%   supYhat = sup_{t<=T} Y^n(t)/sqrt(n),
%
%   Chat = (1/sqrt(n))*int_0^T Y^n(t) dt,
%
% and the routing modulus of
%
%   Rhat_j^n(t)
%       = [A_{j,Sigma}^n(t) - Lambda_j^n t]/sqrt(n).
%
% Here A_{j,Sigma}^n counts ALL service initiations in pool j:
%   (i) arrivals sent directly to an idle server in pool j, and
%   (ii) immediate service initiations after a completion when the
%        common queue is nonempty.
%
% COMMON RANDOM NUMBERS
% ---------------------
% For each (n,J,replication), the policies share:
%   * the same arrival epochs,
%   * the same initial service requirements,
%   * the same global stream of unit-exponential service requirements.
%
% The code has two experiments:
%
%   A. Fix J=3 and increase n.
%   B. Fix n and increase J.
%
% The defaults are chosen to reproduce the counterexample experiment.

%% ========================================================================
% 1. PARAMETERS
% =========================================================================

p.muMin     = 0.7;
p.muMax     = 1.3;
p.epsilon   = 0.2;          % fast set starts at muMin + epsilon

p.beta      = 0.5;          % lambda^n = Lambda^n - beta*sqrt(n)
p.gamma     = 1.0;          % abandonment rate of each waiting customer

p.warmup    = 2.0;
p.T         = 2;          % observation horizon after warm-up

p.cTheta    = 1.0;          % theta_n = cTheta/sqrt(n)

% Dense-grid approximation of the routing modulus:
% there are p.pointsPerTheta grid points inside one theta_n interval.
p.pointsPerTheta = 20;

% Experiment A: fixed number of pools, n increases.
p.Jfixed = 3;
p.nVec   = [3000 12000 48000 192000 384000 768000 1536000];

% Add 3072000 here if your machine has enough memory/time:
% p.nVec = [p.nVec 3072000];

% Experiment B: fixed n, number of pools increases.
p.nFixed = 60000;
p.JVec   = [3 5 10 20 50];

p.nRep   = 20;
p.seed   = 240824;

policies = {'most_idle','cyclic_oscillation','block_switch'};
nPolicies = numel(policies);

%% ========================================================================
% 2. EXPERIMENT A: J FIXED, n INCREASES
% =========================================================================

fprintf('\n============================================================\n');
fprintf('Experiment A: J = %d fixed, n increases\n', p.Jfixed);
fprintf('============================================================\n');

nN = numel(p.nVec);

A_supY     = nan(nN,nPolicies,p.nRep);
A_area     = nan(nN,nPolicies,p.nRep);
A_modulus  = nan(nN,nPolicies,p.nRep);
A_deficit  = nan(nN,nPolicies,p.nRep);
A_Ctot      = nan(nN,nPolicies,p.nRep);
A_fastShare = nan(nN,nPolicies,p.nRep);

for in = 1:nN

    n = p.nVec(in);
    J = p.Jfixed;

    % We monitor pool 1.  For the symmetric environment the choice is
    % immaterial; pool 1 is convenient for cyclic oscillation.
    targetPool = 1;

    [mu,poolOf,poolSizes] = make_environment( ...
        n,J,p.muMin,p.muMax);

    LambdaPool  = pool_capacities(mu,poolOf,J);
    LambdaTotal = sum(LambdaPool);
    lambda      = LambdaTotal - p.beta*sqrt(n);

    theta_n = p.cTheta/sqrt(n);

    fprintf('\nn = %d, theta_n = %.6g\n',n,theta_n);

    for rep = 1:p.nRep

        seed = p.seed + 1000003*rep + 1009*n + 17*J;

        % Same primitive randomness is reused for every policy.
        crn = make_common_random_numbers( ...
            n,lambda,p.warmup+p.T,seed);

        for ip = 1:nPolicies

            policy = policies{ip};

            out = simulate_one_policy( ...
                n,J,mu,poolOf,poolSizes, ...
                LambdaPool(targetPool), p.muMin, p.gamma, ...
                p.warmup,p.T,p.cTheta,p.epsilon, ...
                targetPool,policy,crn,p.pointsPerTheta);

            A_supY(in,ip,rep)    = out.supYhat;
            A_area(in,ip,rep)    = out.Chat;
            A_modulus(in,ip,rep) = out.routingModulus;
            A_deficit(in,ip,rep) = out.routingDeficit;
            A_Ctot(in,ip,rep)      = out.CtotHat;
            A_fastShare(in,ip,rep) = out.fastShare;
        end
    end
end

A_medSupY    = median(A_supY,3);
A_medArea    = median(A_area,3);
A_medModulus = median(A_modulus,3);
A_medDeficit = median(A_deficit,3);
A_medCtot      = median(A_Ctot,3);
A_medFastShare = median(A_fastShare,3,'omitnan');

%% ========================================================================
% 3. EXPERIMENT B: n FIXED, J INCREASES
% =========================================================================

fprintf('\n============================================================\n');
fprintf('Experiment B: n = %d fixed, J increases\n', p.nFixed);
fprintf('============================================================\n');

nJ = numel(p.JVec);

B_supY     = nan(nJ,nPolicies,p.nRep);
B_area     = nan(nJ,nPolicies,p.nRep);
B_modulus  = nan(nJ,nPolicies,p.nRep);
B_deficit  = nan(nJ,nPolicies,p.nRep);

for iJ = 1:nJ

    n = p.nFixed;
    J = p.JVec(iJ);
    targetPool = 1;

    [mu,poolOf,poolSizes] = make_environment( ...
        n,J,p.muMin,p.muMax);

    LambdaPool  = pool_capacities(mu,poolOf,J);
    LambdaTotal = sum(LambdaPool);
    lambda      = LambdaTotal - p.beta*sqrt(n);

    fprintf('\nJ = %d\n',J);

    for rep = 1:p.nRep

        seed = p.seed + 1000003*rep + 1009*n + 17*J + 100;

        crn = make_common_random_numbers( ...
            n,lambda,p.warmup+p.T,seed);

        for ip = 1:nPolicies

            policy = policies{ip};

            out = simulate_one_policy( ...
                n,J,mu,poolOf,poolSizes, ...
                LambdaPool(targetPool),p.muMin, p.gamma, ...
                p.warmup,p.T,p.cTheta,p.epsilon, ...
                targetPool,policy,crn,p.pointsPerTheta);

            B_supY(iJ,ip,rep)    = out.supYhat;
            B_area(iJ,ip,rep)    = out.Chat;
            B_modulus(iJ,ip,rep) = out.routingModulus;
            B_deficit(iJ,ip,rep) = out.routingDeficit;
        end
    end
end

B_medSupY    = median(B_supY,3);
B_medArea    = median(B_area,3);
B_medModulus = median(B_modulus,3);
B_medDeficit = median(B_deficit,3);

%% ========================================================================
% 4. PRINT THE MAIN TABLES
% =========================================================================

fprintf('\n\nMedian fast-idleness area, J = %d\n',p.Jfixed);
print_table(p.nVec,policies,A_medArea,'n');

fprintf('\nMedian routing modulus w_T(Rhat,theta_n), J = %d\n',p.Jfixed);
print_table(p.nVec,policies,A_medModulus,'n');

fprintf('\nMedian one-sided routing deficit, J = %d\n',p.Jfixed);
print_table(p.nVec,policies,A_medDeficit,'n');

fprintf('\nMedian post-warm-up fast-idleness share, J = %d\n',p.Jfixed);
print_table(p.nVec,policies,A_medFastShare,'n');

fprintf('\nMedian fast-idleness area, n = %d\n',p.nFixed);
print_table(p.JVec,policies,B_medArea,'J');

%% ========================================================================
% 5. PLOTS
% =========================================================================

figure('Name','Fast-idleness area: n scaling');
hold on;
for ip = 1:nPolicies
    loglog(p.nVec,A_medArea(:,ip),'-o','LineWidth',1.4, ...
        'DisplayName',policy_label(policies{ip}));
end
xlabel('$n$','Interpreter','latex');
ylabel('$\mathrm{median}\ \widehat C_j^n(T,A^F)$', ...
    'Interpreter','latex');
title(sprintf('Fast-idleness area, J=%d',p.Jfixed));
legend('Location','best');
grid on;
hold off;
set(gca,'XScale','log','YScale','log');

figure('Name','Routing modulus: n scaling');
hold on;
for ip = 1:nPolicies
    semilogx(p.nVec,A_medModulus(:,ip),'-o','LineWidth',1.4, ...
        'DisplayName',policy_label(policies{ip}));
end
xlabel('$n$','Interpreter','latex');
ylabel('$\mathrm{median}\ w_T(\widehat R_j^n,\theta_n)$', ...
    'Interpreter','latex');
title(sprintf('Routing modulus, J=%d',p.Jfixed));
legend('Location','best');
grid on;
hold off;
set(gca,'XScale','log');


figure('Name','One-sided routing deficit: n scaling');
hold on;
for ip = 1:nPolicies
    semilogx(p.nVec,A_medDeficit(:,ip),'-o','LineWidth',1.4, ...
        'DisplayName',policy_label(policies{ip}));
end
xlabel('$n$','Interpreter','latex');
ylabel('$\mathrm{median}\ w^-_{j,T}(\theta_n)$', ...
    'Interpreter','latex');
title(sprintf('Short-time routing deficit, J=%d',p.Jfixed));
legend('Location','best');
grid on;
hold off;
set(gca,'XScale','log');


figure('Name','Fast-idleness area: pool-count sensitivity');
hold on;
for ip = 1:nPolicies
    plot(p.JVec,B_medArea(:,ip),'-o','LineWidth',1.4, ...
        'DisplayName',policy_label(policies{ip}));
end
xlabel('$J$','Interpreter','latex');
ylabel('$\mathrm{median}\ \widehat C_j^n(T,A^F)$', ...
    'Interpreter','latex');
title(sprintf('Pool-count sensitivity, n=%d',p.nFixed));
legend('Location','best');
grid on;
hold off;



%% ========================================================================
% 6. RETURN EVERYTHING
% =========================================================================

results.params   = p;
results.policies = policies;

results.nScaling.supY              = A_supY;
results.nScaling.area              = A_area;
results.nScaling.routingModulus    = A_modulus;
results.nScaling.routingDeficit    = A_deficit;
results.nScaling.medianSupY        = A_medSupY;
results.nScaling.medianArea        = A_medArea;
results.nScaling.medianModulus     = A_medModulus;
results.nScaling.medianDeficit     = A_medDeficit;
results.nScaling.CtotHat         = A_Ctot;
results.nScaling.fastShare       = A_fastShare;
results.nScaling.medianCtot      = A_medCtot;
results.nScaling.medianFastShare = A_medFastShare;

results.poolSensitivity.supY           = B_supY;
results.poolSensitivity.area           = B_area;
results.poolSensitivity.routingModulus = B_modulus;
results.poolSensitivity.routingDeficit = B_deficit;
results.poolSensitivity.medianSupY     = B_medSupY;
results.poolSensitivity.medianArea     = B_medArea;
results.poolSensitivity.medianModulus  = B_medModulus;
results.poolSensitivity.medianDeficit  = B_medDeficit;

end


%% ========================================================================
% SIMULATE ONE POLICY
% =========================================================================
function out = simulate_one_policy( ...
    n,J,mu,poolOf,poolSizes,LambdaTarget, muMin, gamma, ...
    warmup,T,cTheta,epsilon,targetPool,policy,crn,pointsPerTheta)

tEnd    = warmup + T;
sqrtN   = sqrt(n);
theta_n = cTheta/sqrtN;

%fastThreshold = min(mu) + epsilon;
fastThreshold = muMin + epsilon;


arrivalTimes = crn.arrivalTimes;
initialExp   = crn.initialExp;
serviceExp   = crn.serviceExp;
abandonExp   = crn.abandonExp;
tieUniform   = crn.tieUniform;

% ------------------------------------------------------------------------
% State at time zero
% ------------------------------------------------------------------------
%
% Every server initially has one job.
% The common waiting queue is empty.
%
% A departure min-heap stores:
%     (next completion time, server index).
%
% Each pool has an idle max-heap ordered by service rate.
% Popping from that heap implements FSF.

depTime   = inf(n+5,1);
depServer = zeros(n+5,1,'uint32');
depSize   = 0;

for k = 1:n
    completionTime = initialExp(k)/mu(k);

    [depTime,depServer,depSize] = minheap_push( ...
        depTime,depServer,depSize,completionTime,k);
end


maxPoolSize = max(poolSizes);

idleRate   = -inf(J,maxPoolSize+5);
idleServer = zeros(J,maxPoolSize+5,'uint32');
idleSize   = zeros(J,1);

idleCount = zeros(J,1);
totalIdle = 0;

queueLength = 0;

arrivalPtr = 1;
servicePtr = 1;

abandonPtr = 1;

% Residual unit-rate Poisson clock for abandonment.
abandonHazardRemaining = double(abandonExp(abandonPtr));

% Y = number of idle fast servers in the target pool.
Y = 0;

% Exact integral of Y/sqrt(n) over the observation window.
areaFastIdle = 0;

% Exact integral of total target-pool idleness over the observation window.
areaTargetIdle = 0;

% Maximum Y/sqrt(n) over the observation window.
maxFastIdle = 0;

% Record every target-pool service initiation after burn-in.
%
% There cannot be more post-initial service starts than arrivals,
% so this is a safe simple preallocation.
targetStartTimes = zeros(numel(arrivalTimes)+10,1);
nTargetStarts = 0;

now = 0;

% ------------------------------------------------------------------------
% Main event loop
% ------------------------------------------------------------------------

while true

    % Next external arrival.
    if arrivalPtr <= numel(arrivalTimes)
        nextArrival = arrivalTimes(arrivalPtr);
    else
        nextArrival = inf;
    end

    % Next abandonment.
    if queueLength > 0
        nextAbandonment = now ...
            + abandonHazardRemaining/(gamma*queueLength);
    else
        nextAbandonment = inf;
    end

    % Next service completion.
    if depSize > 0
        nextDeparture = depTime(1);
    else
        nextDeparture = inf;
    end

    %nextTime = min(nextArrival,nextDeparture);
    nextTime = min([nextArrival,nextDeparture,nextAbandonment]);

    % ------------------------------------------------------------
    % Exact area accumulation between two consecutive event epochs.
    % Y is constant on this interval.
    % ------------------------------------------------------------

    left  = max(now,warmup);
    right = min(nextTime,tEnd);

    if right > left
        areaFastIdle = areaFastIdle ...
            + (right-left)*Y/sqrtN;

        areaTargetIdle = areaTargetIdle ...
            + (right-left)*idleCount(targetPool)/sqrtN;

        maxFastIdle = max(maxFastIdle,Y);
    end

    if nextTime > tEnd
        break;
    end

    % Advance the abandonment time-change clock using the queue length
    % that applies on [now,nextTime).
    if queueLength > 0
        abandonHazardRemaining = abandonHazardRemaining ...
            - gamma*queueLength*(nextTime-now);

        % Remove tiny negative values caused by floating-point error.
        abandonHazardRemaining = max(abandonHazardRemaining,0);
    end

    now = nextTime;

    % ============================================================
    % ARRIVAL EVENT
    % ============================================================
    if nextArrival <= nextDeparture && nextArrival <= nextAbandonment

        if totalIdle > 0
            uTie = tieUniform(arrivalPtr);

            % Central routing chooses a pool.
            chosenPool = choose_pool( ...
                policy,now,idleCount,targetPool,theta_n,uTie);

            % Local FSF chooses the fastest idle server in that pool.
            [idleRate,idleServer,idleSize,~,server] = ...
                maxheap_pop( ...
                idleRate,idleServer,idleSize,chosenPool);

            idleCount(chosenPool) = idleCount(chosenPool)-1;
            totalIdle = totalIdle-1;

            % If the chosen server is a fast idle server in the
            % target pool, the fast-idle count decreases by one.
            if chosenPool == targetPool ...
                    && mu(server) >= fastThreshold
                Y = Y-1;
            end

            % This is a service initiation in the chosen pool.
            if chosenPool == targetPool && now >= warmup
                nTargetStarts = nTargetStarts+1;
                targetStartTimes(nTargetStarts) = now-warmup;
            end

            % Start service using the next common unit exponential.
            E = serviceExp(servicePtr);
            servicePtr = servicePtr+1;

            completionTime = now + E/mu(server);

            [depTime,depServer,depSize] = minheap_push( ...
                depTime,depServer,depSize,completionTime,server);

        else

            % No idle server anywhere: join the common queue.
            queueLength = queueLength+1;
        end

        arrivalPtr = arrivalPtr+1;

    % ============================================================
    % SERVICE COMPLETION EVENT
    % ============================================================
    elseif nextDeparture <= nextAbandonment

        [depTime,depServer,depSize,~,server] = ...
            minheap_pop(depTime,depServer,depSize);

        serverPool = poolOf(server);

        if queueLength > 0

            % Nonidling:
            % a waiting customer starts service immediately at this server.
            queueLength = queueLength-1;

            if serverPool == targetPool && now >= warmup
                nTargetStarts = nTargetStarts+1;
                targetStartTimes(nTargetStarts) = now-warmup;
            end

            E = serviceExp(servicePtr);
            servicePtr = servicePtr+1;

            completionTime = now + E/mu(server);

            [depTime,depServer,depSize] = minheap_push( ...
                depTime,depServer,depSize,completionTime,server);

        else

            % The server becomes idle.
            % Put it into its pool's FSF heap.
            [idleRate,idleServer,idleSize] = maxheap_push( ...
                idleRate,idleServer,idleSize, ...
                serverPool,mu(server),server);

            idleCount(serverPool) = idleCount(serverPool)+1;
            totalIdle = totalIdle+1;

            % If it is a fast server in the target pool, Y increases.
            if serverPool == targetPool ...
                    && mu(server) >= fastThreshold
                Y = Y+1;
            end
        end
    else
        % ============================================================
        % ABANDONMENT EVENT
        % ============================================================
    
        % One waiting customer abandons.
        queueLength = queueLength-1;
    
        % Move to the next jump of the primitive unit-rate
        % abandonment Poisson process.
        abandonPtr = abandonPtr+1;
        abandonHazardRemaining = double(abandonExp(abandonPtr));
    end

    if now >= warmup
        maxFastIdle = max(maxFastIdle,Y);
    end
    
    
end

targetStartTimes = targetStartTimes(1:nTargetStarts);

% ------------------------------------------------------------------------
% Routing modulus
% ------------------------------------------------------------------------

[routingModulus,routingDeficit] = estimate_routing_modulus( ...
    targetStartTimes,LambdaTarget,n,T,theta_n,pointsPerTheta);

out.supYhat       = maxFastIdle/sqrtN;
out.Chat          = areaFastIdle;
out.routingModulus = routingModulus;
out.routingDeficit = routingDeficit;

out.CtotHat = areaTargetIdle;

if areaTargetIdle > 0
    out.fastShare = areaFastIdle/areaTargetIdle;
else
    out.fastShare = NaN;
end

end


%% ========================================================================
% CENTRAL POOL-SELECTION RULE
% =========================================================================
function chosenPool = choose_pool( ...
    policy,t,idleCount,targetPool,theta_n, uTie)

J = numel(idleCount);

switch policy

    % ---------------------------------------------------------------------
    % MOST-IDLE POOL
    % ---------------------------------------------------------------------
    case 'most_idle'

        [~,chosenPool] = uniform_argmax(idleCount,uTie);


    % ---------------------------------------------------------------------
    % CYCLIC OSCILLATION
    %
    % Preferred pools rotate:
    %
    %     1,2,...,J,1,2,...
    %
    % one every theta_n time units.
    % ---------------------------------------------------------------------
    case 'cyclic_oscillation'

        blockNumber = floor(t/theta_n);
        preferredPool = mod(blockNumber,J)+1;

        if idleCount(preferredPool) > 0
            chosenPool = preferredPool;
        else
            % Nonidling fallback.
            [~,chosenPool] = uniform_argmax(idleCount,uTie);
        end


    % ---------------------------------------------------------------------
    % TARGET BLOCK SWITCH
    %
    % Even block: target pool has highest priority.
    % Odd  block: target pool has lowest priority.
    % ---------------------------------------------------------------------
    case 'block_switch'

        blockNumber = floor(t/theta_n);

        if mod(blockNumber,2) == 0

            % Target pool is highest priority.
            if idleCount(targetPool) > 0
                chosenPool = targetPool;
            else
                [~,chosenPool] = uniform_argmax(idleCount,uTie);
            end

        else

            % Target pool is lowest priority.
            otherIdle = idleCount;
            otherIdle(targetPool) = -1;

            [bestOtherCount,bestOtherPool] = uniform_argmax(otherIdle, uTie);

            if bestOtherCount > 0
                chosenPool = bestOtherPool;
            else
                chosenPool = targetPool;
            end
        end


    otherwise
        error('Unknown policy: %s',policy);
end

end
function [maxValue,chosenIndex] = uniform_argmax(x,u)

maxValue = max(x);
candidates = find(x == maxValue);

chosenIndex = candidates( ...
    1 + floor(u*numel(candidates)));

end

%% ========================================================================
% SERVICE-RATE ENVIRONMENT
% =========================================================================
function [mu,poolOf,poolSizes] = make_environment( ...
    n,J,muMin,muMax)

% Pools are as equal in size as possible.
poolSizes = floor(n/J)*ones(J,1);

remainder = mod(n,J);
poolSizes(1:remainder) = poolSizes(1:remainder)+1;

mu     = zeros(n,1);
poolOf = zeros(n,1);

first = 1;

for j = 1:J

    Nj = poolSizes(j);

    % Deterministic quantiles of Uniform[muMin,muMax].
    %
    % This removes environmental Monte Carlo noise and makes the
    % comparison of routing policies easier to interpret.
    q = ((1:Nj)'-0.5)/Nj;
    rates = muMin + (muMax-muMin)*q;

    last = first+Nj-1;

    mu(first:last)     = rates;
    poolOf(first:last) = j;

    first = last+1;
end

end


%% ========================================================================
% POOL CAPACITIES
% =========================================================================
function LambdaPool = pool_capacities(mu,poolOf,J)

LambdaPool = zeros(J,1);

for j = 1:J
    LambdaPool(j) = sum(mu(poolOf==j));
end

end


%% ========================================================================
% COMMON RANDOM NUMBERS
% =========================================================================
function crn = make_common_random_numbers( ...
    n,lambda,tEnd,seed)

rng(seed,'twister');

% ------------------------------------------------------------------------
% External arrivals
% ------------------------------------------------------------------------

meanArrivals = lambda*tEnd;

nGuess = ceil( ...
    meanArrivals ...
    + 10*sqrt(max(meanArrivals,1)) ...
    + 1000);

arrivalTimes = cumsum( ...
    -log(rand(nGuess,1))/lambda);

while arrivalTimes(end) < tEnd

    nExtra = max(1000,ceil(nGuess/4));

    extra = arrivalTimes(end) ...
        + cumsum(-log(rand(nExtra,1))/lambda);

    arrivalTimes = [arrivalTimes;extra]; %#ok<AGROW>
end

arrivalTimes = arrivalTimes(arrivalTimes<=tEnd);

% ------------------------------------------------------------------------
% Service requirements
% ------------------------------------------------------------------------
%
% Initial jobs:
% one unit exponential for every initially busy server.
%
% After time zero:
% every external arrival can create at most one additional service start,
% so numel(arrivalTimes)+10 unit exponentials are sufficient.
%
% We store single precision to keep the large-n experiments memory-friendly.

initialExp = single(-log(rand(n,1)));

serviceExp = single( ...
    -log(rand(numel(arrivalTimes)+10,1)));

% Unit-exponential increments for the abandonment Poisson process.
abandonExp = single( ...
    -log(rand(numel(arrivalTimes)+10,1)));

% Uniform random numbers for pool-level tie breaking.
tieUniform = rand(numel(arrivalTimes)+10,1);

crn.arrivalTimes = arrivalTimes;
crn.initialExp   = initialExp;
crn.serviceExp   = serviceExp;
crn.abandonExp   = abandonExp;
crn.tieUniform = tieUniform;

end


%% ========================================================================
% ROUTING MODULUS
% =========================================================================
function [wFull,wMinus] = estimate_routing_modulus( ...
    serviceStartTimes,LambdaTarget,n,T,theta_n,pointsPerTheta)

% We approximate
%
%   Rhat(t) = [A_j(t)-Lambda_j t]/sqrt(n)
%
% on a dense deterministic grid.
%
% wFull estimates
%
%   sup_{|t-s|<=theta_n} |Rhat(t)-Rhat(s)|.
%
% wMinus estimates the harmful one-sided deficit
%
%   sup_{0<=t-s<=theta_n} [Rhat(s)-Rhat(t)]^+.
%
% Increasing pointsPerTheta improves the approximation.

dt = theta_n/pointsPerTheta;

grid = (0:dt:T)';

if grid(end) < T
    grid = [grid;T];
end

% Evaluate A_j(t) exactly on the grid.
count = zeros(numel(grid),1);

ptr = 1;
currentCount = 0;

for ig = 1:numel(grid)

    while ptr <= numel(serviceStartTimes) ...
            && serviceStartTimes(ptr) <= grid(ig)

        currentCount = currentCount+1;
        ptr = ptr+1;
    end

    count(ig) = currentCount;
end

Rhat = (count-LambdaTarget*grid)/sqrt(n);

wFull  = 0;
wMinus = 0;

left = 1;

for right = 1:numel(grid)

    % Keep only points at most theta_n behind the current point.
    while grid(right)-grid(left) > theta_n
        left = left+1;
    end

    window = Rhat(left:right);

    % Full oscillation over this short window.
    wFull = max(wFull,max(window)-min(window));

    % One-sided deficit ending at the current time.
    wMinus = max(wMinus,max(window)-Rhat(right));
end

end


%% ========================================================================
% PRINT A SMALL TABLE
% =========================================================================
function print_table(x,policies,M,xLabel)

fprintf('%12s',xLabel);

for ip = 1:numel(policies)
    fprintf('%22s',policy_label(policies{ip}));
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


function label = policy_label(policy)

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


%% ========================================================================
% BINARY MIN-HEAP FOR SERVICE-COMPLETION TIMES
% =========================================================================
function [key,value,sizeHeap] = minheap_push( ...
    key,value,sizeHeap,newKey,newValue)

sizeHeap = sizeHeap+1;
i = sizeHeap;

key(i)   = newKey;
value(i) = uint32(newValue);

while i > 1

    parent = floor(i/2);

    if key(parent) <= key(i)
        break;
    end

    [key(parent),key(i)] = deal(key(i),key(parent));
    [value(parent),value(i)] = deal(value(i),value(parent));

    i = parent;
end

end


function [key,value,sizeHeap,outKey,outValue] = minheap_pop( ...
    key,value,sizeHeap)

outKey   = key(1);
outValue = double(value(1));

key(1)   = key(sizeHeap);
value(1) = value(sizeHeap);

key(sizeHeap)   = inf;
value(sizeHeap) = uint32(0);

sizeHeap = sizeHeap-1;

i = 1;

while true

    left  = 2*i;
    right = left+1;

    if left > sizeHeap
        break;
    end

    child = left;

    if right <= sizeHeap && key(right) < key(left)
        child = right;
    end

    if key(i) <= key(child)
        break;
    end

    [key(i),key(child)] = deal(key(child),key(i));
    [value(i),value(child)] = deal(value(child),value(i));

    i = child;
end

end


%% ========================================================================
% BINARY MAX-HEAP FOR FSF IDLE-SERVER SELECTION
% =========================================================================
function [key,value,sizeHeap] = maxheap_push( ...
    key,value,sizeHeap,pool,newKey,newValue)

sizeHeap(pool) = sizeHeap(pool)+1;
i = sizeHeap(pool);

key(pool,i)   = newKey;
value(pool,i) = uint32(newValue);

while i > 1

    parent = floor(i/2);

    if key(pool,parent) >= key(pool,i)
        break;
    end

    [key(pool,parent),key(pool,i)] = ...
        deal(key(pool,i),key(pool,parent));

    [value(pool,parent),value(pool,i)] = ...
        deal(value(pool,i),value(pool,parent));

    i = parent;
end

end


function [key,value,sizeHeap,outKey,outValue] = maxheap_pop( ...
    key,value,sizeHeap,pool)

currentSize = sizeHeap(pool);

outKey   = key(pool,1);
outValue = double(value(pool,1));

key(pool,1)   = key(pool,currentSize);
value(pool,1) = value(pool,currentSize);

key(pool,currentSize)   = -inf;
value(pool,currentSize) = uint32(0);

currentSize = currentSize-1;
sizeHeap(pool) = currentSize;

i = 1;

while true

    left  = 2*i;
    right = left+1;

    if left > currentSize
        break;
    end

    child = left;

    if right <= currentSize ...
            && key(pool,right) > key(pool,left)

        child = right;
    end

    if key(pool,i) >= key(pool,child)
        break;
    end

    [key(pool,i),key(pool,child)] = ...
        deal(key(pool,child),key(pool,i));

    [value(pool,i),value(pool,child)] = ...
        deal(value(pool,child),value(pool,i));

    i = child;
end

end
