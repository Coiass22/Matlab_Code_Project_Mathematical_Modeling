
function hypercube_cutoff_demo(n, num_trials, max_time, dt)
% hypercube_cutoff_demo Simulate and plot total variation distance vs time
% for the lazy random walk on the n-dimensional hypercube, illustrating
% the cutoff phenomenon.
%
% Usage:
%   hypercube_cutoff_demo(n, num_trials, max_time, dt)
%
% Inputs:
%   n          - dimension of the hypercube (positive integer)
%   num_trials - number of independent Monte Carlo trials to estimate TV
%   max_time   - maximum time to simulate (in discrete steps)
%   dt         - time step for evaluation (integer, >=1)
%
% This function simulates the lazy simple random walk on vertices {0,1}^n.
% The stationary distribution is uniform on 2^n vertices. We estimate total
% variation distance at times 0:dt:max_time by computing empirical
% distributions from num_trials independent walks started at the all-zero
% vertex. The lazy chain: with probability 1/2 stay in place, with prob
% 1/2 pick a coordinate uniformly and flip it.

% Input checks and defaults
if nargin < 1 || isempty(n), n = 10; end
if nargin < 2 || isempty(num_trials), num_trials = 20000; end
if nargin < 3 || isempty(max_time), max_time = 3*n; end
if nargin < 4 || isempty(dt), dt = 1; end
assert(n>=1 && n==floor(n), 'n must be positive integer');
assert(num_trials>=1 && num_trials==floor(num_trials), 'num_trials positive integer');
assert(max_time>=0 && max_time==floor(max_time), 'max_time nonnegative integer');
assert(dt>=1 && dt==floor(dt), 'dt positive integer');

% Times to evaluate
times = 0:dt:max_time;
T = numel(times);

% Preallocate for empirical distributions using Hamming weight grouping
% For hypercube the chain is lumpable by Hamming weight when started at 0.
% There are n+1 Hamming classes (0..n). We'll track distribution over weights.
num_states_group = n+1;
counts = zeros(num_trials,1); % placeholder for current weight of each trial

% Initialize all trials at zero vector => weight 0
weights = zeros(num_trials,1,'uint8');

% Preallocate to collect empirical probabilities per weight at each time
emp_prob = zeros(num_states_group, T);

% Function to perform one lazy step on Hamming weight:
% If current weight is k, flipping a 1->0 decreases k by 1 with prob (k/n)*(1/2)
% flipping 0->1 increases k by 1 with prob ((n-k)/n)*(1/2)
% staying otherwise (including lazy stay with prob 1/2 and flips that don't change weight)
% But because we simulate by selecting coordinate flips, we can implement per trial:
% With prob 1/2 stay. Otherwise pick coordinate uniformly and flip it:
% flipping toggles bit => weight changes by +-1 accordingly.
rng('default');

% Precompute stationary distribution over Hamming weights: binomial(n,k)/2^n
k = (0:n)';
stat = binopdf(k,n,0.5); % column vector length n+1

% Record initial empirical distribution
for t_idx = 1:T
    target_time = times(t_idx);
    steps = (t_idx==1)*0; % placeholder
    if t_idx==1
        % at time 0, already weights=0
        emp = histcounts(double(weights), -0.5:1:(n+0.5));
        emp_prob(:,t_idx) = emp(:)/num_trials;
        continue;
    end
    steps_to_do = times(t_idx) - times(t_idx-1);
    for s = 1:steps_to_do
        % lazy decision: stay with prob 1/2
        U = rand(num_trials,1);
        move_mask = U > 0.5; % those that will flip a coordinate
        m = sum(move_mask);
        if m>0
            % choose coordinate uniformly for each moving trial
            % for weight update we only need whether chosen coordinate is 1 or 0.
            % For a given trial with weight k, probability chosen coord is 1 is k/n.
            % To simulate exactly we sample from Bernoulli with prob = k/n for each moving trial.
            ks = double(weights(move_mask));
            flip_from_one = rand(m,1) < (ks./n);
            % if flip_from_one==1 then weight decreases by 1, else increases by 1
            ks(flip_from_one) = ks(flip_from_one) - 1;
            ks(~flip_from_one) = ks(~flip_from_one) + 1;
            weights(move_mask) = uint8(ks);
        end
        % others stay (either lazy or didn't flip)
    end
    emp = histcounts(double(weights), -0.5:1:(n+0.5));
    emp_prob(:,t_idx) = emp(:)/num_trials;
end

% Compute total variation distance at each time: TV = 0.5 * sum |p_t(k)-pi(k)|
tv = 0.5 * sum(abs(emp_prob - stat), 1);

% Theoretical mixing time scale: for lazy hypercube, cutoff around (n/2) log n
% relaxation time ~ n. We'll compute these heuristics for annotation
t_mix_guess = (n/2) * log(n); % heuristic continuous-time relation
t_relax = n; % order of spectral gap inverse for lazy chain is ~ 2/n -> relaxation ~ n/2; use n for scale

% Plot TV vs time on linear and log-time scaled plot to emphasize cutoff
figure('Color','w','Position',[100 100 800 420]);

subplot(1,2,1)
plot(times, tv, 'b-', 'LineWidth', 1.5)
xlabel('Time (steps)')
ylabel('Total variation distance')
title(sprintf('Hypercube n=%d, trials=%d', n, num_trials))
grid on
hold on
ymax = max(tv);
plot([t_mix_guess t_mix_guess],[0 ymax],'r--','LineWidth',1);
plot([t_relax t_relax],[0 ymax],'g--','LineWidth',1);
legend('Estimated TV','t_{mix}~(n/2)log n','t_{relax}~n','Location','northeast')
hold off

subplot(1,2,2)
% zoom near cutoff region: show around [t_mix_guess - 2*n, t_mix_guess + 2*n]
tmin = max(0, floor(t_mix_guess - 2*n));
tmax = min(max_time, ceil(t_mix_guess + 2*n));
ix = times >= tmin & times <= tmax;
plot(times(ix), tv(ix), 'b-', 'LineWidth', 1.5)
xlabel('Time (steps)')
ylabel('Total variation distance')
title('Zoom near cutoff region')
grid on
hold on
plot([t_mix_guess t_mix_guess],[0 max(tv(ix))],'r--','LineWidth',1);
plot([t_relax t_relax],[0 max(tv(ix))],'g--','LineWidth',1);
xlim([tmin tmax])
hold off

sgtitle(sprintf('Total Variation vs Time for lazy RW on %d-d Hypercube', n))



% Compare lazy vs non-lazy random walk on hypercube using same framework.
% We'll run a second set of simulations for the non-lazy chain (always flip a uniformly
% chosen coordinate at each step) and plot its TV alongside the lazy chain.
%
% Reuse same parameters: n, num_trials, times, T, stat already defined above.
% We'll simulate num_trials independent walks started at zero for non-lazy chain.

% Preallocate
weights_nl = zeros(num_trials,1,'uint8'); % non-lazy chain weights (start at 0)
emp_prob_nl = zeros(num_states_group, T);

% Simulate non-lazy chain
for t_idx = 1:T
    if t_idx==1
        emp = histcounts(double(weights_nl), -0.5:1:(n+0.5));
        emp_prob_nl(:,t_idx) = emp(:)/num_trials;
        continue;
    end
    steps_to_do = times(t_idx) - times(t_idx-1);
    for s = 1:steps_to_do
        % For non-lazy: always pick a coordinate and flip it
        % For each trial, probability chosen coord is 1 equals k/n.
        ks = double(weights_nl);
        m = num_trials;
        flip_from_one = rand(m,1) < (ks./n);
        ks(flip_from_one) = ks(flip_from_one) - 1;
        ks(~flip_from_one) = ks(~flip_from_one) + 1;
        weights_nl = uint8(ks);
    end
    emp = histcounts(double(weights_nl), -0.5:1:(n+0.5));
    emp_prob_nl(:,t_idx) = emp(:)/num_trials;
end

% Compute TV for non-lazy
tv_nl = 0.5 * sum(abs(emp_prob_nl - stat), 1);

% Prepare a combined figure similar to previous structure comparing both chains
figure('Color','w','Position',[150 150 900 460]);

% Left: full-time comparison
subplot(1,2,1)
plot(times, tv, 'b-', 'LineWidth', 1.5)
hold on
plot(times, tv_nl, 'm--', 'LineWidth', 1.5)
xlabel('Time (steps)')
ylabel('Total variation distance')
title(sprintf('Lazy vs Non-lazy on %d-d Hypercube (full)', n))
grid on
ymax = max([tv tv_nl]);
plot([t_mix_guess t_mix_guess],[0 ymax],'r:','LineWidth',1);
plot([t_relax t_relax],[0 ymax],'g:','LineWidth',1);
legend('Lazy','Non-lazy','t_{mix}~(n/2)log n','t_{relax}~n','Location','northeast')
hold off

% Right: zoom near cutoff region using same window
subplot(1,2,2)
ix = times >= tmin & times <= tmax;
plot(times(ix), tv(ix), 'b-', 'LineWidth', 1.5)
hold on
plot(times(ix), tv_nl(ix), 'm--', 'LineWidth', 1.5)
xlabel('Time (steps)')
ylabel('Total variation distance')
title('Zoom near cutoff region')
grid on
plot([t_mix_guess t_mix_guess],[0 max([tv(ix) tv_nl(ix)])],'r:','LineWidth',1);
plot([t_relax t_relax],[0 max([tv(ix) tv_nl(ix)])],'g:','LineWidth',1);
xlim([tmin tmax])
legend('Lazy','Non-lazy','Location','northeast')
hold off

sgtitle(sprintf('Compare Lazy vs Non-lazy RW on %d-d Hypercube', n))

end