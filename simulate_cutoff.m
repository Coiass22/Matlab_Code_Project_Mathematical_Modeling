function simulate_cutoff_sim()
%SIMULATE_CUTOFF Simulate and visualize cutoff phenomenon for:
% 1) Simple random walk on a cycle (n-state)
% 2) Simple random walk on hypercube {0,1}^d
%
% The code computes total variation distance from stationary distribution
% for distributions of the chain started at a fixed state, over time,
% for several system sizes, and plots curves to illustrate cutoff.
%
% No inputs. Adjust parameters inside if desired.

rng(0);

%% Parameters
% Cycle sizes to test (choose increasing sizes)
cycle_ns = [10,20,50,100];
% Hypercube dimensions to test (increasing)
cube_ds = [5, 7, 9]; % 2^5=32, 2^9=512
% Time horizons (max steps) relative to size
max_steps_factor = 1.5; % simulate up to factor * mixing time estimate
num_time_points = 500;  % points per run (for plotting)
% For TV computations: tolerance to truncate small probabilities
tol = 1e-14;

%% Part A: Simple random walk on n-cycle
figure('Name','Cutoff: Simple Random Walk on Cycle','NumberTitle','off');
hold on;
colors = lines(length(cycle_ns));
for k=1:length(cycle_ns)
    n = cycle_ns(k);
    % Transition matrix for simple random walk on cycle (lazy optional)
    % Use lazy random walk to ensure aperiodicity (prob 1/2 stay, 1/4 move left/right)
    p_stay = 1/2;
    p_move = (1-p_stay)/2;
    e = ones(n,1);
    P = spdiags([p_move*e p_stay*e p_move*e], [-1 0 1], n, n);
    % wrap-around
    P(1,n) = p_move;
    P(n,1) = p_move;
    % stationary distribution is uniform
    pi = ones(n,1)/n;
    % start at state 1
    mu0 = zeros(n,1); mu0(1)=1;
    % theoretical mixing time scale for cycle ~ (n^2)/(2*pi^2) for continuous,
    % but for lazy discrete chain spectral gap ~ 1 - cos(2*pi/n) ~ (2*pi^2)/n^2
    gap = 1 - max(eig(full(P - (1/n)*ones(n)))); %#ok<SING>
    % fallback estimate: relaxation time ~ 1/gap
    if gap<=0 || isnan(gap)
        gap = 2*(pi^2)/n^2; % approximate
    end
    tret = 1/gap;
    % simulate up to max_steps
    Tmax = ceil(max_steps_factor * tret);
    times = round(linspace(0,Tmax,num_time_points));
    % compute distribution at each time by multiplying (use vector)
    mu = mu0;
    tv = zeros(size(times));
    tprev = 0;
    for ti=1:length(times)
        t = times(ti);
        if t==tprev
            % nothing
        else
            mu = (mu' * (P^(t - tprev)))'; % power by repeated squaring via ^ for sparse ok
            tprev = t;
        end
        tv(ti) = 0.5 * sum(abs(mu - pi));
    end
    plot(times, tv, '-','Color',colors(k,:),'LineWidth',1.5,'DisplayName',sprintf('n=%d',n));
end
xlabel('Time (steps)');
ylabel('Total variation distance');
title('Simple Random Walk on Cycle: TV vs Time');
legend('Location','northeast');
ylim([-0.02 1.02]);
grid on;
hold off;
% Explanation overlay for Part A figure: annotate meaning of n and d (for later reference)
% Here we display a small textbox explaining 'n' (cycle size) and 'd' (hypercube dimension).
% Create a textbox on the current figure (cycle plot) describing parameters.
ax = gca;
txt = {sprintf('Cycle sizes tested: %s', mat2str(cycle_ns)), ...
       'In this script: "n" is the number of vertices in the cycle.', ...
       '"d" (used below) is the hypercube dimension: the hypercube has 2^d vertices.', ...
       'TV = total variation distance between chain distribution and stationary (uniform).'};
% Place textbox in the upper-left inside the axes
annotation('textbox',[0.15,0.65,0.25,0.25],'String',txt,'FitBoxToText','on', ...
    'BackgroundColor','white','EdgeColor','black','Interpreter','none');

% Improve visualization of the cycle plot: add vertical lines at estimated mixing times
for k=1:length(cycle_ns)
    n = cycle_ns(k);
    gap = 1 - max(eig(full(spdiags([(1/4)*ones(n,1) (1/2)*ones(n,1) (1/4)*ones(n,1)],[-1 0 1],n,n) - (1/n)*ones(n)))); %#ok<SING>
    if gap<=0 || isnan(gap); gap = 2*(pi^2)/n^2; end
    tret = 1/gap;
    xline(tret,'--','Color',colors(k,:),'LineWidth',1,'HandleVisibility','off');
    % label the mixing-time line
    text(tret,0.95 - 0.12*(k-1),sprintf('t_{rel}~%.1f (n=%d)',tret,n),...
        'Color',colors(k,:),'FontSize',8,'HorizontalAlignment','left');
end

% Improve axes appearance
set(ax,'FontSize',10);
box on;

% For the user's question: set up a dedicated improved figure for explanation of d
fig2 = figure('Name','Meaning of d and Hypercube Visualization','NumberTitle','off','Position',[100 100 700 400]);
% Left: textual explanation
uicontrol('Style','text','Units','normalized','Position',[0.02 0.1 0.45 0.8], ...
    'String',{'Meaning of d:','- d is the dimension of the hypercube.', ...
    '- The hypercube has 2^d vertices (binary strings of length d).', ...
    '- Each step of the simple random walk flips one uniformly random bit (coordinate).', ...
    '- For large d the chain mixes around time ~ (d/2) log d (cutoff window).'}, ...
    'HorizontalAlignment','left','FontSize',11);

% Right: visualize hypercubes for small d values (graph of connectivity) to build intuition
ax2 = axes('Units','normalized','Position',[0.52 0.05 0.46 0.9]);
small_ds = [1 2 3 4];
cols = lines(length(small_ds));
hold(ax2,'on');
title(ax2,'Hypercube graphs for small d (vertices colored by Hamming weight)');
axis(ax2,'off');
for idx=1:length(small_ds)
    d0 = small_ds(idx);
    N0 = 2^d0;
    % compute 2D layout via binary-to-coordinates: use Hamming weight and binary value to spread
    coords = zeros(N0,2);
    for v=0:N0-1
        b = bitget(v,1:d0);
        coords(v+1,1) = sum(b); % x = hamming weight
        coords(v+1,2) = v;      % y = value to separate
    end
    % normalize and shift for display
    coords(:,2) = coords(:,2) / max(1, max(coords(:,2)));
    xpos = coords(:,1) + 0.6*(idx-1);
    ypos = coords(:,2);
    scatter(ax2,xpos,ypos,36,cols(idx,:),'filled','DisplayName',sprintf('d=%d',d0));
    % draw edges (neighbors)
    for v=0:N0-1
        for bit=0:d0-1
            u = bitxor(v, bitshift(1,bit));
            plot(ax2,[xpos(v+1) xpos(u+1)],[ypos(v+1) ypos(u+1)],'-','Color',cols(idx,:)*0.6,'LineWidth',0.5,'HandleVisibility','off');
        end
    end
end
legend(ax2,'Location','eastoutside');
hold(ax2,'off');

% Brief note printed to command window to answer the user's question directly
fprintf(['Explanation: d is the hypercube dimension. The hypercube has 2^d vertices (binary strings of length d).\n' ...
         'Each step of the random walk flips one randomly chosen bit, moving to a neighbor (Hamming distance 1).\n' ...
         'The provided visualization shows TV vs time for cycle sizes; vertical lines mark relaxation-time estimates.\n' ...
         'A second figure illustrates small hypercubes to help intuition.\n']);

% Adjust global plotting parameters to zoom into shorter time scales and improve clarity
max_steps_factor = 3;      % reduce overall time horizon factor for finer inspection
num_time_points = 200;     % number of sampled time points for TV curves
% For cycle plots (earlier figure) we may have used large Tmax; here shrink displayed x-limits
if exist('ax','var') && isvalid(ax)
    xl = get(ax,'XLim');
    % reduce to focus on early times (e.g., first 1.5 * relaxation time if present)
    if exist('tret','var') && isfinite(tret)
        newx = min(xl(2), 1.5 * tret);
        set(ax,'XLim',[0 newx]);
    end
end

% Add an inset showing zoom near mixing/relaxation time for each cycle plot (if ax exists)
if exist('ax','var') && isvalid(ax)
    insetPos = [0.62 0.6 0.33 0.33];
    axInset = axes('Position',insetPos);
    hold(axInset,'on');
    title(axInset,'Zoom near t_{rel}');
    ylabel(axInset,'TV'); xlabel(axInset,'t');
    % Replot the curves in the inset by sampling early times only (if data available in workspace)
    % We assume variables 'times_all' and 'tv_all' may exist as cell arrays from previous plotting.
    if exist('times_all','var') && exist('tv_all','var') && iscell(times_all)
        for k=1:min(length(times_all),size(colors,1))
            tvec = times_all{k};
            tvvec = tv_all{k};
            % focus around t_rel if known; else first 1.5*mean(tvec)
            if exist('tret','var') && ~isempty(tret)
                mask = (tvec >= max(0,0.2*tret)) & (tvec <= 1.5*tret);
            else
                mask = tvec <= 1.5*mean(tvec);
            end
            plot(axInset,tvec(mask),tvvec(mask),'-','Color',colors(k,:));
        end
    end
    box(axInset,'on');
    hold(axInset,'off');
end

% Print a short explanatory answer about smoothness and relaxation-time scaling
fprintf(['Answer: On the cycle the TV curve is not perfectly smooth across the mixing time for finite n; ',...
    'it typically decays smoothly but may exhibit finite-size oscillations. The relaxation time t_{rel}=1/(1-\\lambda_2) ',...
    'scales like ~ n^2 for the simple random walk on the n-cycle (diffusive behavior). For the hypercube, t_{mix} has different scaling (~(d/2) log d).\n']);

% Improve upcoming hypercube plot defaults: tighter x-axis sampling and grid for visualizing cutoff
set(groot,'DefaultLineLineWidth',1.2);
set(groot,'DefaultAxesGridLineStyle','--');
set(groot,'DefaultAxesXGrid','on','DefaultAxesYGrid','on');

% Ensure variables required later exist with sensible defaults if not set above
if ~exist('cube_ds','var') || isempty(cube_ds)
    cube_ds = [4 6 8 10]; % reasonable defaults
end
if ~exist('colors','var') || isempty(colors)
    colors = lines(length(cube_ds));
end
if ~exist('max_steps_factor','var') || isempty(max_steps_factor)
    max_steps_factor = 3;
end
if ~exist('num_time_points','var') || isempty(num_time_points)
    num_time_points = 200;
end
% Provide an on-figure textual summary comparing relaxation-time scaling and mixing-time cutoff
% for the simple random walk on the n-cycle, so the plots carry a short explanatory note.
% We compute and display the relaxation time t_rel and the (heuristic) mixing time t_mix
% and state the expected cutoff behavior.
if ~exist('ax','var') || ~isvalid(ax)
    ax = gca;
end
% Determine n if available from workspace (common variable names: nCycle, n, N)
n_candidates = {'n','nCycle','N'};
n_val = [];
for ii=1:length(n_candidates)
    if exist(n_candidates{ii},'var') && ~isempty(evalin('caller',n_candidates{ii}))
        try
            tmp = evalin('caller',n_candidates{ii});
            if isscalar(tmp) && tmp>2
                n_val = double(tmp); break;
            end
        catch
        end
    end
end
% fallback: try to infer from plotted data (if cycle was plotted as length-n vectors)
if isempty(n_val)
    % look for a variable 'cycle_transition_size' in workspace as last resort
    if exist('cycle_transition_size','var') && isscalar(cycle_transition_size)
        n_val = double(cycle_transition_size);
    end
end

% If still unknown, set a representative default
if isempty(n_val)
    n_val = 100; % representative cycle length for annotation purposes
end

% Relaxation time for simple random walk on n-cycle:
% eigenvalues: lambda_k = cos(2*pi*k/n), second largest in magnitude ~ 1 - (2*pi^2)/n^2 for large n
% hence t_rel = 1/(1-lambda_2) ~ n^2/(2*pi^2) ~ O(n^2)
lambda2_approx = 1 - (2*(pi^2))/(n_val^2);
t_rel_approx = 1/(1 - lambda2_approx);

% More direct asymptotic commonly cited: t_rel ~ n^2/(2*pi^2)
t_rel_asym = n_val^2/(2*pi^2);

% Mixing time (total variation) for random walk on n-cycle is diffusive:
% t_mix (for TV to epsilon) scales like (n^2/(2*pi^2)) * log(1/epsilon) — no sharp cutoff in the same
% multiplicative sense as some chains, but there is a diffusive timescale. More precisely,
% the separation/mixing window is of order n^2 as well; cutoff is not a narrow O(1) window.
epsilon = 0.01;
t_mix_eps = t_rel_asym * log(1/epsilon);

% Construct summary string
summaryStr = {
    sprintf('Cycle length n = %d (used for estimates).',n_val), ...
    sprintf('Relaxation time t_{rel} ~ n^2/(2\\pi^2) ≈ %.1f (asymptotic).', t_rel_asym), ...
    sprintf('Spectral approx t_{rel} ≈ %.1f (from lambda_2 approx).', t_rel_approx), ...
    sprintf('Mixing time t_{mix}(\\epsilon=%.2f) ~ t_{rel} * log(1/\\epsilon) ≈ %.1f.', epsilon, t_mix_eps), ...
    'Interpretation: both relaxation and mixing occur on diffusive O(n^2) timescales.', ...
    'There is no extremely sharp O(1)-width cutoff for the simple random walk on the cycle;', ...
    'the transition to stationarity spreads over an O(n^2) window (diffusive smoothing).'
    };

% Place annotation on current axes (top-right corner)
xlims = get(ax,'XLim'); ylims = get(ax,'YLim');
xpos = xlims(1) + 0.62*(xlims(2)-xlims(1));
ypos = ylims(1) + 0.95*(ylims(2)-ylims(1));
txt = sprintf('%s\n',summaryStr{:});
tbox = text(ax, xpos, ypos, txt, 'VerticalAlignment','top', 'FontSize',9, 'BackgroundColor','w', 'EdgeColor',[.6 .6 .6], 'Interpreter','tex');
% Also print the concise answer to console for clarity
fprintf('Estimated scalings for simple random walk on n-cycle (n=%d): t_rel ~ n^2/(2π^2) ≈ %.2f; t_mix(ε) ~ t_rel * log(1/ε).\n', n_val, t_rel_asym);
%% Part B: Random walk on hypercube
figure('Name','Cutoff: Random Walk on Hypercube','NumberTitle','off');
hold on;
colors = lines(length(cube_ds));
for k=1:length(cube_ds)
    d = cube_ds(k);
    N = 2^d;
    % Transition: at each step flip a uniformly random coordinate (simple random walk)
    % So from a vertex, probability 1/d to move to each neighbor (Hamming dist 1)
    % and no self-loop.
    % Stationary is uniform.
    % Represent states implicitly using Hamming weight distribution by symmetry:
    % If start at all-zeros, distribution at time t over Hamming weights can be derived.
    % But for simplicity and small d (<=12), build full chain.
    if N > 2000
        % For larger N, use aggregated chain by Hamming weight (size d+1)
        % Transition between weights: from weight k, flipping a 1 -> k-1 (prob k/d),
        % flipping a 0 -> k+1 (prob (d-k)/d).
        levels = 0:d;
        Q = sparse(d+1,d+1);
        for s=0:d
            if s>0
                Q(s+1,s) = s/d; % to s-1
            end
            if s<d
                Q(s+1,s+2) = (d-s)/d; % to s+1
            end
        end
        % start at weight 0
        mu0 = zeros(d+1,1); mu0(1)=1;
        pi = ones(d+1,1)/ (d+1); % NOT uniform over weights; stationary over vertices is uniform,
        % so stationary distribution over weights is binomial(d,1/2)
        pi = binopdf(0:d,d,0.5)';
        % times
        % mixing time for hypercube ~ (d/2) * log d (in discrete?) cutoff around (d/2) log d
        tret = (d/2)*log(d);
        Tmax = ceil(max_steps_factor * max(10,tret));
        times = round(linspace(0,Tmax,num_time_points));
        mu = mu0;
        tv = zeros(size(times));
        tprev = 0;
        for ti=1:length(times)
            t = times(ti);
            if t==tprev
                % nothing
            else
                % power Q by t-tprev (small matrix)
                mu = (mu' * (Q^(t - tprev)))';
                tprev = t;
            end
            % total variation distance between vertex distributions:
            % need to expand weight distribution to vertex probabilities: each weight k corresponds
            % to binomial(d,k) vertices, so vertex prob for each vertex with weight k is mu(k)/C(d,k)
            % But TV between uniform-on-vertices stationary and current can be computed via:
            % TV = 0.5 * sum_{k} | mu_k - pi_k |  (because pi_k already aggregated over vertices)
            tv(ti) = 0.5 * sum(abs(mu - pi));
        end
    else
        % Build full chain of size N
        % Enumerate vertices as 0:(2^d-1) binary representations
        verts = (0:N-1);
        % Precompute neighbors via bit flips
        P = sparse(N,N);
        for i=0:N-1
            for bit=0:d-1
                j = bitxor(i, bitshift(1,bit));
                P(i+1, j+1) = 1/d;
            end
        end
        pi = ones(N,1)/N;
        mu0 = zeros(N,1); mu0(1)=1; % all-zeros is index 1
        tret = (d/2)*log(d); % heuristic
        Tmax = ceil(max_steps_factor * max(10,tret));
        times = round(linspace(0,Tmax,num_time_points));
        mu = mu0;
        tv = zeros(size(times));
        tprev = 0;
        for ti=1:length(times)
            t = times(ti);
            if t==tprev
            else
                mu = (mu' * (P^(t - tprev)))';
                tprev = t;
            end
            tv(ti) = 0.5 * sum(abs(mu - pi));
        end
    end
    plot(times, tv, '-','Color',colors(k,:),'LineWidth',1.5,'DisplayName',sprintf('d=%d',d));
end
xlabel('Time (steps)');
ylabel('Total variation distance');
title('Simple Random Walk on Hypercube: TV vs Time');
legend('Location','northeast');
ylim([-0.02 1.02]);
grid on;
hold off;
% Additional plot: show hypercube TV curves on scaled time t / mixing_time_estimate
figure;
hold on;
colors2 = lines(length(cube_ds));

for idx=1:length(cube_ds)
    d = cube_ds(idx);
    N = 2^d;
    % Recompute or reuse mixing time estimate used earlier (tret)
    tret = (d/2)*log(max(d,2)); % same heuristic as above
    % Retrieve times and tv from previous loop if available in workspace:
    % expect variables times and tv were last set for final d; attempt to recompute
    % if not available or mismatched size.
    % Try to reconstruct tv vs times for this d using same logic as above but only
    % for the times vector scaled to relative grid.
    Tmax = ceil(max_steps_factor * max(10,tret));
    times_local = round(linspace(0,Tmax,num_time_points));
    if N <= max_full_chain_size
        % Build full chain
        P = sparse(N,N);
        for i=0:N-1
            for bit=0:d-1
                j = bitxor(i, bitshift(1,bit));
                P(i+1, j+1) = 1/d;
            end
        end
        pi_local = ones(N,1)/N;
        mu = zeros(N,1); mu(1)=1;
        tprev = 0;
        tv_local = zeros(size(times_local));
        for ti=1:length(times_local)
            t = times_local(ti);
            if t~=tprev
                mu = (mu' * (P^(t - tprev)))';
                tprev = t;
            end
            tv_local(ti) = 0.5 * sum(abs(mu - pi_local));
        end
    else
        % Aggregated by Hamming weight
        levels = 0:d;
        Q = sparse(d+1,d+1);
        for s=0:d
            if s>0
                Q(s+1,s) = s/d;
            end
            if s<d
                Q(s+1,s+2) = (d-s)/d;
            end
        end
        mu = zeros(d+1,1); mu(1)=1;
        pi_local = binopdf(0:d,d,0.5)';
        tprev = 0;
        tv_local = zeros(size(times_local));
        for ti=1:length(times_local)
            t = times_local(ti);
            if t~=tprev
                mu = (mu' * (Q^(t - tprev)))';
                tprev = t;
            end
            tv_local(ti) = 0.5 * sum(abs(mu - pi_local));
        end
    end
    % Plot against scaled time
    plot(times_local / max(1,tret), tv_local, '-','Color',colors2(idx,:),'LineWidth',1.5,'DisplayName',sprintf('d=%d',d));
end
xlabel('Scaled time t / estimated mixing time');
ylabel('Total variation distance');
title('Hypercube: TV vs Scaled Time (t / (d/2 log d))');
legend('Location','northeast');
ylim([-0.02 1.02]);
grid on;
hold off;
end
% The following adds explanatory text and simple diagnostics as comments printed to the
% MATLAB command window to help the user understand the simulations and troubleshoot
% the plotted random-walk TV curves. This is not a GUI; it prints concise explanations,
% points to check for the "weird" graphics, and suggests small adjustments.

fprintf('\nExplanation of the simulation and guidance:\n\n');

fprintf('1) What is being simulated:\n');
fprintf('   - Part A: lazy simple random walk on an n-cycle. Laziness (stay probability 1/2)\n');
fprintf('     removes periodicity so TV distance decays smoothly to 0. The stationary\n');
fprintf('     distribution is uniform, so TV measures distance from uniform.\n');
fprintf('   - Part B: simple random walk on the d-dimensional hypercube. For small d we\n');
fprintf('     build the full chain; for larger d we aggregate by Hamming weight to reduce\n');
fprintf('     state space to d+1 levels (exact by symmetry when starting at all-zeros).\n\n');

fprintf('2) What "cutoff" means here:\n');
fprintf('   - Cutoff refers to a sharp transition in TV distance from near 1 to near 0\n');
fprintf('     occurring over a window much shorter than the mixing time. To detect it,\n');
fprintf('     compare TV curves for increasing n (or d) on the same time scale. A cutoff\n');
fprintf('     appears as curves aligning then dropping abruptly at larger sizes.\n\n');

fprintf('3) Heuristic mixing time estimates used:\n');
fprintf('   - Cycle: spectral-gap-based relaxation time ~ 1/gap ~ O(n^2). We used gap\n');
fprintf('     computed from P (fallback analytic approx if numeric fails).\n');
fprintf('   - Hypercube: typical cutoff scale ~ (d/2)*log d; we used this as a guide.\n\n');

fprintf('4) Why the RW plot might look weird and how to fix it:\n');
fprintf('   - Sparse matrix powers P^t can be ill-behaved for large t if P is large; for\n');
fprintf('     very large t numerical round-off can accumulate. Use smaller Tmax or fewer\n');
fprintf('     time points to inspect the transition region.\n');
fprintf('   - For the hypercube we aggregate by Hamming weight when 2^d is large; ensure\n');
fprintf('     that you interpret the aggregated TV (over weights) correctly: we compared\n');
fprintf('     the aggregated mu to the aggregated stationary pi (binomial), which yields\n');
fprintf('     the correct vertex-TV because each weight class has symmetric vertices.\n');
fprintf('   - If your TV curves never approach 1 initially, check the starting state and\n');
fprintf('     the time scale: starting at a single vertex gives maximal TV ~ 1 at t=0.\n\n');

fprintf('5) Suggestions to better visualize and test for cutoff:\n');
fprintf('   - Plot scaled time: t / mixing_time_estimate on the x-axis so curves for\n');
fprintf('     different sizes align if cutoff exists.\n');
fprintf('   - Plot the TV at times t = floor(c * mixing_time) for several c values\n');
fprintf('     across sizes to see the transition window width.\n');
fprintf('   - Increase max_steps_factor above 1.5 if the transition appears beyond this.\n\n');

fprintf('6) Quick diagnostics printed below for the last run of each loop (summary):\n');

% Recompute and print brief summaries for the last cycle and last hypercube run
% (use variables left in workspace from loops: cycle_ns, cube_ds). Handle if absent.

try
    % Last cycle summary
    n = cycle_ns(end);
    p_stay = 1/2; p_move = (1-p_stay)/2;
    e = ones(n,1);
    Pcyc = spdiags([p_move*e p_stay*e p_move*e], [-1 0 1], n, n);
    Pcyc(1,n) = p_move; Pcyc(n,1) = p_move;
    gap = 1 - max(eig(full(Pcyc - (1/n)*ones(n)))); %#ok<SING>
    if gap<=0 || isnan(gap), gap = 2*(pi^2)/n^2; end
    tret = 1/gap;
    fprintf('  - Cycle n=%d: estimated relaxation time ~ %.2g steps. Consider plotting t/t_relax.\n', n, tret);
catch
    fprintf('  - Cycle summary: variables not available in workspace.\n');
end

try
    d = cube_ds(end);
    N = 2^d;
    tret = (d/2)*log(d);
    fprintf('  - Hypercube d=%d (N=%d): heuristic mixing time ~ %.2g steps.\n', d, N, tret);
    if N > 2000
        fprintf('    Aggregated by Hamming weight (size d+1 = %d). This is exact for\n    starting at all-zeros and comparing aggregated TV.\n', d+1);
    else
        fprintf('    Full chain used (size N = %d). Be mindful of memory/time when d grows.\n', N);
    end
catch
    fprintf('  - Hypercube summary: variables not available in workspace.\n');
end

