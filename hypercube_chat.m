%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% RANDOM WALK ON THE HYPERCUBE
% CUT-OFF PHENOMENON SIMULATION
%
% Lazy Ehrenfest / Hypercube random walk
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
clc;
close all;

%% PARAMETERS

n = 100;                      % Hypercube dimension
numTraj = 50000;              % Number of trajectories

% For the lazy walk:
% second eigenvalue = 1 - 1/n
% relaxation time ~ n
% mixing time ~ (1/2)n log n

mixing_time = (1/2)*n*log(n);
relaxation_time = n;

fprintf('Relaxation time  ~ %.2f\n', relaxation_time);
fprintf('Mixing time      ~ %.2f\n', mixing_time);

%% TIME GRID

Tmax = round(2*mixing_time);
times = 0:Tmax;

%% EQUILIBRIUM DISTRIBUTION

% Binomial(n,1/2), computed without requiring Statistics Toolbox

pi_eq = zeros(1,n+1);
pi_eq(1) = 2^(-n);

for k = 1:n
    pi_eq(k+1) = pi_eq(k) * (n-k+1)/k;
end

%% STORAGE

TV = zeros(size(times));

%% INITIAL CONDITION

% Start from vertex (0,0,...,0), so Hamming weight is 0

H = zeros(numTraj,1);

%% SAVE DISTRIBUTIONS FOR VISUALIZATION

snapshots = [0,...
             round(relaxation_time/2),...
             round(relaxation_time),...
             round(mixing_time-0.5*n),...
             round(mixing_time),...
             round(mixing_time+0.5*n)];

snapshots = snapshots(snapshots >= 0 & snapshots <= Tmax);

saved_distributions = zeros(length(snapshots),n+1);

%% MAIN SIMULATION LOOP

for t = 0:Tmax

    % Empirical distribution of the Hamming weight
    counts = histcounts(H,-0.5:1:(n+0.5));
    mu = counts/numTraj;

    % Total variation distance
    TV(t+1) = 0.5*sum(abs(mu - pi_eq));

    % Save selected distributions
    idx = find(snapshots == t);

    if ~isempty(idx)
        saved_distributions(idx,:) = mu;
    end

    % Update lazy chain
    if t < Tmax

        % With probability 1/2, stay put.
        % With probability 1/2, flip a uniformly chosen coordinate.

        move = rand(numTraj,1) < 0.5;

        U = rand(numTraj,1);

        increase = move & (U < (n-H)/n);
        decrease = move & ~increase;

        H(increase) = H(increase) + 1;
        H(decrease) = H(decrease) - 1;

    end
end

%% THEORETICAL CUTOFF PROFILE

c_values = (times - mixing_time)/n;

% For the lazy walk:
% TV profile approximately 2*Phi(0.5*exp(-c)) - 1

Phi = @(x) 0.5*(1 + erf(x/sqrt(2)));

TV_theory = 2*Phi(0.5*exp(-c_values)) - 1;

%% FIGURE 1: TOTAL VARIATION DISTANCE

figure;

plot(times,TV,'LineWidth',2);
hold on;

plot(times,TV_theory,'--','LineWidth',2);

xline(relaxation_time,'r--','LineWidth',2);
xline(mixing_time,'k--','LineWidth',2);

xlabel('time');
ylabel('TV distance');

title('Cutoff Phenomenon on the Lazy Hypercube Walk');

legend('Simulation',...
       'Theoretical cutoff profile',...
       'Relaxation time',...
       'Mixing time');

grid on;

%% FIGURE 2: EVOLUTION OF HAMMING WEIGHT DISTRIBUTION

figure;

for k = 1:length(snapshots)

    subplot(2,3,k);

    bar(0:n,saved_distributions(k,:));
    hold on;

    plot(0:n,pi_eq,'r','LineWidth',2);

    title(['t = ',num2str(snapshots(k))]);

    xlabel('Hamming weight');
    ylabel('Probability');

    ylim([0,max(pi_eq)*1.3]);

    grid on;
end

sgtitle('Evolution toward Equilibrium');

%% FIGURE 3: RESCALED CUTOFF WINDOW

figure;

plot((times-mixing_time)/n,TV,'LineWidth',2);
hold on;

plot((times-mixing_time)/n,TV_theory,'--','LineWidth',2);

xlabel('(t - (1/2)nlog(n))/n');
ylabel('TV distance');

title('Cutoff Window');

legend('Simulation','Theory');

grid on;

%% FIGURE 4: SPECTRAL DECAY OF FIRST MODE

lambda1 = 1 - 1/n;

spectral_decay = lambda1.^times;

figure;

semilogy(times,spectral_decay,'LineWidth',2);
hold on;

xline(relaxation_time,'r--','LineWidth',2);
xline(mixing_time,'k--','LineWidth',2);

xlabel('time');
ylabel('|\lambda_1|^t');

title('Spectral Relaxation');

legend('First eigenmode',...
       'Relaxation time',...
       'Mixing time');

grid on;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Table: cutoff profile comparison for lazy hypercube

c_table = [-1 -0.5 0 0.5 1];

F_values = erf(exp(-c_table)/(2*sqrt(2)));

Sim_values = zeros(size(c_table));
Error_values = zeros(size(c_table));
t_values = zeros(size(c_table));

for i = 1:length(c_table)

    c = c_table(i);

    t_target = round(mixing_time + c*n);
    t_values(i) = t_target;

    idx = find(times == t_target,1);

    Sim_values(i) = TV(idx);
    Error_values(i) = abs(Sim_values(i) - F_values(i));

end

fprintf('\nLaTeX table: lazy hypercube cutoff profile\n');
fprintf('--------------------------------------------------\n');

fprintf('\\begin{table}[H]\n');
fprintf('\\centering\n');
fprintf('\\begin{tabular}{c c c c c}\n');
fprintf('\\hline\n');
fprintf('$c$ & $t=\\frac12 n\\log n+cn$ & $F(c)$ & Simulation & Absolute error \\\\\n');
fprintf('\\hline\n');

for i = 1:length(c_table)
    fprintf('%.1f & %.0f & %.4f & %.4f & %.4f \\\\\n', ...
        c_table(i), t_values(i), F_values(i), Sim_values(i), Error_values(i));
end

fprintf('\\hline\n');
fprintf('\\end{tabular}\n');
fprintf('\\caption{Comparison between the theoretical cutoff profile ');
fprintf('$F(c)=\\operatorname{erf}\\!\\left(e^{-c}/(2\\sqrt{2})\\right)$ ');
fprintf('and the simulated total variation distance for the lazy random walk on the hypercube.}\n');
fprintf('\\label{tab:lazy_hypercube_profile}\n');
fprintf('\\end{table}\n');