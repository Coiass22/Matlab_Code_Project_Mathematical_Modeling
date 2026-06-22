%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% NON-LAZY RANDOM WALK ON THE HYPERCUBE
% CUT-OFF PHENOMENON SIMULATION WITH PARITY EFFECT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
clc;
close all;

%% PARAMETERS

n = 100;
numTraj = 50000;

mixing_time = (1/4)*n*log(n);
relaxation_time = n/2;

fprintf('Relaxation time  ~ %.2f\n', relaxation_time);
fprintf('Mixing time      ~ %.2f\n', mixing_time);

%% TIME GRID

Tmax = round(2*mixing_time);
times = 0:Tmax;

%% EQUILIBRIUM DISTRIBUTION

pi_eq = zeros(1,n+1);
pi_eq(1) = 2^(-n);

for k = 1:n
    pi_eq(k+1) = pi_eq(k) * (n-k+1)/k;
end

%% STORAGE

TV_full = zeros(size(times));
TV_parity = zeros(size(times));

%% INITIAL CONDITION

H = zeros(numTraj,1);

%% SNAPSHOTS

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

    counts = histcounts(H,-0.5:1:(n+0.5));
    mu = counts/numTraj;

    % TV distance to full stationary distribution
    TV_full(t+1) = 0.5*sum(abs(mu - pi_eq));

    % Parity-conditioned stationary distribution
    pi_parity = zeros(size(pi_eq));

    if mod(t,2) == 0
        parity_indices = 1:2:n+1;      % Hamming weights 0,2,4,...
    else
        parity_indices = 2:2:n+1;      % Hamming weights 1,3,5,...
    end

    pi_parity(parity_indices) = 2*pi_eq(parity_indices);

    % TV distance to parity-conditioned equilibrium
    TV_parity(t+1) = 0.5*sum(abs(mu - pi_parity));

    % Save selected distributions
    idx = find(snapshots == t);

    if ~isempty(idx)
        saved_distributions(idx,:) = mu;
    end

    % Non-lazy update: always flip one coordinate
    if t < Tmax

        U = rand(numTraj,1);

        increase = U < (n-H)/n;
        decrease = ~increase;

        H(increase) = H(increase) + 1;
        H(decrease) = H(decrease) - 1;

    end
end

%% THEORETICAL CUTOFF PROFILE

c_values = (times - mixing_time)/n;

Phi = @(x) 0.5*(1 + erf(x/sqrt(2)));

TV_theory = 2*Phi(0.5*exp(-2*c_values)) - 1;

%% FIGURE 1: TOTAL VARIATION DISTANCE

figure;

plot(times,TV_full,'LineWidth',2);
hold on;

plot(times,TV_parity,'LineWidth',2);
plot(times,TV_theory,'--','LineWidth',2);

xline(relaxation_time,'r--','LineWidth',2);
xline(mixing_time,'k--','LineWidth',2);

xlabel('time');
ylabel('TV distance');

title('Non-Lazy Hypercube Walk: Periodicity and Cutoff');

legend('TV to full equilibrium',...
       'TV to parity-conditioned equilibrium',...
       'Theoretical cutoff profile',...
       'Relaxation time',...
       'Mixing time');

grid on;

%% FIGURE 2: EVOLUTION OF HAMMING WEIGHT DISTRIBUTION

figure;

for k = 1:length(snapshots)

    t = snapshots(k);

    subplot(2,3,k);

    bar(0:n,saved_distributions(k,:));
    hold on;

    plot(0:n,pi_eq,'r','LineWidth',2);

    pi_parity_snapshot = zeros(size(pi_eq));

    if mod(t,2) == 0
        parity_indices = 1:2:n+1;
    else
        parity_indices = 2:2:n+1;
    end

    pi_parity_snapshot(parity_indices) = 2*pi_eq(parity_indices);

    plot(0:n,pi_parity_snapshot,'k--','LineWidth',2);

    title(['t = ',num2str(t)]);

    xlabel('Hamming weight');
    ylabel('Probability');

    ylim([0,max(pi_parity_snapshot)*1.3]);

    legend('Simulation',...
           'Full equilibrium',...
           'Parity equilibrium');

    grid on;
end

sgtitle('Evolution toward Parity-Conditioned Equilibrium');

%% FIGURE 3: RESCALED CUTOFF WINDOW

figure;

plot((times-mixing_time)/n,TV_full,'LineWidth',2);
hold on;

plot((times-mixing_time)/n,TV_parity,'LineWidth',2);
plot((times-mixing_time)/n,TV_theory,'--','LineWidth',2);

xlabel('(t - (1/4)nlog(n))/n');
ylabel('TV distance');

title('Cutoff Window for the Non-Lazy Walk');

legend('TV to full equilibrium',...
       'TV to parity equilibrium',...
       'Theory');

grid on;

%% FIGURE 4: SPECTRAL DECAY

lambda1 = 1 - 2/n;

spectral_decay = abs(lambda1).^times;

figure;

semilogy(times,spectral_decay,'LineWidth',2);
hold on;

xline(relaxation_time,'r--','LineWidth',2);
xline(mixing_time,'k--','LineWidth',2);

xlabel('time');
ylabel('|\lambda_1|^t');

title('Spectral Relaxation: Non-Lazy Walk');

legend('First eigenmode',...
       'Relaxation time',...
       'Mixing time');

grid on;

%% Table: cutoff profile comparison for non-lazy hypercube

rng(1);
c_table = [-1 -0.5 0 0.5 1];

F_values = erf(exp(-2*c_table)/(2*sqrt(2)));

Sim_values = zeros(size(c_table));
Error_values = zeros(size(c_table));
t_values = zeros(size(c_table));

for i = 1:length(c_table)

    c = c_table(i);

    % time corresponding to cutoff window
    t_target = round(mixing_time + c*n);
    t_values(i) = t_target;

    % find this time in the vector times
    idx = find(times == t_target,1);

    % simulated value = parity-corrected TV distance
    Sim_values(i) = TV_parity(idx);

    % absolute error
    Error_values(i) = abs(Sim_values(i) - F_values(i));

end

%% Print LaTeX table

fprintf('\nLaTeX table: non-lazy hypercube cutoff profile\n');
fprintf('--------------------------------------------------\n');

fprintf('\\begin{table}[H]\n');
fprintf('\\centering\n');
fprintf('\\begin{tabular}{c c c c c}\n');
fprintf('\\hline\n');
fprintf('$c$ & $t=\\frac14 n\\log n+cn$ & $F(c)$ & Simulation & Absolute error \\\\\n');
fprintf('\\hline\n');

for i = 1:length(c_table)
    fprintf('%.1f & %.0f & %.4f & %.4f & %.4f \\\\\n', ...
        c_table(i), t_values(i), F_values(i), Sim_values(i), Error_values(i));
end

fprintf('\\hline\n');
fprintf('\\end{tabular}\n');
fprintf('\\caption{Comparison between the theoretical cutoff profile ');
fprintf('$F(c)=\\operatorname{erf}\\!\\left(e^{-2c}/(2\\sqrt{2})\\right)$ ');
fprintf('and the simulated parity-corrected total variation distance for the ');
fprintf('non-lazy random walk on the hypercube.}\n');
fprintf('\\label{tab:nonlazy_hypercube_profile}\n');
fprintf('\\end{table}\n');