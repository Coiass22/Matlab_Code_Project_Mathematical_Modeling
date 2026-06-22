%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LAZY RANDOM WALK ON THE n-CYCLE
% Mixing without cutoff
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
clc;
close all;

%% Parameters

cycle_ns = [20 50 100 200 400];
epsilon = 0.25;
num_time_points = 600;

colors = lines(length(cycle_ns));

%% Storage

t_mix_values = zeros(size(cycle_ns));
t_rel_values = zeros(size(cycle_ns));
%%
function psi = cycle_profile(alpha_values)

    K = 100;              % truncation of Fourier series
    Nu = 5000;            % integration grid
    u = linspace(0,1,Nu);

    psi = zeros(size(alpha_values));

    for a = 1:length(alpha_values)

        alpha = alpha_values(a);

        f = ones(size(u));

        for k = 1:K
            f = f + 2*exp(-alpha*pi^2*k^2).*cos(2*pi*k*u);
        end

        psi(a) = 0.5*trapz(u,abs(f - 1));

    end
end


%% Figure 1: TV versus time

figure;
hold on;

for k = 1:length(cycle_ns)

    n = cycle_ns(k);

    % Lazy random walk on cycle:
    % P(x,x) = 1/2, P(x,x+1) = 1/4, P(x,x-1) = 1/4.
    %
    % Eigenvalues:
    % lambda_j = 1/2 + 1/2 cos(2*pi*j/n)

    j = 0:n-1;
    lambda = 0.5 + 0.5*cos(2*pi*j/n);

    lambda2 = lambda(2);
    t_rel = 1/(1 - lambda2);
    t_rel_values(k) = t_rel;

    Tmax = ceil(8*t_rel);
    times = unique(round(linspace(0,Tmax,num_time_points)));

    TV = zeros(size(times));

    for i = 1:length(times)

        t = times(i);

        % Distribution at time t from state 0 using Fourier formula
        mu = real(ifft(lambda.^t));

        % Stationary distribution is uniform
        uniform = ones(1,n)/n;

        TV(i) = 0.5*sum(abs(mu - uniform));

    end

    idx = find(TV <= epsilon,1,'first');

    if ~isempty(idx)
        t_mix_values(k) = times(idx);
    else
        t_mix_values(k) = NaN;
    end

    plot(times,TV,'LineWidth',2,'Color',colors(k,:),...
         'DisplayName',sprintf('n = %d',n));

end

yline(epsilon,'k--','LineWidth',1.5,...
      'DisplayName','\epsilon = 1/4');

xlabel('Time');
ylabel('Total variation distance');
title('Lazy Random Walk on the Cycle: TV Distance');
legend('Location','northeast');
grid on;
ylim([0 1.05]);

%% Figure 2: TV versus rescaled time t/n^2

figure;
hold on;

for k = 1:length(cycle_ns)

    n = cycle_ns(k);

    j = 0:n-1;
    lambda = 0.5 + 0.5*cos(2*pi*j/n);

    lambda2 = lambda(2);
    t_rel = 1/(1 - lambda2);

    Tmax = ceil(8*t_rel);
    times = unique(round(linspace(0,Tmax,num_time_points)));

    TV = zeros(size(times));

    for i = 1:length(times)

        t = times(i);
        mu = real(ifft(lambda.^t));
        uniform = ones(1,n)/n;

        TV(i) = 0.5*sum(abs(mu - uniform));

    end

    plot(times/n^2,TV,'LineWidth',2,'Color',colors(k,:),...
         'DisplayName',sprintf('n = %d',n));
    alpha_grid = linspace(0.001,0.9,400);
Psi = cycle_profile(alpha_grid);

if k == 1
    plot(alpha_grid,Psi,'k--','LineWidth',2.5,...
         'DisplayName','Limit profile \Psi(\alpha)');
else
    plot(alpha_grid,Psi,'k--','LineWidth',2.5,...
         'HandleVisibility','off');
end


end

yline(epsilon,'k--','LineWidth',1.5,...
      'DisplayName','\epsilon = 1/4');

xlabel('Rescaled time t/n^2');
ylabel('Total variation distance');
title('Cycle Walk: Diffusive Scaling');
legend('Location','northeast');
grid on;
ylim([0 1.05]);

%% Table: comparison with the limit profile Psi(alpha)

alpha_values = [0.05 0.10 0.20 0.30 0.40];

% Compute theoretical profile
Psi_values = cycle_profile(alpha_values);

% Store numerical distances
D_values = zeros(length(alpha_values), length(cycle_ns));
Error_values = zeros(length(alpha_values), length(cycle_ns));

for a = 1:length(alpha_values)

    alpha = alpha_values(a);

    for k = 1:length(cycle_ns)

        n = cycle_ns(k);

        j = 0:n-1;
        lambda = 0.5 + 0.5*cos(2*pi*j/n);

        t = round(alpha*n^2);

        mu = real(ifft(lambda.^t));
        uniform = ones(1,n)/n;

        D_values(a,k) = 0.5*sum(abs(mu - uniform));
        Error_values(a,k) = abs(D_values(a,k) - Psi_values(a));

    end
end

%% Print LaTeX table

fprintf('\nLaTeX table: comparison with profile function\n');
fprintf('--------------------------------------------------\n');

fprintf('\\begin{table}[H]\n');
fprintf('\\centering\n');
fprintf('\\begin{tabular}{c c');

for k = 1:length(cycle_ns)
    fprintf(' c');
end

fprintf('}\n');
fprintf('\\hline\n');

fprintf('$\\alpha$ & $\\Psi(\\alpha)$');

for k = 1:length(cycle_ns)
    fprintf(' & $d_{%d}(\\alpha n^2)$', cycle_ns(k));
end

fprintf(' \\\\\n');
fprintf('\\hline\n');

for a = 1:length(alpha_values)

    fprintf('%.2f & %.4f', alpha_values(a), Psi_values(a));

    for k = 1:length(cycle_ns)
        fprintf(' & %.4f', D_values(a,k));
    end

    fprintf(' \\\\\n');
end

fprintf('\\hline\n');
fprintf('\\end{tabular}\n');
fprintf('\\caption{Comparison between the numerical total variation distance ');
fprintf('$d_n(\\alpha n^2)$ and the theoretical profile function $\\Psi(\\alpha)$ ');
fprintf('for the lazy random walk on the cycle.}\n');
fprintf('\\label{tab:cycle_profile_comparison}\n');
fprintf('\\end{table}\n');
%% Figure 3: Relaxation time and mixing time scaling

figure;

plot(cycle_ns,t_rel_values,'o-','LineWidth',2,'MarkerSize',7);
hold on;

plot(cycle_ns,t_mix_values,'s-','LineWidth',2,'MarkerSize',7);

xlabel('Cycle size n');
ylabel('Time scale');
title('Relaxation Time and Mixing Time on the Cycle');

legend('Relaxation time',...
       'Mixing time, \epsilon = 1/4',...
       'Location','northwest');

grid on;

%% Print table

fprintf('\nLazy random walk on the n-cycle\n');
fprintf('--------------------------------------------\n');
fprintf(' n        t_rel        t_mix(1/4)\n');

for k = 1:length(cycle_ns)
    fprintf('%4d   %10.2f   %10.2f\n',...
        cycle_ns(k),t_rel_values(k),t_mix_values(k));
end

figure;

ratio = t_mix_values ./ t_rel_values;

plot(cycle_ns,ratio,'o-','LineWidth',2,'MarkerSize',7);

xlabel('Cycle size n');
ylabel('t_{mix}(1/4) / t_{rel}');
title('Ratio of Mixing Time to Relaxation Time on the Cycle');

grid on;
ylim([0 max(ratio)*1.2]);