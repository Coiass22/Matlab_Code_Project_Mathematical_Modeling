%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% RIFFLE SHUFFLE CUTOFF FOR A 52-CARD DECK
% Gilbert-Shannon-Reeds model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
clc;
close all;

%% Parameters

n = 52;
maxShuffles = 20;

TV = zeros(1,maxShuffles);

%% Log Eulerian numbers by rising sequences
% logA(i,r) = log(number of permutations of i cards with r rising sequences)

logA = -inf(n,n);
logA(1,1) = 0;

for i = 2:n
    for r = 1:i

        terms = [];

        if r <= i-1
            terms(end+1) = log(r) + logA(i-1,r);
        end

        if r > 1
            terms(end+1) = log(i-r+1) + logA(i-1,r-1);
        end

        logA(i,r) = logsumexp(terms);

    end
end

log_fact_n = gammaln(n+1);

%% Total variation distance

for k = 1:maxShuffles

    a = 2^k;
    tv_sum = 0;

    for r = 1:n

        % log number of permutations with r rising sequences
        log_num = logA(n,r);

        % log probability of one permutation under uniform distribution
        log_u = -log_fact_n;

        % log probability of one permutation under a-shuffle
        if r <= a
            log_q = gammaln(n+a-r+1) ...
                  - gammaln(n+1) ...
                  - gammaln(a-r+1) ...
                  - n*log(a);
        else
            log_q = -inf;
        end

        % Contribution:
        % A(n,r) * |q_r - u|
        tv_sum = tv_sum + exp(log_num) * abs(exp(log_q) - exp(log_u));

    end

    TV(k) = 0.5 * tv_sum;

end

%% Display table

fprintf('\nDistance to stationarity for repeated riffle shuffles of %d cards\n', n);
fprintf('------------------------------------------------------------\n');
fprintf(' k        ');
fprintf('%8d',1:maxShuffles);
fprintf('\n');

fprintf(' TV       ');
fprintf('%8.3f',TV);
fprintf('\n\n');

%% Plot 1: TV distance

figure;

plot(1:maxShuffles,TV,'o-','LineWidth',2,'MarkerSize',7);
hold on;

xline(7,'r--','LineWidth',2);

xlabel('Number of riffle shuffles');
ylabel('Total variation distance');
title('Cutoff for Riffle Shuffling of 52 Cards');

legend('TV distance','7 shuffles','Location','northeast');

grid on;
ylim([0 1.05]);

%% Plot 2: zoom around the cutoff

figure;

plot(1:maxShuffles,TV,'o-','LineWidth',2,'MarkerSize',7);
hold on;

xline(7,'r--','LineWidth',2);

xlabel('Number of riffle shuffles');
ylabel('Total variation distance');
title('Riffle Shuffle: Zoom Near the Cutoff');

legend('TV distance','7 shuffles','Location','northeast');

grid on;
xlim([4 10]);
ylim([0 1.05]);

%% Plot 3: scaled cutoff plot

cutoff_location = (3/2)*log2(n);

figure;

plot((1:maxShuffles)/cutoff_location,TV,'o-','LineWidth',2,'MarkerSize',7);
hold on;

xline(1,'r--','LineWidth',2);

xlabel('k / ((3/2) log_2(n))');
ylabel('Total variation distance');

title('Scaled Cutoff Plot for Riffle Shuffling');

legend('TV distance','Cutoff scale','Location','northeast');

grid on;
ylim([0 1.05]);

%% Local function

function s = logsumexp(v)
    m = max(v);
    if isinf(m)
        s = -inf;
    else
        s = m + log(sum(exp(v-m)));
    end
end