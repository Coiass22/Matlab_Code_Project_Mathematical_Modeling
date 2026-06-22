%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% RIFFLE SHUFFLE CUTOFF FOR A 52-CARD DECK
% Gilbert-Shannon-Reeds model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
clc;
close all;

%% PARAMETERS

n = 52;              % number of cards
maxShuffles = 20;    % number of riffle shuffles to test

TV = zeros(1,maxShuffles);

%% EULERIAN NUMBERS
%
% A(n,m) = number of permutations of n cards with exactly m descents.
%
% Number of rising sequences r = descents + 1.
%
% Therefore:
% number of permutations with r rising sequences = A(n,r-1).

A = zeros(n,n);
A(1,1) = 1;

for i = 2:n
    for m = 1:i
        term1 = 0;
        term2 = 0;

        if m <= i-1
            term1 = m * A(i-1,m);
        end

        if m > 1
            term2 = (i-m+1) * A(i-1,m-1);
        end

        A(i,m) = term1 + term2;
    end
end

%% TOTAL VARIATION DISTANCE AFTER k RIFFLE SHUFFLES

for k = 1:maxShuffles

    a = 2^k;

    tv_sum = 0;

    for r = 1:n

        num_perms = A(n,r);

        if r <= a
            log_q = gammaln(n + a - r + 1) ...
                  - gammaln(n + 1) ...
                  - gammaln(a - r + 1) ...
                  - n*log(a);

            q = exp(log_q);
        else
            q = 0;
        end

        u = exp(-gammaln(n+1));

        tv_sum = tv_sum + num_perms * abs(q - u);

    end

    TV(k) = 0.5 * tv_sum;

end

%% DISPLAY TABLE

fprintf('\nDistance to stationarity for repeated riffle shuffles of %d cards\n', n);
fprintf('------------------------------------------------------------\n');
fprintf(' k        ');
fprintf('%8d',1:maxShuffles);
fprintf('\n');

fprintf(' TV       ');
fprintf('%8.3f',TV);
fprintf('\n\n');

%% PLOT

figure;

plot(1:maxShuffles,TV,'o-','LineWidth',2,'MarkerSize',7);

xlabel('Number of riffle shuffles');
ylabel('Total variation distance');

title('Cutoff for Riffle Shuffling of 52 Cards');

grid on;

ylim([0 1.05]);

xline(7,'r--','LineWidth',2);

legend('TV distance','7 shuffles','Location','northeast');

%% CUTOFF SCALING PLOT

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