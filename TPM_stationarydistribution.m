square1 = [0 0.5 0 0.5; 0.5 0 0.5 0;0 0.5 0 0.5;0.5 0 0.5 0];
square2 = [0.5 0.25 0 0.25; 0.25 0.5 0.25 0;0 0.25 0.5 0.25;0.25 0 0.25 0.5];
cube1 = [0 (1/3) (1/3) 0 (1/3) 0 0 0; 
         (1/3) 0 0 (1/3) 0 (1/3) 0 0;
         (1/3) 0 0 (1/3) 0 0 0 (1/3)
         0 (1/3) (1/3) 0 0 0 (1/3) 0
         (1/3) 0 0 0 0 (1/3) 0 (1/3)
         0 (1/3) 0 0 (1/3) 0 (1/3) 0
         0 0 0 (1/3) 0 (1/3) 0 (1/3)
         0 0 (1/3) 0 (1/3) 0 (1/3) 0];
cube2 = [0.5 (1/6) (1/6) 0 (1/6) 0 0 0; 
         (1/6) 0.5 0 (1/6) 0 (1/6) 0 0;
         (1/6) 0 0.5 (1/6) 0 0 0 (1/6)
         0 (1/6) (1/6) 0.5 0 0 (1/6) 0
         (1/6) 0 0 0 0.5 (1/6) 0 (1/6)
         0 (1/6) 0 0 (1/6) 0.5 (1/6) 0
         0 0 0 (1/6) 0 (1/6) 0.5 (1/6)
         0 0 (1/6) 0 (1/6) 0 (1/6) 0.5];



mc_square1 = dtmc(square1);
mc_square2 = dtmc(square2);
mc_cube1 = dtmc(cube1);
mc_cube2 = dtmc(cube2);

% test_tpms.m
% Example TPMs (add your own matrices to P_cells)
P1 = [0 0.5 0 0.5; 0.5 0 0.5 0;0 0.5 0 0.5;0.5 0 0.5 0];
P2 = [0.5 0.25 0 0.25; 0.25 0.5 0.25 0;0 0.25 0.5 0.25;0.25 0 0.25 0.5];
P3 = [0 (1/3) (1/3) 0 (1/3) 0 0 0; 
         (1/3) 0 0 (1/3) 0 (1/3) 0 0;
         (1/3) 0 0 (1/3) 0 0 0 (1/3)
         0 (1/3) (1/3) 0 0 0 (1/3) 0
         (1/3) 0 0 0 0 (1/3) 0 (1/3)
         0 (1/3) 0 0 (1/3) 0 (1/3) 0
         0 0 0 (1/3) 0 (1/3) 0 (1/3)
         0 0 (1/3) 0 (1/3) 0 (1/3) 0];
P4 = [0.5 (1/6) (1/6) 0 (1/6) 0 0 0; 
         (1/6) 0.5 0 (1/6) 0 (1/6) 0 0;
         (1/6) 0 0.5 (1/6) 0 0 0 (1/6)
         0 (1/6) (1/6) 0.5 0 0 (1/6) 0
         (1/6) 0 0 0 0.5 (1/6) 0 (1/6)
         0 (1/6) 0 0 (1/6) 0.5 (1/6) 0
         0 0 0 (1/6) 0 (1/6) 0.5 (1/6)
         0 0 (1/6) 0 (1/6) 0 (1/6) 0.5];

P_cells = {P1, P2, P3,P4};
function [pi_list, norms_info] = tpms_stationary_and_norms(P_cells)
%TPMS_STATIONARY_AND_NORMS Compute stationary distributions and operator norms
%   [pi_list, norms_info] = tpms_stationary_and_norms(P_cells)
%
% Inputs:
%   P_cells - cell array of square transition matrices (row-stochastic or not)
%
% Outputs:
%   pi_list   - cell array of stationary distributions (row vectors). For
%               reducible/non-ergodic chains the output is a convex
%               combination of invariant distributions returned as NaN for
%               non-unique cases and a set of invariant pmfs in a cell
%               when multiple invariant measures exist (see below).
%   norms_info - struct array with fields:
%        .P        - the input matrix (copied)
%        .is_stochastic - true if rows sum to 1 (within tol)
%        .is_nonneg - true if all entries >= -tol
%        .stationary_type - 'unique','multiple','none','invalid'
%        .stationary  - stationary distribution (row vector) if unique,
%                       or cell array of extreme invariant pmfs if multiple,
%                       or [] if none/invalid
%        .one_norm  - induced 1-norm of (P - Pi) where Pi = 1'*pi (projection)
%        .two_norm  - spectral norm (2-norm) of (P - Pi)
%        .eps_bound_1 - bound epsilon > ||P-Pi||_1
%        .eps_bound_2 - bound epsilon > ||P-Pi||_2
%
% Notes:
% - This function accepts transition matrices P that may be reducible or
%   periodic. For stochastic matrices that are not irreducible/aperiodic,
%   the stationary distribution may not be unique. We compute all
%   invariant probability vectors spanning the left nullspace of (I-P').
% - For invalid matrices (rows not summing to 1 or negative entries beyond
%   tolerance) the function flags as 'invalid' and returns empty stationary.
%
% Implementation details:
% - Stationary distributions pi satisfy pi = pi * P  <=> (I - P') * pi' = 0.
% - We compute the left nullspace of (I - P') using SVD and extract a basis
%   for invariants. Nonnegative normalized combinations of basis vectors
%   that sum to 1 give invariant probability measures.
% - If the nullspace dimension is 1 and a nonnegative solution exists, it
%   is the unique stationary distribution.
%
% Example usage:
%   P1 = [0.5 0.5; 0.2 0.8];
%   P2 = [0 1; 1 0]; % periodic
%   [pi_list, info] = tpms_stationary_and_norms({P1,P2});
%
% Author: generated for user request

if ~iscell(P_cells)
    error('Input must be a cell array of matrices.');
end

tol = 1e-12;
nP = numel(P_cells);
pi_list = cell(1,nP);
norms_info = struct('P',cell(1,nP),'is_stochastic',[],'is_nonneg',[],...
    'stationary_type',[],'stationary',[],'one_norm',[],'two_norm',[],...
    'eps_bound_1',[],'eps_bound_2',[]);

for k = 1:nP
    P = P_cells{k};
    norms_info(k).P = P;
    % Validate square
    [m,n] = size(P);
    if m ~= n
        norms_info(k).is_stochastic = false;
        norms_info(k).is_nonneg = false;
        norms_info(k).stationary_type = 'invalid';
        norms_info(k).stationary = [];
        pi_list{k} = [];
        continue
    end
    % Check stochastic properties (rows sum to 1, nonnegative)
    row_sums = sum(P,2);
    is_stochastic = all(abs(row_sums-1) <= 1e-9);
    is_nonneg = all(P(:) >= -1e-12);
    norms_info(k).is_stochastic = is_stochastic;
    norms_info(k).is_nonneg = is_nonneg;
    if ~is_stochastic || ~is_nonneg
        norms_info(k).stationary_type = 'invalid';
        norms_info(k).stationary = [];
        pi_list{k} = [];
        continue
    end

    % Solve for stationary distributions: find left nullspace of (I - P')
    A = eye(n) - P';
    % Compute SVD-based nullspace
    [U,S,V] = svd(A);
    s = diag(S);
    null_mask = s <= max(n,1)*eps(max(s));
    null_dim = sum(null_mask);
    % Extract basis vectors for nullspace (columns of V corresponding to small singular values)
    if null_dim == 0
        % no invariant vector (shouldn't happen for stochastic matrices)
        norms_info(k).stationary_type = 'none';
        norms_info(k).stationary = [];
        pi_list{k} = [];
    else
        Vnull = V(:, end-null_dim+1:end);
        % Each vector v in nullspace satisfies A*v = 0 => (I-P')*v = 0 => P'*v = v
        % Transpose to row vectors: pi' = v
        % We need nonnegative vectors that sum to 1.
        % Try to find a nonnegative combination of basis vectors that yields probability vector.
        % For null_dim == 1, test if basis vector can be scaled to a probability vector.
        if null_dim == 1
            v = Vnull(:,1);
            % Real part
            v = real(v);
            % Scale if possible
            if all(v >= -1e-12)
                pi = v(:)' / sum(v);
                norms_info(k).stationary_type = 'unique';
                norms_info(k).stationary = pi;
                pi_list{k} = pi;
            elseif all(v <= 1e-12)
                norms_info(k).stationary_type = 'none';
                norms_info(k).stationary = [];
                pi_list{k} = [];
            else
                % Mixed signs: no nonnegative invariant vector in this eigenvector (shouldn't happen)
                norms_info(k).stationary_type = 'none';
                norms_info(k).stationary = [];
                pi_list{k} = [];
            end
        else
            % Multiple-dimensional nullspace: compute extreme invariant pmfs.
            % Approach: find basis of nullspace, then find all nonnegative combinations
            % x = Vnull * c >= 0, sum(x)=1. This is a small linear program family.
            % We'll attempt to find a set of extreme invariant pmfs by solving LPs
            % that maximize each coordinate in turn.
            extreme_pms = {};
            for i = 1:n
                % Solve LP: maximize e_i' * x subject to x = Vnull*c, sum(x)=1, x>=0
                % Unknowns: c (dim null_dim)
                % Use linprog with variables c plus slack to enforce x>=0
                % But simpler: parameterize x directly and require A*x' = 0 (constraints)
                % Unknowns: x (n)
                f = -zeros(n,1); f(i) = -1; % maximize x(i) -> minimize -x(i)
                % Constraints: A*x = 0  (A = I - P') -> equality constraints
                % sum(x) = 1
                % x >= 0
                Ae = A; be = zeros(n,1); % Ae * x = 0
                Ae = [Ae; ones(1,n)]; be = [be; 1];
                lb = zeros(n,1); ub = ones(n,1);
                opts = optimoptions('linprog','Display','none','Algorithm','dual-simplex');
                try
                    [xopt, fval, exitflag] = linprog(f,[],[],Ae,be,lb,ub,opts);
                catch
                    exitflag = -1;
                end
                if exist('xopt','var') && exitflag > 0
                    xopt = real(xopt(:))';
                    % Check if new (not duplicate within tol)
                    is_new = true;
                    for j = 1:numel(extreme_pms)
                        if norm(extreme_pms{j} - xopt,1) < 1e-9
                            is_new = false; break
                        end
                    end
                    if is_new
                        extreme_pms{end+1} = xopt; %#ok<AGROW>
                    end
                end
                clear xopt fval exitflag
            end
            if isempty(extreme_pms)
                norms_info(k).stationary_type = 'none';
                norms_info(k).stationary = [];
                pi_list{k} = [];
            else
                norms_info(k).stationary_type = 'multiple';
                norms_info(k).stationary = extreme_pms;
                pi_list{k} = extreme_pms; % return the cell of pmfs
            end
        end
    end

    % Compute projection Pi = 1'*pi where pi is a row vector (unique case).
    if strcmp(norms_info(k).stationary_type,'unique')
        pi = norms_info(k).stationary; % row
        Pi = ones(n,1) * pi; % matrix with rows = pi
        M = P - Pi;
        norms_info(k).one_norm = norm(M,1);   % induced 1-norm
        norms_info(k).two_norm = norm(M,2);   % spectral norm
        norms_info(k).eps_bound_1 = norms_info(k).one_norm + 0; % epsilon must exceed this
        norms_info(k).eps_bound_2 = norms_info(k).two_norm + 0;
    else
        % For non-unique stationary, we cannot define a single projection Pi.
        % We'll compute operator norms of (P - Pi_extreme) for each extreme pmf and
        % report the maximum as a conservative bound.
        if isfield(norms_info(k),'stationary') && ~isempty(norms_info(k).stationary)
            extremes = norms_info(k).stationary;
            one_norms = zeros(1,numel(extremes));
            two_norms = zeros(1,numel(extremes));
            for j = 1:numel(extremes)
                pi = extremes{j};
                Pi = ones(n,1) * pi;
                M = P - Pi;
                one_norms(j) = norm(M,1);
                two_norms(j) = norm(M,2);
            end
            norms_info(k).one_norm = max(one_norms);
            norms_info(k).two_norm = max(two_norms);
            norms_info(k).eps_bound_1 = norms_info(k).one_norm;
            norms_info(k).eps_bound_2 = norms_info(k).two_norm;
        else
            norms_info(k).one_norm = [];
            norms_info(k).two_norm = [];
            norms_info(k).eps_bound_1 = [];
            norms_info(k).eps_bound_2 = [];
        end
    end
end
end


[pi_list, info] = tpms_stationary_and_norms(P_cells);

fprintf('Results:\n');
for k = 1:numel(P_cells)
    P = P_cells{k};
    infk = info(k);
    fprintf('\nMatrix %d:\n', k);
    disp(P);

    fprintf('stochastic: %d, nonneg: %d\n', infk.is_stochastic, infk.is_nonneg);
    fprintf('stationary_type: %s\n', infk.stationary_type);

    if strcmp(infk.stationary_type,'unique')
        pi = infk.stationary; % row vector
        fprintf('stationary (pi):\n'); disp(pi);
        % verify pi*P ≈ pi
        res = pi * P - pi;
        fprintf('max abs(pi*P - pi) = %.3e\n', max(abs(res)));
        % recompute projection and norms to double-check
        Pi = ones(size(P,1),1) * pi;
        M = P - Pi;
        fprintf('norm(M,1) = %.6g (reported %.6g)\n', norm(M,1), infk.one_norm);
        fprintf('norm(M,2) = %.6g (reported %.6g)\n', norm(M,2), infk.two_norm);
    elseif strcmp(infk.stationary_type,'multiple')
        fprintf('Extreme invariant pmfs (each row is a pmf):\n');
        for j = 1:numel(infk.stationary)
            pj = infk.stationary{j};
            disp(pj);
            % verify each
            fprintf('max abs(pj*P - pj) = %.3e\n', max(abs(pj * P - pj)));
            Pi = ones(size(P,1),1) * pj;
            M = P - Pi;
            fprintf('  norm(M,1)=%.6g, norm(M,2)=%.6g\n', norm(M,1), norm(M,2));
        end
        fprintf('reported one_norm (conservative max) = %.6g\n', infk.one_norm);
        fprintf('reported two_norm (conservative max) = %.6g\n', infk.two_norm);
    else
        fprintf('No stationary PMF returned.\n');
    end
end



% Given P1 (square matrix):
P10 = P1^10;    % 10-step transition matrix (matrix power)


(P1+ P1^2 + P1^3 + P1^4 + P1^5) * (1/5)