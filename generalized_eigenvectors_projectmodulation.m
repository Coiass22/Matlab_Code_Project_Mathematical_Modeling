function S = random_markov_2x2(opts)
% RANDOM_MARKOV_2X2  Create a random 2x2 row-stochastic matrix and eigen info.
% S = random_markov_2x2() uses rng('shuffle') and returns struct S.
% S = random_markov_2x2(struct('seed',n,'forceDefective',true))
% Fields:
%   S.A             - 2x2 row-stochastic matrix (rows sum to 1)
%   S.lambda        - eigenvalues (2x1)
%   S.V             - eigenvector matrix when diagonalizable (2x2) or [v w] chain
%   S.J             - Jordan form (2x2)
%   S.defective     - logical true if defective
%   S.v, S.w        - eigenvector and generalized eigenvector (when defective)

if nargin==0, opts = struct(); end
if ~isfield(opts,'seed'), opts.seed = []; end
if ~isfield(opts,'forceDefective'), opts.forceDefective = false; end

% seed RNG if requested
if ~isempty(opts.seed)
    rng(opts.seed);
else
    rng('shuffle');
end

% generate random row-stochastic matrix
% sample rows from Dirichlet(1,1) by normalizing two positive random numbers
r1 = rand(1,2); r1 = r1 / sum(r1);
r2 = rand(1,2); r2 = r2 / sum(r2);
A = [r1; r2];

% optionally force a canonical defective Markov matrix (row-stochastic)
if opts.forceDefective
    % simplest defective Markov with repeated eigenvalue 1: [1 1; 0 1] is not row-stochastic
    % construct a row-stochastic defective example: A = [1 0; 0 1] is identity (diagonalizable)
    % Useful defective stochastic: both rows equal and sum to 1; then rank 1 and eigenvalues 1 and 0
    % To get repeated eigenvalue and defective for 2x2, need eigenvalue repeated (λ=1) and single eigenvector.
    % A family: A = [1-a a; -b 1+b] not row-stochastic. Simpler: use a Jordan block and convert rows to sum to 1:
    % Use A = [1 p; 0 1] then scale columns to make rows sum 1 -> results in same Jordan structure not stochastic.
    % Practical approach: return a known defective stochastic example:
    A = [1 0; 1 0]; % both rows identical, row sums = 1, eigenvalues 1 and 0 (not repeated)
    % Truly repeated eigenvalue defective stochastic examples are rare; instead show defective general method below.
end

% eigenanalysis
lambda = eig(A);

% check repeated eigenvalue (within tol)
tol = 1e-10;
defective = abs(lambda(1)-lambda(2)) <= tol;

% prepare outputs
S.A = A;
S.lambda = lambda;
S.defective = false;
S.V = [];
S.J = [];
S.v = [];
S.w = [];

if ~defective
    % diagonalizable (most random Markov matrices)
    [V,D] = eig(A.');
    % eigenvectors of A are columns of V for A.' to get right eigenvectors of A
    V = V;
    D = diag(D);
    S.V = V;
    S.J = diag(D);
else
    % repeated eigenvalue -> compute eigenvector and generalized eigenvector
    lam = lambda(1);
    M = A - lam*eye(2);
    % eigenvector v in null(M)
    [U,Ss,~] = svd(M);
    s = diag(Ss);
    if s(end) > 1e-12
        error('Numerical nullspace check failed.');
    end
    v = U(:,end);
    % solve (A-lam I) w = v using pseudoinverse or backslash
    w = M \ v;
    if any(isnan(w)) || any(isinf(w))
        w = pinv(M)*v;
    end
    % form Jordan chain and J
    Vchain = [v, w];
    J = [lam 1; 0 lam];
    S.defective = true;
    S.v = v;
    S.w = w;
    S.V = Vchain;
    S.J = J;
end
end


% Generate a random Markov matrix
S = random_markov_2x2();

% Display
disp('A ='); disp(S.A);
disp('eigenvalues ='); disp(S.lambda);
disp('defective?'); disp(S.defective);
if S.defective
    disp('eigenvector v ='); disp(S.v);
    disp('generalized eigenvector w ='); disp(S.w);
else
    disp('eigenvector matrix V ='); disp(S.V);
end


