function P = cube_random_walk_TPM()
% cube_random_walk_TPM  Transition probability matrix for random walk on cube
%   P = cube_random_walk_TPM() returns an 8x8 transition probability matrix
%   for a simple random walk on the vertices of a 3D cube. At each vertex the
%   walker moves with probability 1/3 to each of the three neighbors (one
%   bit flip in the 3-bit binary label).
%
%   The vertices are ordered as integers 0..7 corresponding to binary
%   representations [b2 b1 b0] (b2 most significant). For example:
%     0 -> [0 0 0]
%     7 -> [1 1 1]
%
%   P(i,j) is the probability of moving from vertex i to vertex j.

n = 3;                % number of bits (cube in 3D)
N = 2^n;              % number of vertices (8)
P = zeros(N);

for v = 0:N-1
    masks = bitshift(uint8(1), 0:(n-1));   % 1 << (0:n-1) equivalent
    neighbors = bitxor(uint8(v), masks);  % flip each bit to get the 3 neighbors
    i = double(v) + 1;                    % MATLAB 1-based index
    P(i, double(neighbors) + 1) = 1 / n;  % equal prob to each neighbor
end



n = 3;
N = 2^n;
P = zeros(N);
masks = bitshift(uint8(1), 0:(n-1));
for v = 0:N-1
    neighbors = double(bitxor(uint8(v), masks)) + 1; % to 1-based indices
    P(v+1, neighbors) = 1 / n;
end




n = 12;                % choose as large as memory allows
N = 2^n;
masks = bitshift(uint32(1), 0:(n-1));   % integer masks
verts = uint32((0:N-1)');               % column vector

neighbors = bitxor(verts, masks);       % N-by-n, implicit expansion
rows = repelem((1:N)', n);
cols = double(neighbors(:)) + 1;
vals = ones(N*n,1) / n;

P = sparse(rows, cols, vals, N, N);     % sparse transition matrix

end

function y = applyP(x, n)  %This is the most scalable and recommended method for large n.
% x is length N = 2^n column vector
N = numel(x);
masks = uint32(bitshift(1, 0:(n-1)));
y = zeros(size(x));
for k = 1:n
    nbr = bitxor(uint32(0:N-1)', masks(k));    % neighbor indices 0..N-1
    y = y + x(double(nbr)+1);
end
y = y / n;
end