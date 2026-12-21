function C = contraction(A, B, i, j)
% contraction - Sum over dimensions i of A and dimensions j of B (tensor contraction).
%
% C = contraction(A, B, i, j) multiplies A and B and sums over the
% dimensions i of A and j of B, i.e., for i and j scalar
%    C(a1,...,b1,...) = sum_m A(a1,...,m,...) * B(b1,...,m,...),
% where m runs along dimension i of A and dimension j of B. The dimensions
% of C are the remaining dimensions of A followed by the remaining
% dimensions of B, each in their original order. Several dimensions are
% contracted at once by passing vectors i and j of equal length: i(p) is
% then paired with j(p).
%
% The array dimensions are rearranged so that the contraction becomes a
% single matrix product. This is much faster and needs much less memory
% than the equivalent sum(A.*B, dim) with implicit expansion, which creates
% an intermediate array of the size of all dimensions combined. Equivalent
% to tensorprod(A, B, i, j) of MATLAB R2022a and newer.
%
% Caution: MATLAB does not store trailing singleton dimensions. If A ends
% with free dimensions of size 1, these are missing in C, and the free
% dimensions of B move forward. Example: A of size [3 4 1] has ndims(A) = 2,
% so contraction(A, B, 2, 1) has size [3, free dims of B], not [3 1 ...].
% Swapping A and B avoids this, since trailing singletons at the end of C
% do not matter.
%
% Arguments:
% - A, B: numeric arrays
% - i:    dimension(s) of A to contract (vector of distinct integers)
% - j:    dimension(s) of B to contract, same length as i
%
% Return values:
% - C:    array of size [size of the remaining dimensions of A, size of the
%         remaining dimensions of B]
%
% Example: apply the matrix D (Nn x N) along the 3rd dimension of u (Nk x Nw x N):
%   Du = permute(contraction(D, u, 2, 3), [2 3 1]); % Nk x Nw x Nn
%
% 2026 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, France
%        with AI system.

i = i(:).'; j = j(:).';
if numel(i) ~= numel(j)
    error('GEWTOOL:contraction:dimensionMismatch', ...
        'The number of dimensions to contract must be the same for A and B.');
end
nA = max([ndims(A), i]); nB = max([ndims(B), j]); % include contracted trailing singletons
sA = size(A, 1:nA); sB = size(B, 1:nB);
if ~isequal(sA(i), sB(j))
    error('GEWTOOL:contraction:sizeMismatch', ...
        'The contracted dimensions of A and B must have the same size.');
end
fA = setdiff(1:nA, i, 'stable'); % free (remaining) dimensions of A
fB = setdiff(1:nB, j, 'stable'); % free (remaining) dimensions of B

Am = reshape(permute(A, [fA, i]), prod(sA(fA)), prod(sA(i))); % [free x contracted]
Bm = reshape(permute(B, [j, fB]), prod(sB(j)), prod(sB(fB))); % [contracted x free]
C = reshape(Am*Bm, [sA(fA), sB(fB), 1, 1]); % 1, 1: reshape needs at least two sizes

end
