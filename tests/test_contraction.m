% Test the tensor contraction contraction(A, B, i, j) against the reference
% implementation by implicit expansion and sum().
%
% 2026 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, France

rng(1);
tol = 1e-12;
crand = @(varargin) randn(varargin{:}) + 1i*randn(varargin{:});

%% matrix product
A = crand(4, 5); B = crand(5, 3);
C = contraction(A, B, 2, 1);
assert(isequal(size(C), [4 3]));
assert(norm(C - A*B)/norm(A*B) < tol);

%% apply matrix along 3rd dimension (as for the differentiation matrix in displGrad)
D = crand(6, 6); u = crand(7, 5, 6, 2); % [Nk x Nw x N x Nudof]
Cref = sum(shiftdim(D, -2).*permute(u, [1 2 5 3 4]), 4); % [Nk x Nw x N x 1 x Nudof]
C = permute(contraction(D, u, 2, 3), [2 3 1 5 4]);
assert(isequal(size(C), size(Cref)));
assert(max(abs(C(:) - Cref(:)))/max(abs(Cref(:))) < tol);

%% double contraction (as for stress T = c : F)
c = crand(3, 3, 3, 3); F = crand(7, 5, 6, 3, 3);
Cref = sum(sum(shiftdim(c, -3).*permute(F, [1 2 3 6 7 5 4]), 7), 6); % [Nk x Nw x N x 3 x 3]
C = contraction(F, c, [5 4], [3 4]);
assert(isequal(size(C), size(Cref)));
assert(max(abs(C(:) - Cref(:)))/max(abs(Cref(:))) < tol);

%% contract all dimensions (scalar result)
A = crand(3, 4, 2); B = crand(3, 4, 2);
C = contraction(A, B, 1:3, 1:3);
assert(isscalar(C));
assert(abs(C - sum(A(:).*B(:)))/abs(C) < tol);

%% contracted trailing singleton dimensions (e.g., SH waves with one component)
D = crand(6, 6); u = crand(7, 5, 6, 1); % ndims(u) == 3
C = permute(contraction(D, u, 2, 3), [2 3 1 5 4]);
Cref = sum(shiftdim(D, -2).*permute(u, [1 2 5 3 4]), 4);
assert(isequal(size(C), size(Cref)));
assert(max(abs(C(:) - Cref(:)))/max(abs(Cref(:))) < tol);
C = contraction(crand(3, 1), crand(1, 3), 2, 1); % contracted singleton = outer product
assert(isequal(size(C), [3 3]));
C = contraction(crand(3, 2), crand(2, 4), [2 3], [1 5]); % contracted dims beyond ndims
assert(isequal(size(C), [3 4]));

%% size mismatch throws an error
for args = {{crand(2, 3), crand(4, 2), 2, 1}, {crand(2, 3), crand(3, 2), [1 2], 1}}
    try
        contraction(args{1}{:});
        hasFailed = false;
    catch err
        assert(startsWith(err.identifier, 'GEWTOOL:contraction:'));
        hasFailed = true;
    end
    assert(hasFailed);
end
