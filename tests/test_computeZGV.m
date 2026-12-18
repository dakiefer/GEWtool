% test_computeZGV - Tests the call forms of computeZGV.
% Run using: runtests()
%
% Computes the ZGV points of an isotropic steel plate (Lamb waves) with
% computeZGV, called with dispersion data, with dispersion data and options, and
% with initial guesses. All call forms must return the same ZGV points.
%
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

mat = Material('steel');
h = 1e-3; % thickness in m
N = 12;   % number of discretization points
plate = Plate(mat, h, N);
gew = plate.Lamb;
k = linspace(1e-2, 12, 200)/h; % wavenumbers in rad/m
dat = computeW(gew, k, 6);
opts.show = false;
zgvRef = computeZGV(gew, dat); % reference: dispersion data only
assert(numel(zgvRef.k) == 2, 'Expected two ZGV points (one symmetric, one anti-symmetric).');

%% dispersion data and options: computeZGV(gew, dat, opts)
zgv = computeZGV(gew, dat, opts);
assert(isa(zgv, 'GEWdat'), 'Expected a GEWdat object.');
[w, ind] = sort(zgv.w); kz = zgv.k(ind);
assert(norm(w - zgvRef.w)/norm(zgvRef.w) < 1e-10, 'Frequencies differ.');
assert(norm(kz - zgvRef.k)/norm(zgvRef.k) < 1e-10, 'Wavenumbers differ.');

%% initial guesses: computeZGV(gew, w0, k0) and computeZGV(gew, w0, k0, opts)
w0 = zgvRef.w*1.01; k0 = zgvRef.k*0.99; % perturbed initial guesses
zgv3 = computeZGV(gew, w0, k0);
zgv4 = computeZGV(gew, w0, k0, opts);
assert(norm(zgv3.w - zgvRef.w)/norm(zgvRef.w) < 1e-10, 'Frequencies differ (w0, k0).');
assert(norm(zgv4.w - zgvRef.w)/norm(zgvRef.w) < 1e-10, 'Frequencies differ (w0, k0, opts).');

%% array of waveguides with options: computeZGV([gewS, gewA], [datS, datA], opts)
gewSA = plate.LambSA;
datSA = computeW(gewSA, k, 3);
zgvSA = computeZGV(gewSA, datSA, opts);
assert(numel(zgvSA) == 2, 'Expected one result per waveguide.');
assert(numel(zgvSA(1).k) == 1 && numel(zgvSA(2).k) == 1, 'Expected one ZGV point per symmetry.');
% the half-plate model has a different discretization -> compare with tolerance:
wSA = sort([zgvSA.w].');
assert(norm(wSA - zgvRef.w)/norm(zgvRef.w) < 1e-4, 'Frequencies differ (LambSA).');

%% ZGV results are at neither constant k nor constant w: atConst == "none"
assert(zgvRef.atConst == "none", 'computeZGV(gew, dat): atConst should be "none".');
zgv = computeZGV(gew, dat, opts);
assert(zgv.atConst == "none", 'computeZGV(gew, dat, opts): atConst should be "none".');
zgv = computeZGV(gew, zgvRef.w(1), zgvRef.k(1)); % single point: k and w are scalars
assert(zgv.atConst == "none", 'computeZGV(gew, w0, k0): atConst should be "none".');
gewSA = plate.LambSA;
zgvSA = computeZGV(gewSA, computeW(gewSA, k, 3), opts);
assert(all([zgvSA.atConst] == "none"), 'computeZGV(gewSA, datSA, opts): atConst should be "none".');

%% duplicate ZGV points: eigenvectors must belong to the returned (k, w)
% Repeat the first mode that has a ZGV point, so that one initial guess converges
% to an already found ZGV point and is discarded (NaN) before the others.
cg = groupVelAxial(dat);
[~, cols] = find(diff(sign(real(cg)), 1, 1)); % modes with a sign change of cg
cols = unique(cols, 'stable');
cols = [cols(1); cols(1); cols(2)];
datDup = GEWdat(gew, dat.k(:,cols), dat.w(:,cols), dat.Psi(:,cols,:));
op = gew.op;
for zgv = [computeZGV(gew, datDup), computeZGV(gew, datDup, opts)]
    assert(numel(zgv.k) == 2, 'Expected two distinct ZGV points.');
    assert(size(zgv.Psi, 1) == numel(zgv.k), 'Number of eigenvectors and ZGV points differ.');
    for i = 1:numel(zgv.k)
        kn = zgv.k(i)*gew.np.h0; wn = zgv.w(i)*gew.np.h0/gew.np.fh0; % normalized
        u = reshape(zgv.Psi(i,:,:), [], 1); % eigenvector of the i-th ZGV point
        res = norm(((1i*kn)^2*op.L2 + 1i*kn*op.L1 + op.L0 + wn^2*op.M)*u)/norm(u);
        assert(res < 1e-8, 'Eigenvector does not belong to the ZGV point.');
    end
end

%% Two ZGV points are identical only if their k and w values are BOTH the same. 
% Two decoupled problems: the plate (A) and a copy (B) with the wavenumber axis
% stretched by a, i.e., B has a ZGV point at (a*k, w) for every ZGV point (k, w) of A.
a = 2;
gewAB = copy(gew); op = gew.op;
gewAB.op = struct('M', blkdiag(op.M, op.M), 'L0', blkdiag(op.L0, op.L0), ...
    'L1', blkdiag(op.L1, op.L1/a), 'L2', blkdiag(op.L2, op.L2/a^2));
w0 = zgvRef.w(1)*1.01; k0 = zgvRef.k(1)*0.99; % perturbed initial guess
zgv = computeZGV(gewAB, [w0; w0], [k0; a*k0]);
assert(~any(isnan(zgv.k)), 'A distinct ZGV point at the same frequency was dropped.');
assert(abs(zgv.k(2)/zgv.k(1) - a) < 1e-8, 'Expected ZGV points at k and a*k.');
% a true duplicate is still dropped:
zgv = computeZGV(gewAB, [w0; w0], [k0; k0]);
assert(~isnan(zgv.k(1)) && isnan(zgv.k(2)), 'The duplicate ZGV point should be dropped.');
