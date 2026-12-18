% test_GEWdat - Tests the constructor of GEWdat.
% Run using: runtests()
%
% Psi is stored as [Nk x Nw x NgdofFree]. A list of solutions (k, w) is the case
% Nw = 1, e.g., ZGV points. The constructor also accepts the eigenvectors of such a
% list as a 2-D array [Nk x NgdofFree] and stores them as [Nk x 1 x NgdofFree].
%
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

mat = Material('steel');
h = 1e-3; % thickness in m
N = 12;   % number of discretization points
plate = Plate(mat, h, N);
gew = plate.Lamb;
Ndof = size(gew.op.M, 1);
k = linspace(1, 5, 4).'/h; % wavenumbers in rad/m

%% 3-D Psi is stored as is
dat = computeW(gew, k, 3);
datNew = GEWdat(gew, dat.k, dat.w, dat.Psi);
assert(isequal(size(datNew.Psi), [4, 3, Ndof]), 'Psi should be [Nk x Nw x NgdofFree].');
assert(isequal(datNew.Psi, dat.Psi), 'Psi should not change.');

%% list of solutions: 2-D Psi [Nk x NgdofFree] is stored as [Nk x 1 x NgdofFree]
dat = computeW(gew, k, 1); % one mode: Psi is [Nk x 1 x NgdofFree]
Psi2D = reshape(dat.Psi, size(dat.Psi,1), []); % [Nk x NgdofFree]
datList = GEWdat(gew, dat.k, dat.w, Psi2D);
assert(isequal(size(datList.Psi), [4, 1, Ndof]), 'Psi should be [Nk x 1 x NgdofFree].');
assert(isequal(datList.Psi, dat.Psi), 'Psi should keep its values.');
