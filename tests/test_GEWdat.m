% test_GEWdat - Tests the constructor of GEWdat and the field components dat.u.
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


%% u contains the field components of Psi, fixed dofs are zero
for isFixed = [false, true]
    gewM = Plate([mat, Material('aluminum'), mat], [1 2 1]*h, [6 8 7]).Lamb;
    if isFixed, gewM.fixGdof(gewM.geom.gdofBC{1}(:,1)); end % clamp the bottom surface
    dat = computeW(gewM, k, 3);
    PsiAll = zeros(4, 3, gewM.geom.Ndof); % all dofs, including the fixed ones
    PsiAll(:,:,gewM.geom.gdofFree) = dat.Psi;
    u = dat.u;
    for l = 1:gewM.geom.nLay
        assert(isequal(size(u{l}), [4, 3, gewM.geom.N(l), 2]), 'u should be [Nk x Nw x N x Nudof].');
        assert(isequal(u{l}(:,:,:), PsiAll(:,:,gewM.geom.gdofOfLay{l})), 'u should have the values of Psi.');
    end
    assert(all(u{1}(:,:,1,:) == 0, 'all') == isFixed, 'The displacement at the bottom is zero only if fixed.');
    assert(isequal(displacement(dat), u), 'Without potential, displacement(dat) is the same as dat.u.');
end

%% displacement(dat) does not contain the potential
gewP = Plate(MaterialPiezoelectric('lithium_niobate'), h, N).fullyCoupled;
dat = computeW(gewP, k, 3);
u = dat.u; uDispl = displacement(dat);
assert(size(u{1}, 4) == 4, 'u should contain three displacements and the potential.');
assert(isequal(uDispl{1}, u{1}(:,:,:,1:3)), 'displacement(dat) should be the first three components of u.');
