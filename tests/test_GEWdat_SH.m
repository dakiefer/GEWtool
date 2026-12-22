% Test the field computations implemented in GEWdat/ for SH waves in plates.
%
% SH waves have only the displacement component uy, but their gradient has x- and
% z-components. The stress is compared to the analytic expression. Moreover, the
% energy velocity is compared to the group velocity and the elastic energy to the
% kinetic energy. Both need to be identical for nondissipative waveguides.
%
% Run using: runtests(). see also:
% https://fr.mathworks.com/help/matlab/matlab_prog/write-script-based-unit-tests.html
%
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

h = 1e-3;
N = 16;
Nk = 5; Nw = 3; % number of wavenumbers and modes
k = linspace(1e-1, 10, Nk).'/h;
mat = Material('steel');
matAniso = Material('triclinic');
matPiezo = MaterialPiezoelectric('lithium_niobate');
tol = 1e-8;
maxRel = @(a, b) max(abs(a(:) - b(:)))/max(abs(b(:))); % relative deviation

%% stress and strain: size and analytic values
gew = Plate(mat, h, N).sh;
dat = computeW(gew, k, Nw);
T = stress(dat); T = T{1};
S = strain(dat); S = S{1};
assert(isequal(size(T), [Nk, Nw, N, 3, 3]), 'Wrong size of stress.');
assert(isequal(size(S), [Nk, Nw, N, 3, 3]), 'Wrong size of strain.');

mu = mat.c(1,2,1,2)/gew.np.c0; % normalized shear modulus
ikuy = 1i*dat.k*gew.np.h0.*dat.u{1}; % ∂uy/∂x
Dz = gew.lay{1}.D1/gew.lay{1}.h*gew.np.h0; % normalized differentiation matrix
dzuy = zeros(Nk, Nw, N);
for i = 1:Nk
    for j = 1:Nw
        dzuy(i,j,:) = Dz*squeeze(dat.u{1}(i,j,:));
    end
end
assert(maxRel(T(:,:,:,1,2), mu*ikuy) < tol, 'Wrong Txy.');
assert(maxRel(T(:,:,:,3,2), mu*dzuy) < tol, 'Wrong Tzy.');
assert(maxRel(T, permute(T, [1 2 3 5 4])) < tol, 'The stress should be symmetric.');
assert(maxRel(S, T/(2*mu)) < tol, 'Wrong strain: T = 2 mu S for SH waves.');

%% energies, power flux and velocities: elastic plates
guides = {Plate(mat, h, N), ...                               % isotropic
    Plate({mat, Material('aluminum')}, [1 2]*h, [N N+2]), ... % two layers
    Plate(matAniso, h, N)};                                   % anisotropic
warnStat = warning('off', 'all'); % SH waves do not decouple in the triclinic plate
for i = 1:length(guides)
    dat = computeW(guides{i}.sh, k, Nw);
    assert(maxRel(energyElastic(dat), energyKinetic(dat)) < tol, 'No equipartition of energy.');
    assert(maxRel(energyVelAxial(dat), groupVelAxial(dat)) < tol, 'Energy velocity should be equal to the group velocity.');
    p = poyntingVec(dat); px = poyntingVecAxial(dat);
    assert(maxRel(p{1}(:,:,:,1), px{1}) < tol, 'Inconsistent power flux density.');
end
warning(warnStat);

%% energy velocity: piezoelectric plate
warnStat = warning('off', 'all'); % SH waves do not decouple
gew = Plate(matPiezo, h, N).sh;
gew = gew.fixGdof(gew.geom.gdofBC{1}(2,:)); % fix potential at top and bottom -> closed boundary conditions!
dat = computeW(gew, k, Nw);
D = electricFluxDensity(dat); p = poyntingVec(dat); px = poyntingVecAxial(dat);
warning(warnStat);
assert(isequal(size(D{1}), [Nk, Nw, N, 3]), 'Wrong size of electric flux density.');
assert(maxRel(p{1}(:,:,:,1), px{1}) < tol, 'Inconsistent power flux density.');
assert(maxRel(energyVelAxial(dat), groupVelAxial(dat)) < tol, 'Energy velocity should be equal to the group velocity.');

%% normalization
dat = computeW(Plate(mat, h, N).sh, k, Nw);
P = powerFluxMag(normalizeReal(dat));
assert(max(abs(P(:) - 1)) < tol, 'normalizeReal() should yield unit power flux.');
P = crossPowerFlux(normalizeComplex(dat));
assert(max(abs(abs(P(:)) - 1)) < tol, 'normalizeComplex() should yield unit cross power flux.');

%% laser-ultrasonic excitability is zero
dat = computeW(Plate(mat, h, N).sh, k, Nw);
exc = excitabilityLUS(dat, 'top');
assert(isequal(exc, zeros(Nk, Nw)), 'SH waves should have zero excitability.');
dat = computeW(Plate(mat, h, N).Lamb, k, Nw); % Lamb waves are excitable
exc = excitabilityLUS(dat, 'top');
assert(isequal(size(exc), [Nk, Nw]) && all(exc > 0, 'all'), 'Lamb waves should have nonzero excitability.');
