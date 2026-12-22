% Run using: runtests()
% Test preprocessing implemented in GEWdat/ to pre-computed results.
%
% see also: 
% https://fr.mathworks.com/help/matlab/matlab_prog/write-script-based-unit-tests.html
%
% 2022 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, France

% % load pre-computed fields:
load('data/Lamb_ref_fields.mat')
warnStat = warning; warning off; % save state and turn off

% % current implementation:
N = 30; % needs to be high enough such that also the evanescent waves converge
plate = Plate(mat, h, N); % mat and h from Lamb_ref_fields.mat
gew = plate.Lamb;
% gew = gew.linearizeInK;
clear opts;
opts.parallel = false;
opts.subspace = false;
opts.sparse = false;
opts.trace = false;
dat = computeK(gew, 2*pi*freq, Nmodes, opts); % freq and Nmodes from Lamb_ref_fields.mat
[y, wInt] = Layer.nodes(N); wInt = wInt*h; y = (y-0.5)*h;
dat.u{1} = normalizeL2(dat.u{1}, wInt); % % normalize to ∫ conj(u).u dy = 1
relTol = 1e-4;

%% displacements:
% No interpolation needed, as we compare at the boundary.
u = abs(dat.u{1}(:,:,1,1));
err = (abs(u(:) - uRef(:)))./uRef(:);
assert( all(err < relTol) )

if exist('show', 'var') && show
    figure, hold on, title('displacement ux at boundary')
    plot(datRef.w(:)/2/pi, abs(uRef(:)), 'x')
    plot(dat.w(:)/2/pi, abs(u(:)), '.')
end

%% particle velocity:
v= velocity(dat);
v = abs(v{1}*dat.gew.np.fh0/dat.gew.np.h0); % displacements are already noramlized
v = v(:,:,1,1);
err = (abs(v(:) - vRef(:)))./vRef(:);
assert( all(err < relTol) )

if exist('show', 'var') && show
    figure, hold on, title('velocity vx at boundary')
    plot(datRef.w(:)/2/pi, real(vRef(:)), 'x')
    plot(dat.w(:)/2/pi, real(v(:)), '.')
end

%% strain: 
S = strain(dat);
S = abs(S{1}/dat.gew.np.h0);
S = S(:,:,1,1,1);
err = (abs(S(:) - SRef(:)))./SRef(:);
assert( all(err < relTol) )

if exist('show', 'var') && show
    figure, hold on, title('strain Sxx at boundary')
    plot(datRef.w(:)/2/pi, real(SRef(:)), 'x')
    plot(dat.w(:)/2/pi, S(:), '.')
end

%% stress: 
T0 = 1; % mean(TRef(:));
TRefN = TRef/T0;
T = stress(dat);
T = abs(T{1}(:,:,1,1,1)*dat.gew.np.c0/dat.gew.np.h0)/T0; % complex-valued, Txx at top is generally non-zero
err = (abs(T(:) - TRefN(:)))./TRefN(:);
assert( all(err < relTol) )

if exist('show', 'var') && show
    figure, hold on, title('stress Txx at boundary')
    plot(datRef.w(:)/2/pi, TRefN(:), 'x')
    plot(dat.w(:)/2/pi, T(:), '.'), %ylim([0, 3e14])
end

%% power flux at interface 
% modes are sorted by wavenumber magnitude, i.e., modes with positive and
% negative real part of the wavenumber are in arbitrary order. To ensure that
% the correct modes are compared to each other, we compare only the ones with
% positive real wavenumber.
indRef = real(datRef.k) > 0;
ind =    real(dat.k) > 0;
pRefPos = pRef(indRef); % only with real(k) > 0
p = poyntingVec(dat);
p = p{1}(:,:,1,1)*dat.gew.np.fh0/dat.gew.np.h0^2*dat.gew.np.c0;
p = p(ind); % only with real(k) > 0
err = abs(p - pRefPos)./pRefPos; % relative error
assert( all(err < relTol) )

if exist('show', 'var') && show
    figure, hold on, title('power flux density px at boundary')
    plot(datRef.w(indRef)/2/pi, real(pRefPos), 'x')
    plot(dat.w(ind)/2/pi, real(p), '.')
end

%% kinetik energy 
Ek = energyKinetic(dat)*dat.gew.np.c0/dat.gew.np.h0^2;
err = (abs(Ek(:) - EkRef(:)))./EkRef(:);
assert( all(err < relTol) )

if exist('show', 'var') && show
    figure, hold on, title('total kinetik energy')
    plot(datRef.w(:)/2/pi, real(EkRef(:)), 'x')
    plot(dat.w(:)/2/pi, real(Ek(:)), '.')
end

%% elastic energy:
Es = energyElastic(dat)*dat.gew.np.c0/dat.gew.np.h0^2;
err = (abs(Es(:) - EsRef(:)))./EsRef(:);
assert( all(err < relTol) )

if exist('show', 'var') && show
    figure, hold on, title('total elastic energy')
    plot(datRef.w(:)/2/pi, abs(EsRef(:)), 'x');
    plot(dat.w(:)/2/pi, abs(Es(:)), '.');
end

%% power flux total
% modes are sorted by wavenumber magnitude, i.e., modes with positive and
% negative real part of the wavenumber are in arbitrary order. To ensure that
% the correct modes are compared to each other, we compare only the ones with
% positive real wavenumber.
indRef = real(datRef.k) > 0;
ind =    real(dat.k) > 0;
PRefPos = PRef(indRef);
P = powerFlux(dat)*dat.gew.np.fh0/dat.gew.np.h0^2*dat.gew.np.c0;
PPos = P(ind);
err = (abs(PPos - PRefPos))/mean(abs(PRefPos)); % absolute normalized error
assert( all(err < relTol) )

if exist('show', 'var') && show
    figure, hold on, title('total power flux P')
    plot(datRef.w(indRef)/2/pi, real(PRefPos(:)), 'x')
    plot(dat.w(ind)/2/pi, real(PPos(:)), '.')
end

%% energy vel
% modes are sorted by wavenumber magnitude, i.e., modes with positive and
% negative real part of the wavenumber are in arbitrary order. To ensure that
% the correct modes are compared to each other, we compare only the ones with
% positive real wavenumber.
indRef = real(datRef.k) > 0;
ind =    real(dat.k) > 0;
ceRefPos = ceRef(indRef);
ce = energyVelAxial(dat);
cePos = ce(ind);
err = (abs(cePos - ceRefPos))/mean(abs(ceRefPos)); % absolute normalized error
assert( all(err < relTol) )

if exist('show', 'var') && show
    figure, hold on, title('energy velocity ce')
    plot(datRef.w(indRef)/2/pi, ceRefPos, 'x')
    plot(dat.w(ind)/2/pi, cePos, '.')
end

%% transverse power flux
% Lamb waves carry no power in transverse direction (y). A lossy, non-symmetric
% plate is used, because the power flux in z-direction does not vanish there.
matLossy = Material('steel'); matLossy.c = matLossy.c*(1 - 0.05i);
gewL = Plate({matLossy, Material('aluminum')}, [1 1]*1e-3, [14 12]).Lamb;
datL = computeK(gewL, 2*pi*[1 2]*1e6, 6);
py = poyntingVecTransverse(datL);
assert( isequal(size(py), [2 1]) && isequal(size(py{1}), [6 2 14]) && isequal(size(py{2}), [6 2 12]) )
assert( all(py{1} == 0, 'all') && all(py{2} == 0, 'all') )
Px = powerFluxAxial(datL);
assert( all(abs(powerFluxMag(datL) - abs(Px)) <= 1e-12*abs(Px), 'all') )
% coupled waves: same as the y-component of the power flux density vector
datC = computeW(Plate(Material('triclinic'), 1e-3, 12).fullyCoupled, [1; 5]*1e3, 4);
p = poyntingVec(datC); py = poyntingVecTransverse(datC);
assert( max(abs(py{1}), [], 'all') > 0 ) % triclinic should have a transverse power flux
assert( max(abs(py{1} - p{1}(:,:,:,2)), [], 'all') <= 1e-12*max(abs(p{1}), [], 'all') ) % 2 = y -> transverse component

%% reset state of warnings
% new block is run even if the previous tests fail (using "runtests")
warning(warnStat); % reset warning state
