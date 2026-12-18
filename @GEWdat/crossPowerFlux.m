function [Pmn, partner, found] = crossPowerFlux(dat, partner)
% crossPowerFlux - Cross power flux between every mode and its partner mode (Auld).
%
% Computes Auld's cross power flux through the cross-section between every mode
% m and a "partner" mode n:
%
%   Pmn = 1/4 * integral( -conj(vn).*(Tm.ex) - vm.*conj(Tn.ex) ) dz
%         + 1/4 * integral( phim.*conj(-i w Dn.ex) + conj(phin).*(-i w Dm.ex) ) dz
%
% The second line is the electric contribution of piezoelectric waveguides. For
% n = m, Pmm is the axial power flux (see powerFluxAxial).
%
% By default, the partner of mode m is the mode n with kn = conj(km) at the same
% frequency. According to Auld's orthogonality relation, Pmn vanishes for all
% other pairs of modes at the same frequency (lossless waveguides). For
% propagating modes (real k), the partner is the mode itself. Partners are only
% searched for data at constant frequency (dat.atConst == "w", e.g., computed
% with computeK), where the modes of one frequency are in the same column. For
% other data (e.g., computeW), every mode is its own partner. If complex (k, w)
% are found in that case, a warning is issued.
%
% Make sure to compute enough modes (nModes) such that the partner of every
% complex mode is included. If a partner is missing, found is false, and
% partner and Pmn are NaN for that mode.
%
% For piezoelectric plates with electrically open surfaces, the electric field
% outside of the plate is not taken into account.
%
% Usage:
% > [Pmn, partner, found] = crossPowerFlux(dat);
% > Pmn = crossPowerFlux(dat, partner); % with given partners, e.g., all pairs
%
% Arguments:
% - dat:      GEWdat object (or array of objects) that stores the computed modes.
% - partner:  (optional) [Nk x Nw] linear indices into dat.k of the partner of
%             every mode. No search is done in this case.
%
% Return values:
% - Pmn:      [Nk x Nw] cross power flux of every mode with its partner (in
%             normalized units, as all field quantities).
% - partner:  [Nk x Nw] linear indices into dat.k of the partner modes.
% - found:    [Nk x Nw] logical, false where the partner is missing.
%
% Literature:
% B. A. Auld, Acoustic Fields and Waves in Solids, 2nd ed., vol. 2.
% Malabar: Krieger Publishing Company, 1990.
%
% See also: normalizeComplex, powerFluxAxial, poyntingVecAxial.
%
% 2022-2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

if ~isscalar(dat) % compute recursively for every waveguide problem in the vector "dat"
    if nargin > 1
        error('GEWTOOL:crossPowerFlux:partnerArray', 'Provide partners only for a scalar GEWdat object.');
    end
    [Pmn, partner, found] = arrayfun(@crossPowerFlux, dat, 'UniformOutput', false);
    return;
end

if isa(dat.gew,"CylinderCircumferential")
    warning('Circumferential waves do not support this function yet. The results will be wrong.');
end

tol = 1e-10; % relative tolerance to compare wavenumbers and to detect complex values
k = dat.k; % [Nk x Nw]
[Nk, Nw] = size(k);

% partner n of every mode m (linear indices):
if nargin > 1 % given by the user
    if numel(partner) ~= Nk*Nw
        error('GEWTOOL:crossPowerFlux:partnerSize', 'partner must have the same number of elements as dat.k.');
    end
    partner = reshape(partner, Nk, Nw);
    found = true(Nk, Nw);
else
    partner = reshape(1:Nk*Nw, Nk, Nw); % default: every mode is its own partner
    found = true(Nk, Nw);
    if dat.atConst == "w" % modes at the same frequency are in the same column
        for j = 1:Nw
            kj = k(:,j); % all wavenumbers at frequency wj.
            [dist, n] = min(abs(kj - conj(kj.')), [], 1); % row n with kn closest to conj(km)
            partner(:,j) = n.' + (j-1)*Nk; % convert to linear indices on Nk*Nw
            found(:,j) = dist.' <= tol*abs(kj);
        end
        found(isnan(k)) = true; % masked entries: nothing to search
    else
        isCplx = @(x) any(abs(imag(x(:))) > tol*abs(x(:))); % NaN compares false
        if isCplx(dat.k) || isCplx(dat.w)
            warning('GEWTOOL:crossPowerFlux:complex', ...
                ['Complex-conjugate partner modes can only be found at constant frequency (computeK). I will proceed anyways assuming that each mode is its own partner, which is correct only for real modes.']);
        end
    end
end

% fields:
gew = dat.gew;
v = velocity(dat);
T = stress(dat);
x = gew.udofAxial; % 1 for Plate and Cylinder, 2 for Circumferential
udof = gew.udof;
if size(v{1},4) == size(T{1},4) % reduced plain strain, i.e., [ux, uz] -> indices [1 2] instead of [1 3]
    udof = 1:length(udof);
end
if isPiezoelectric(gew)
    phi = potential(dat);
    D = electricFluxDensity(dat);
    wn = dat.w/gew.np.fh0*gew.np.h0; % normalized as the fields (phi, v, etc)
    wn = wn(:);
end

% cross power flux density of every pair (m, n), integrated over the cross-section:
m = 1:Nk*Nw; n = partner(:).';
Imn = cell(gew.geom.nLay, 1);
for l = 1:gew.geom.nLay
    Nl = gew.geom.N(l);
    vL = reshape(v{l}, Nk*Nw, Nl, []);                 % [Nk*Nw x N x components]
    tL = reshape(T{l}(:,:,:,udof,x), Nk*Nw, Nl, []);   % traction T.ex
    Imn{l} = 1/4*sum(-conj(vL(n,:,:)).*tL(m,:,:) - vL(m,:,:).*conj(tL(n,:,:)), 3);
    if isPiezoelectric(gew)
        pL = reshape(phi{l}, Nk*Nw, Nl);
        jL = -1i*wn.*reshape(D{l}(:,:,:,x), Nk*Nw, Nl); % -i w D.ex
        Imn{l} = Imn{l} + 1/4*(pL(m,:).*conj(jL(n,:)) + conj(pL(n,:)).*jL(m,:));
    end
end
Pmn = reshape(GEWintegrate(gew, Imn, [], 2), Nk, Nw);

% missing partners:
Pmn(~found) = nan;
partner(~found) = nan;

end
