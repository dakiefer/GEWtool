function datN = normalizeComplex(dat)
% normalizeComplex - Normalize modes by their cross power flux.
%
% Scales the eigenvector of every mode m such that |Pmn| = 1, where n is the
% "partner" mode of m with kn = conj(km) at the same frequency, and Pmn is
% Auld's cross power flux through the cross-section (see crossPowerFlux, which
% also includes the electric contribution of piezoelectric waveguides).
% According to Auld's orthogonality relation, Pmn vanishes for all other pairs
% of modes at the same frequency (lossless waveguides). For propagating modes
% (real k) the partner is the mode itself and Pmm is the axial power flux, so
% that these modes are normalized as in normalizeReal. Evanescent and
% inhomogeneous modes (complex k) carry no power on their own and are
% normalized with their partner instead.
%
% Each mode is scaled independently by the positive real factor 1/sqrt(|Pmn|).
% The phase of the eigenvector and the sign (phase) of Pmn are kept: backward
% waves (phase and group velocity opposite) have Pmm = -1, complex modes have
% Pmn = exp(i*alpha) with some phase alpha.
%
% The partners can only be found among modes at the same frequency, i.e., for
% data computed with computeK (dat.atConst == "w"). Make sure to compute enough
% modes (nModes) such that the partner of every complex mode is included. If a
% partner is missing, a warning is issued and that mode is left unchanged.
% For other data (e.g., computeW), every mode is its own partner, and all modes
% are normalized as in normalizeReal (crossPowerFlux warns if complex (k, w)
% are found in that case).
%
% Note: The power flux of propagating modes vanishes at zero-group-velocity (ZGV)
% points and at cutoff frequencies (k = 0), because P = cg*E in lossless
% waveguides. The normalization factor then becomes very large or infinite.
% This is physically consistent (e.g., the excitability diverges), but
% numerically delicate. For piezoelectric plates with electrically open
% surfaces, the electric field outside of the plate is not taken into account.
%
% Usage:
% > datN = normalizeComplex(dat);
%
% Arguments:
% - dat:    GEWdat object (or array of objects) that stores the computed modes.
%
% Return value:
% - datN:   GEWdat object(s) with normalized eigenvectors. k and w are unchanged.
%
% Literature:
% B. A. Auld, Acoustic Fields and Waves in Solids, 2nd ed., vol. 2.
% Malabar: Krieger Publishing Company, 1990.
%
% See also: normalizeReal, crossPowerFlux, powerFluxAxial.
%
% 2022-2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

if ~isscalar(dat) % compute recursively for every waveguide problem in the vector "dat"
    datN = arrayfun(@normalizeComplex,dat); % apply to every object in the array "dat"
    return;
end

if isa(dat.gew,"CylinderCircumferential")
    warning('Circumferential waves do not support this function yet. The results will be wrong.');
end

% cross power flux Pmn between every mode m and its partner n:
[Pmn, ~, found] = crossPowerFlux(dat); % [Nk x Nw]
if any(~found(:))
    warning('GEWTOOL:normalizeComplex:noPartner', ...
        ['For %d mode(s), the partner mode with conjugate wavenumber is missing. ' ...
        'Compute more modes. I will proceed anyways and leave these modes unnormalized.'], ...
        nnz(~found));
end

% scale by a positive real factor: keeps the phase of the eigenvector and of Pmn
s = sqrt(abs(Pmn)); % [Nk x Nw]
s(~found | isnan(dat.k)) = 1; % leave modes without partner and masked entries unchanged
dat.Psi = dat.Psi./s; % Psi is [Nk x Nw x NgdofFree]
datN = dat;

end
