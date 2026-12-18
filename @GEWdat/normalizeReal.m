function datN = normalizeReal(dat)
% normalizeReal - Normalize propagating modes to unit power flux.
%
% Scales the eigenvector of every mode (k, w) such that the magnitude of its
% power flux becomes one, i.e., |P| = 1. Each mode is scaled independently by
% the positive real factor 1/sqrt(|P|). The phase of the eigenvector and the
% sign of the power flux are kept: backward waves (phase and group velocity
% opposite) carry P = -1 in the direction of the wave vector, as in Auld's
% convention Pmm = ±1.
%
% The normalization only depends on the mode at the point (k, w). It is,
% hence, equally valid for modes computed at constant wavenumber (computeW)
% and at constant frequency (computeK). At constant frequency, the normalized
% propagating modes are orthonormal with respect to the power flux (Auld's
% real orthogonality relation). At constant wavenumber, there is no such
% orthogonality between modes of different frequencies, but each mode is still
% normalized correctly.
%
% The power flux of a single mode is meaningful for propagating modes only,
% i.e., for real k and real w (lossless waveguides). If any (k, w) has a
% non-negligible imaginary part, a warning is issued and all modes are scaled
% as if they were real. Use normalizeComplex for complex modes.
%
% Note: The power flux vanishes at zero-group-velocity (ZGV) points and at
% cutoff frequencies (k = 0), because P = cg*E in lossless waveguides. The
% normalization factor then becomes very large or infinite. This is physically
% consistent (e.g., the excitability diverges), but numerically delicate.
%
% Usage:
% > datN = normalizeReal(dat);
%
% Arguments:
% - dat:    GEWdat object (or array of objects) that stores the computed modes.
%
% Return value:
% - datN:   GEWdat object(s) with eigenvectors normalized to |P| = 1. k and w
%           are unchanged.
%
% See also: normalizeComplex, powerFluxMag, powerFluxAxial, excitabilityLUS.
%
% 2022-2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

if ~isscalar(dat) % compute recursively for every waveguide problem in the vector "dat"
    datN = arrayfun(@normalizeReal,dat); % apply to every object in the array "dat"
    return;
end

% check for complex (k, w), ignoring NaN entries:
tol = 1e-10; % relative tolerance on the imaginary part
isCplx = @(x) any(abs(imag(x(:))) > tol*abs(x(:))); % NaN compares false
if isCplx(dat.k) || isCplx(dat.w)
    warning('GEWTOOL:normalizeReal:complex', ...
        ['Some modes have a complex wavenumber or frequency. Their power flux is not ' ...
        'a meaningful normalization (see normalizeComplex). I will proceed anyways ' ...
        'and treat them as if they were real.']);
end

P = powerFluxMag(dat); % power flux magnitude of each mode [Nk x Nw]

% scale by a positive real factor: keeps the phase and the sign of the power flux
dat.Psi = dat.Psi./sqrt(abs(P));
datN = dat;

end
