% Test the field computations for plates that mix piezoelectric and elastic layers.
%
% Only the piezoelectric layers have an electric potential. The energy velocity is
% compared to the group velocity, and the elastic + electric energy to the kinetic
% energy. Both need to be identical for nondissipative waveguides.
%
% Only electrically closed outer surfaces (fixed potential) are tested. Open ones
% have an electrical field outside the plate. Energy balance over the plate alone
% is, hence, not sufficient.
%
% Run using: runtests(). see also:
% https://fr.mathworks.com/help/matlab/matlab_prog/write-script-based-unit-tests.html
%
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

el = Material('steel');
pz = MaterialPiezoelectric('lithium_niobate');
h = 1e-3;
k = [1; 3; 6]/h;
nModes = 4;
tol = 1e-8;

%% piezoelectric layer first
checkPlate({pz, el}, [1 2]*h, [12 14], k, nModes, tol);

%% elastic layer first
checkPlate({el, pz}, [2 1]*h, [14 12], k, nModes, tol);

%% elastic layer between piezoelectric layers
checkPlate({pz, el, pz}, [1 1 1]*h, [12 14 10], k, nModes, tol);

%% piezoelectric layer between elastic layers
checkPlate({el, pz, el}, [1 1 1]*h, [14 12 10], k, nModes, tol);

%% elastic plate: zero potential on every layer
dat = computeW(Plate({el, Material('aluminum')}, [1 1]*h, [10 12]).Lamb, k, nModes);
phi = potential(dat);
assert(isequal(phi, {zeros(3, nModes, 10); zeros(3, nModes, 12)}), 'The potential should be zero.');


function checkPlate(mats, hs, Ns, k, nModes, tol)
    % checkPlate - Compare potentials, energies and velocities for all polarizations.
    maxRel = @(a, b) max(abs(a(:) - b(:)))/max(abs(b(:))); % relative deviation
    warnStat = warning('off', 'all'); % Lamb and SH waves do not decouple
    cleanup = onCleanup(@() warning(warnStat));
    isPz = cellfun(@(m) isa(m, 'MaterialPiezoelectric'), mats);
    for fam = {'fullyCoupled', 'Lamb', 'sh'}
        gew = Plate(mats, hs, Ns).(fam{1});
        dofPhi = length(gew.udof) + 1;
        gdof = []; % potential at the outer surfaces -> closed boundary conditions!
        if isPz(1),   gdof(end+1) = gew.geom.gdofBC{1}(dofPhi,1);   end %#ok<AGROW>
        if isPz(end), gdof(end+1) = gew.geom.gdofBC{end}(dofPhi,2); end %#ok<AGROW>
        gew = gew.fixGdof(gdof); % fix all in one call
        dat = computeW(gew, k, nModes);
        u = dat.u; phi = potential(dat);
        for l = 1:length(mats)
            assert(isequal(size(phi{l}), [length(k), nModes, Ns(l)]), 'Wrong size of the potential.');
            if isPz(l)
                assert(isequal(phi{l}, u{l}(:,:,:,dofPhi)) && any(phi{l}(:)), 'Wrong potential.');
            else
                assert(~any(phi{l}(:)), 'The potential should be zero in elastic layers.');
            end
        end
        assert(maxRel(energyElastic(dat) + energyElectric(dat), energyKinetic(dat)) < tol, 'No equipartition of energy.');
        assert(maxRel(energyVelAxial(dat), groupVelAxial(dat)) < tol, 'Energy velocity should be equal to the group velocity.');
    end
end
