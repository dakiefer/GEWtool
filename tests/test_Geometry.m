% Run with "runtests" or with "run"
%
% Tests the class Geometry.
%
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

% two layers of different polynomial order and three unknowns per node:
geom = Geometry([0 1 2]*1e-3, [8 12], [3 3]);

%% layerNodeCompOf: maps every free global DOF back to its layer, node and component
for gdof = 1:numel(geom.gdofFree)
    [l, n, u] = layerNodeCompOf(geom, gdof);
    assert(isscalar(l) && isscalar(n) && isscalar(u), 'l, n and u should be scalars.');
    assert(n >= 1 && n <= geom.N(l), 'Node number n out of range.');
    assert(u >= 1 && u <= geom.Nudof(l), 'Component number u out of range.');
    ldof = (u-1)*geom.N(l) + n; % local DOF in layer l
    assert(geom.gdofOfLay{l}(ldof) == geom.gdofFree(gdof), ...
        'layerNodeCompOf should map back to the same global DOF.');
end

%% layerNodeCompOf: with Dirichlet DOFs removed
geomD = geom;
geomD.gdofDBC = geom.gdofBC{1}(:,1).'; % clamp the bottom of layer 1
for gdof = 1:numel(geomD.gdofFree)
    [l, n, u] = layerNodeCompOf(geomD, gdof);
    ldof = (u-1)*geomD.N(l) + n; % local DOF in layer l
    assert(geomD.gdofOfLay{l}(ldof) == geomD.gdofFree(gdof), ...
        'layerNodeCompOf should map back to the same global DOF.');
end

%% polarizationAngleAt uses layerNodeCompOf: numeric DOF at the top equals 'top' for a bilayer
mat = Material('steel');
plate = Plate({mat, mat}, [0.5e-3 0.5e-3], [8 12]);
gew = plate.fullyCoupled;
dat = computeW(gew, [1 3]*1e3, 4);
gdofTop = find(gew.geom.gdofFree == gew.geom.gdofBC{2}(1,2)); % ux at the top node
gammaNum = polarizationAngleAt(dat, gdofTop);
gammaTop = polarizationAngleAt(dat, 'top');
assert(isequal(size(gammaNum), size(dat.k)), 'gamma should have the size of dat.k.');
assert(max(abs(gammaNum(:) - gammaTop(:))) < 1e-12, ...
    'Numeric DOF at the top should give the same angle as ''top''.');

%% gdofOfLay: interface shares the same components, also if the lower layer has more unknowns
% e.g., [3 2]: piezoelectric Lamb (ux, uz, phi) below elastic Lamb (ux, uz)
for Nudof = {[3 2], [2 3], [4 3], [3 4], [3 3]}
    g = Geometry([0 1 2]*1e-3, [4 5], Nudof{1});
    Nc = min(Nudof{1}); % number of shared unknowns: the displacements (and phi if both have it)
    assert(isequal(g.gdofBC{2}(1:Nc,1), g.gdofBC{1}(1:Nc,2)), ...
        'Bottom of layer 2 should share the DOFs of the same components at the top of layer 1.');
    gdofOnly1 = g.gdofBC{1}(Nc+1:end,2); % unknowns at the top of layer 1 that layer 2 does not have
    assert(~any(ismember(gdofOnly1, g.gdofOfLay{2})), 'Unshared unknowns should not be coupled to layer 2.');
    assert(g.Ndof == sum(Nudof{1}.*[4 5]) - Nc, 'Wrong total number of DOFs.');
end

%% gdofOfLay: piezoelectric-elastic bilayer (piezo, elastic) has the same 
% dispersion independent of the layer order as long as the piezo is rotated 
% by 180° about x (elastic, rotated piezo).
matP = MaterialPiezoelectric('aluminum_nitrate');
matPr = matP.rotateEuler(pi, 'x'); % rotate the frame by 180° about x
matS = MaterialIsotropic('steel');
h = [0.5e-3 0.5e-3]; N = [10 10];
k = linspace(0.5, 10, 8)/1e-3;
for pol = ["Lamb", "fullyCoupled"]
    gewA = Plate({matP, matS}, h, N).(pol);  % piezo below elastic
    gewB = Plate({matS, matPr}, h, N).(pol); % elastic below piezo
    datA = computeW(gewA, k, 6);
    datB = computeW(gewB, k, 6);
    dev = max(abs(datA.w(:) - datB.w(:))./abs(datA.w(:)));
    assert(dev < 1e-8, '%s: mirrored bilayers should have the same dispersion.', pol);
end

%% cached DOF maps: follow changes of Nudof, N and gdofDBC
zI = [0 1 2]*1e-3;
g = Geometry(zI, [8 12], [3 3]);
g.Nudof = [2 3];   % as done by Waveguide.polarization()
g.gdofDBC = [1 5]; % as done by Waveguide.addDOFtoDBC()
ref = Geometry(zI, [8 12], [2 3]); ref.gdofDBC = [1 5];
assert(isequal(g.gdofOfLay, ref.gdofOfLay) && isequal(g.ldofBC, ref.ldofBC) && ...
    isequal(g.gdofBC, ref.gdofBC) && g.Ndof == ref.Ndof && isequal(g.gdofFree, ref.gdofFree), ...
    'DOF maps should be updated after changing Nudof and gdofDBC.');
assert(isequal(g.gdofFree, setdiff(1:g.Ndof, [1 5])), 'gdofFree should exclude gdofDBC.');
g.N = [5 6]; g.gdofDBC = [];
ref = Geometry(zI, [5 6], [2 3]);
assert(isequal(g.gdofOfLay, ref.gdofOfLay) && g.Ndof == ref.Ndof && isequal(g.gdofFree, 1:ref.Ndof), ...
    'DOF maps should be updated after changing N.');

%% cached DOF maps: recomputed when loading from a file
g = Geometry([0 1 2]*1e-3, [8 12], [2 3]); g.gdofDBC = [1 5];
file = [tempname '.mat'];
save(file, 'g'); S = load(file); delete(file);
assert(isequal(S.g.gdofOfLay, g.gdofOfLay) && isequal(S.g.ldofBC, g.ldofBC) && ...
    isequal(S.g.gdofBC, g.gdofBC) && S.g.Ndof == g.Ndof && isequal(S.g.gdofFree, g.gdofFree), ...
    'DOF maps should be restored after loading.');

%% no Nudof given: DOF maps stay empty until Nudof is set
g = Geometry([0 1 2]*1e-3, [4 5]);
assert(isempty(g.Nudof) && isempty(g.gdofOfLay) && isempty(g.Ndof) && isempty(g.gdofFree), ...
    'Without Nudof, the DOF maps should be empty.');
g.Nudof = [3 3];
assert(g.Ndof == 3*(4+5) - 3, 'Wrong total number of DOFs after setting Nudof.');

%% waveguide: DOF maps are set up by the polarization
mat = Material('steel');
plate = Plate({mat, mat}, [0.5e-3 0.5e-3], [8 12]);
assert(isempty(plate.geom.Nudof) && isempty(plate.geom.gdofOfLay), ...
    'Before choosing a polarization, the DOF maps should be empty.');
gew = plate.Lamb;
assert(isequal(gew.geom.Nudof(:), [2; 2]) && gew.geom.Ndof == 2*(8+12) - 2, ...
    'Lamb waves should have two unknowns per node.');

%% polarization: same unknowns per layer keep the Dirichlet DOFs of a multilayer
% piezo (ux, uz, phi) below elastic (ux, uz): Nudof = [3 2]. The comparison
% must not depend on whether Nudof is stored as a row or a column.
matP = MaterialPiezoelectric('aluminum_nitrate');
matS = Material('steel');
plate = Plate({matP, matS}, [0.5e-3 0.5e-3], [8 12]);
gew = plate.Lamb;
gew.geom.Nudof = gew.geom.Nudof(:); % store as column
gew.geom.gdofDBC = 1; % fix one DOF
lastwarn('');
gew = gew.polarization([1 3], 0); % same polarization again
[~, id] = lastwarn;
assert(~strcmp(id, 'GEWTOOL:polarization:DBCconflict') && isequal(gew.geom.gdofDBC, 1), ...
    'Repeating the same polarization should keep the Dirichlet DOFs.');
