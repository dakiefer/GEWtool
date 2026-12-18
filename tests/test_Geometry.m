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
