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
