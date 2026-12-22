% Test fixing degrees of freedom (homogeneous Dirichlet boundary conditions).
%
% fixGdof() removes degrees of freedom from the assembled matrices. The result needs
% to be the same as when specifying all of them with addDOFtoDBC() before assembling,
% no matter in how many calls they are fixed.
%
% Run using: runtests(). see also:
% https://fr.mathworks.com/help/matlab/matlab_prog/write-script-based-unit-tests.html
%
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

h = 1e-3;
N = 10;
k = [1; 3]/h;
mat = Material('steel');
matPz = MaterialPiezoelectric('aluminum_nitrate');

%% repeated calls: same matrices as when specified before assembling
newPlate = @() Plate({mat, Material('aluminum')}, [1 2]*h, [N N+2]);
gew = newPlate().Lamb;
gdof = [gew.geom.gdofBC{1}(:,1); gew.geom.gdofBC{2}(2,2)]; % clamp bottom, fix uz at top
ref = fixBeforeAssembling(newPlate(), gdof);
once = newPlate().Lamb; once.fixGdof(gdof);
rep = newPlate().Lamb;
for g = flip(gdof(:).') % one by one. In reversed order to test independence of the order
    rep.fixGdof(g);
end
assertSame(once, ref);
assertSame(rep, ref);
rep.fixGdof(gdof(1)); % already fixed: no effect
assertSame(rep, ref);
assert(size(ref.op.M, 1) == ref.geom.Ndof - numel(gdof), 'Wrong size of the matrices.');
dat = computeW(rep, k, 3); datRef = computeW(ref, k, 3);
assert(isequal(size(dat.Psi, 3), numel(rep.geom.gdofFree)) && isequal(dat.w, datRef.w), 'Wrong solutions.');

%% after LambS and LambA: some degrees of freedom are already fixed
% S/A waves do not decouple in this material. This is irrelevant for comparing the matrices.
clear cleanup % when rerun as a script: restore the state now instead of when overwriting "cleanup" below
warnStat = warning; % save state
warning('off', 'GEWTOOL:decouplesSA:matSym');
warning('off', 'GEWTOOL:symmetrizeGeometry:SAdecoupl');
cleanup = onCleanup(@() warning(warnStat)); % restore even if the test fails
for fam = {'LambS', 'LambA'}
    gew = Plate(matPz, h, N).(fam{1});
    fixedBefore = gew.geom.gdofDBC;
    gdofPhi = gew.geom.gdofBC{1}(3,2); % potential at the top
    gew.fixGdof(gdofPhi);
    ref = fixBeforeAssembling(Plate(matPz, h, N).symmetrizeGeometry, [fixedBefore, gdofPhi]);
    assertSame(gew, ref);
end

%% circumferential waves: scaling of the matrices is retained
gew = CylinderCircumferential(mat, [5 6]*h, N).Lamb;
op = gew.op; % value copy
gdof = gew.geom.gdofBC{1}(:,1); % clamp inner surface
for g = gdof(:).', gew.fixGdof(g); end
free = setdiff(1:gew.geom.Ndof, gdof);
for name = {'M', 'L0', 'L1', 'L2'}
    assert(isequal(gew.op.(name{1}), op.(name{1})(free,free)), 'Matrix %s is wrong.', name{1});
end

%% linearized problem: L1 is empty
gew = Plate(mat, h, N).Lamb;
gew.linearizeInK;
op = gew.op; gdof = gew.geom.gdofBC{1}(:,1);
for g = gdof(:).', gew.fixGdof(g); end
free = setdiff(1:gew.geom.Ndof, gdof);
assert(isempty(gew.op.L1), 'L1 should remain empty.');
for name = {'M', 'L0', 'L2'}
    assert(isequal(gew.op.(name{1}), op.(name{1})(free,free)), 'Matrix %s is wrong.', name{1});
end

%% wrong usage throws an error
gew = Plate(mat, h, N);
assert(strcmp(errorId(@() gew.fixGdof(1)), 'GEWTOOL:Waveguide:notassembled'), 'Should require assembled matrices.');
gew = gew.Lamb;
assert(strcmp(errorId(@() gew.fixGdof(gew.geom.Ndof + 1)), 'GEWTOOL:Waveguide:wrongGdof'), 'Should reject a nonexistent DOF.');
assert(strcmp(errorId(@() gew.fixGdof([1 2; 3 0])), 'GEWTOOL:Waveguide:wrongGdof'), 'Should reject a matrix with one nonexistent DOF.');
assert(isempty(gew.geom.gdofDBC), 'A rejected DOF should not be remembered.');


function gew = fixBeforeAssembling(gew, gdof)
    % fixBeforeAssembling - Reference: Lamb waves with all DOFs specified before assembling.
    udof = gew.udofLamb;
    gew.polarization(udof, 0);
    gew.addDOFtoDBC(gdof);
    gew.assembleLayers(udof, 0);
end

function assertSame(gew, ref)
    % assertSame - Compare the matrices and the lists of degrees of freedom.
    for name = {'M', 'L0', 'L1', 'L2'}
        assert(isequal(gew.op.(name{1}), ref.op.(name{1})), 'Matrix %s differs from the reference.', name{1});
    end
    assert(isequal(gew.geom.gdofDBC, ref.geom.gdofDBC), 'Different fixed DOFs.');
    assert(isequal(gew.geom.gdofFree, ref.geom.gdofFree), 'Different free DOFs.');
end

function id = errorId(fun)
    % errorId - Identifier of the error thrown by fun(), empty if there is none.
    id = '';
    try fun(); catch err, id = err.identifier; end
end
