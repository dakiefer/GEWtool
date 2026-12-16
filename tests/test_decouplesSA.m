% Run using: runtests()
% Test the decoupling of symmetric and antisymmetric waves: the reflection
% symmetry of materials (isInvariantOnReflection, decouplesSA) and the symmetry
% of the layered structure (Layer.eq, Plate.decouplesSA).
%
% see also:
% https://fr.mathworks.com/help/matlab/matlab_prog/write-script-based-unit-tests.html
%
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

steel = Material('steel');
C15 = 10e9; % coupling of in-plane and normal components, in Pa

%% isotropic material is invariant on reflection
assert(steel.isInvariantOnReflection(3));
assert(steel.decouplesSA);

%% monoclinic material is not invariant on reflection (positive C15)
C = steel.C; C(1,5) = C15; C(5,1) = C15;
mat = Material('monoclinic', C, steel.rho);
assert(~mat.isInvariantOnReflection(3));
assert(~mat.decouplesSA);

%% monoclinic material is not invariant on reflection (negative C15)
% reflection z -> -z flips the sign of C15. The test must not depend on the sign.
C = steel.C; C(1,5) = -C15; C(5,1) = -C15;
mat = Material('monoclinic', C, steel.rho);
assert(~mat.isInvariantOnReflection(3));
assert(~mat.decouplesSA);

%% piezoelectric material: negative stiffness coupling
% E(1,6) = e112 is invariant on reflection z -> -z, i.e., only C15 breaks the symmetry.
s.name = 'monoclinic'; s.rho = steel.rho; s.epsr = 5;
s.C = steel.C; s.C(1,5) = -C15; s.C(5,1) = -C15;
s.E = zeros(3,6); s.E(1,6) = 1; % in C/m²
mat = MaterialPiezoelectric(s);
assert(~mat.isInvariantOnReflection(3));
assert(~mat.decouplesSA);

%% piezoelectric material without piezoelectric coupling
s.name = 'uncoupled'; s.rho = steel.rho; s.epsr = 5;
s.C = steel.C; % isotropic stiffness, no field "E": no piezoelectric coupling
mat = MaterialPiezoelectric(s);
assert(mat.isInvariantOnReflection(3));
assert(mat.decouplesSA);

%% layers of the same material are equal only if equally thick
plate = Plate([steel steel], [1e-3 2e-3], [10 10]); % thicknesses
assert(~(plate.lay{1} == plate.lay{2}));
assert(~(plate.lay{2} == plate.lay{1}));
assert(plate.lay{1} == plate.lay{1});
plate = Plate([steel steel], [1e-3 1e-3], [10 10]);
assert(plate.lay{1} == plate.lay{2});

%% bilayer of unequal thickness is not symmetric
% Plate.decouplesSA throws an error if the layered structure is not symmetric.
for hs = {[1e-3 2e-3], [2e-3 1e-3]}
    plate = Plate([steel steel], hs{1}, [10 10]);
    try
        plate.decouplesSA;
        isSym = true;
    catch err
        assert(strcmp(err.identifier, 'GEWTOOL:decouplesSA:laySym'));
        isSym = false;
    end
    assert(~isSym);
end

%% symmetric trilayer decouples
plate = Plate([steel Material('aluminum') steel], [1e-3 2e-3 1e-3], [10 10 10]);
assert(plate.decouplesSA);
