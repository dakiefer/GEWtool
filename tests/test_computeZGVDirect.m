% test_computeZGVDirect - Tests computeZGVDirect.
% Run using: runtests()
%
% Computes the ZGV points of a coarsely discretized isotropic steel plate (Lamb
% waves, small matrices) with computeZGVDirect. Needs the MultiParEig toolbox;
% the test is skipped with a warning if it is not found.
%
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

mat = Material('steel');
h = 1e-3; % thickness in m
N = 6;    % number of discretization points (small matrices)
plate = Plate(mat, h, N);
gew = plate.Lamb;

%% ZGV results are at neither constant k nor constant w: atConst == "none"
if exist('multipareig', 'file') % computeZGVDirect needs the MultiParEig toolbox
    zgv = computeZGVDirect(gew);
    assert(isa(zgv, 'GEWdat'), 'Expected a GEWdat object.');
    assert(~isempty(zgv.k), 'Expected at least one ZGV point.');
    assert(zgv.atConst == "none", 'atConst should be "none" (neither k nor w were imposed).');
else
    warning('GEWTOOL:test_computeZGVDirect:noMultiParEig', ...
        'MultiParEig not found. Skipping the test of computeZGVDirect.');
end
