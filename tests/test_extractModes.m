% Run with "runtests" or with "run"
%
% Tests extractModes() with a logical selection that cannot be achieved by
% removing entire rows or columns. The unselected points must then be masked
% with NaN, depending on dat.atConst. Also tests arrays of GEWdat objects.
%
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

mat = Material('steel');
gew = Plate(mat, 1e-3, 6).Lamb;
k = [1 2; 3 4]*1e3;   % [Nk x Nw] in rad/m
w = [5 6; 7 8]*1e6;   % [Nk x Nw] in rad/s
sel = logical([1 0; 0 1]); % keeps all rows and columns, masks the off-diagonal

%% atConst "none": both k and w are masked
dat = GEWdat(gew, k, w);
dat.atConst = "none";
datRed = extractModes(dat, sel);
assert(isequal(size(datRed.k), [2 2]) && isequal(size(datRed.w), [2 2]), 'No row or column should be removed.');
assert(all(isnan(datRed.k(~sel))), 'k should be NaN at unselected points.');
assert(all(isnan(datRed.w(~sel))), 'w should be NaN at unselected points.');
assert(isequal(datRed.k(sel), k(sel)) && isequal(datRed.w(sel), w(sel)), 'Selected points should be unchanged.');
assert(datRed.atConst == "none", 'atConst should be kept.');

%% atConst "k": only w is masked
dat = GEWdat(gew, k(:,1), w);
assert(dat.atConst == "k");
datRed = extractModes(dat, sel);
assert(all(isnan(datRed.w(~sel))), 'w should be NaN at unselected points.');
assert(~any(isnan(datRed.k(:))), 'k should not be masked at constant k.');

%% atConst "w": only k is masked
dat = GEWdat(gew, k, w(1,:));
assert(dat.atConst == "w");
datRed = extractModes(dat, sel);
assert(all(isnan(datRed.k(~sel))), 'k should be NaN at unselected points.');
assert(~any(isnan(datRed.w(:))), 'w should not be masked at constant w.');

%% array of GEWdat objects: same sel (logical or linear indices) for all
dat = [GEWdat(gew, k(:,1), w), GEWdat(gew, k(:,1), 2*w)];
datLog = extractModes(dat, sel);
datLin = extractModes(dat, find(sel));
assert(isequal(size(datLog), size(dat)) && isequal(size(datLin), size(dat)), 'One result per object is expected.');
for i = 1:numel(dat)
    ref = extractModes(dat(i), sel); % scalar call
    assert(isequaln(datLog(i).k, ref.k) && isequaln(datLog(i).w, ref.w), 'Logical sel: array and scalar calls should agree.');
    assert(isequaln(datLin(i).k, ref.k) && isequaln(datLin(i).w, ref.w), 'Linear indices: array and scalar calls should agree.');
end

%% array of GEWdat objects of different sizes: indk, indw work, logical sel throws an error
dat = [GEWdat(gew, k(:,1), w), GEWdat(gew, k(:,1), [w, 2*w])];
datRed = extractModes(dat, 2, 1:2);
for i = 1:numel(dat)
    assert(isequal(datRed(i).w, dat(i).w(2,1:2)), 'The indicated modes should be extracted.');
end
errId = '';
try
    extractModes(dat, sel);
catch err
    errId = err.identifier;
end
assert(strcmp(errId, 'GEWTOOL:extractModes:sizeMismatch'), 'Logical sel should throw an error for different sizes.');
