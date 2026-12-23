
mat = MaterialIsotropic('steel');   % load from database (or create your own)
h = 1e-3;                        % thickness in m
k = linspace(1e-2, 12, 20)/h;   % wavenumbers to solve for
nModes = 4; 

N1 = 7;
plate1 = Plate([mat mat mat], h/3, N1); 
gew1 = plate1.Lamb; 

N2 = 8;
plate2 = Plate([mat mat], h/2, N2);
gew2 = plate2.Lamb;

gew = [gew1 gew2]; 
dat = computeW(gew, k, nModes);
w0 = 2*pi*gew1.np.fh0/gew1.np.h0; 

i = 1; % gew(i) will be used for scalar tests 

if exist('show','var') && show 
    figure(1); clf; hold on
    plot(dat(1).k/1e3, dat(1).w/2/pi/1e6,'*','SeriesIndex',1,'DisplayName','bi-layer');
    plot(dat(2).k/1e3, dat(2).w/2/pi/1e6,'r.','SeriesIndex',2,'DisplayName','tri-layer');
    ylim([0, dat(1).w(end,1)/2/pi/1e6*1.1]); 
    xlabel('wavenumber k in rad/mm'), ylabel('frequency f in MHz')
    legend(legendUnq, 'Location', 'southeast')
end

% define list of functions and properties: 
% each row is a test consisting of 
% %         function Handle,     integral qty?,  number of field components, args }
funcList = {
            @energyDensityElastic,      false,      1,      {}; 
            @energyDensityKinetic,      false,      1,      {}; 
            @energyElastic,             true,       1,      {}; 
            @energyKinetic,             true,       1,      {}; 
            @energyTotal,               true,       1,      {}; 
            @energyVel,                 true,       1,      {}; 
            @energyVelAxial,            true,       1,      {}; 
            @energyVelMag,              true,       1,      {}; 
            @energyVelTransverse,       true,       1,      {}; 
            @energyVelVec,              true,       2,      {}; 
            @excitabilityLUS,           true,       1,      {'top'};
            @groupVel,                  true,       1,      {};
            @groupVelAxial,             true,       1,      {}; 
            @powerFlux,                 true,       2,      {};
            @powerFluxAxial,            true,       1,      {};
            @powerFluxMag,              true,       1,      {};
            @powerFluxTransverse,       true,       1,      {};
            @poyntingVec,               false,      2,      {};
            @poyntingVecAxial,          false,      1,      {};
            @poyntingVecTransverse,     false,      1,      {};
            @strain,                    false,    [2 2],    {};
            @stress,                    false,    [2 2],    {};
            @fieldComponents,           false,      2,      {}; 
            @velocity,                  false,      2,      {};
            };  

%% two problems - same result
err = abs(dat(1).w - dat(2).w)/w0; 
if exist('show','var') && show  
    errMax = max(err(:))
end
assert(max(err(:)) < 1e-6);

%% test list of functions 
pass = false(1,size(funcList,1));
for j = 1:size(funcList,1) 
    pass(j) = testFunction(dat, funcList{j,:});
end
if any(~pass)
    fHandles = funcList(~pass,1);
    str = 'The following functions failed:\n'; 
    for j = 1:length(fHandles)
        str = [str, char(fHandles{j}), '()\n']; 
    end
    fprintf(2,str)
    error('GEWTOOL/GEWdat', str);
else
    disp('All functions computed correctly. Testing some extra functions in the following.')
end

%% eigenVecs()
% Check behavior of scalar input:
result = eigenVecs(gew(i), dat(i).u);
% Check that the size is correct: 
% Two layers with N1 nodes = 2*N1-1 distinct nodes. Lamb waves with 2*(2*N1-1)
% unknowns.
sz = [length(k), nModes, (gew(i).geom.nLay*gew(i).geom.N(i)-(gew(i).geom.nLay-1))*2]; % expected size
validateattributes(result, {'numeric'}, {'3d', 'size', sz})  
% Check multiple Waveguide input: 
result = eigenVecs(gew, {dat.u}); % pass u as cell array for each gew(i) 
validateattributes(result, {'cell'}, {'vector', 'numel', length(gew)})  

%% extractModes()
indk = 3:5; 
indw = 2; 
result = extractModes(dat(i), indk, indw); 
assert(result.Nk == length(indk))
assert(result.Nw == length(indw))
validateattributes(result.Psi, {'numeric'}, {'size', [length(indk), length(indw), size(dat(i).Psi,3)]})
result = extractModes(dat, indk, indw); 
for j = 1:length(gew)
    assert(result(j).Nk == length(indk))
    assert(result(j).Nw == length(indw))
    validateattributes(result(j).Psi, {'numeric'}, {'size', [length(indk), length(indw), size(dat(j).Psi,3)]})
end

%% normalizeReal()
% scalar input: every mode carries unit power flux afterwards
datN = normalizeReal(dat(i));
assert(isequal(datN.k, dat(i).k) && isequal(datN.w, dat(i).w), 'k and w should be unchanged.');
P = powerFluxMag(datN);
assert(max(abs(P(:) - 1)) < 1e-10, 'Modes should have unit power flux.');
% vector input:
datN = normalizeReal(dat);
for j = 1:length(gew)
    P = powerFluxMag(datN(j));
    assert(max(abs(P(:) - 1)) < 1e-10, 'Modes should have unit power flux.');
end
% at constant frequency, just above the S1 ZGV point: one mode is a backward wave
zgv = computeZGV(gew(i), dat(i));
datK = computeK(gew(i), zgv.w(1)*1.001, 16); % 10 propagating (±k) and 6 complex modes
isReal = abs(imag(datK.k)) < 1e-10*abs(datK.k); % propagating modes
clear cleanup % when rerun as a script: restore the state now instead of when overwriting "cleanup" below
warnStat = warning('off', 'GEWTOOL:normalizeReal:complex'); % issued on purpose: do not display, lastwarn still registers it
cleanup = onCleanup(@() warning(warnStat)); % restore even if the test fails
lastwarn('');
datKN = normalizeReal(datK); % also contains complex modes
[~, id] = lastwarn;
assert(strcmp(id, 'GEWTOOL:normalizeReal:complex'), 'Complex modes should give a warning.');
Px = real(powerFluxAxial(datK));   % Lamb waves: no transverse power flux
PxN = real(powerFluxAxial(datKN));
assert(any(Px(isReal & real(datK.k) > 0) < 0), 'Test setup: there should be a backward wave.');
assert(max(abs(abs(PxN(isReal)) - 1)) < 1e-8, 'Real modes should have unit power flux.');
assert(isequal(sign(PxN(isReal)), sign(Px(isReal))), 'The sign of the power flux should be kept.');
% only the real modes: no warning
datR = extractModes(datK, find(isReal));
lastwarn('');
normalizeReal(datR);
[~, id] = lastwarn;
assert(isempty(id), 'Real modes should not give a warning.');

%% normalizeComplex()
% at constant frequency, just above the S1 ZGV point: propagating modes (one is a
% backward wave) and complex modes with their conjugate partners
zgv = computeZGV(gew(i), dat(i));
datK = computeK(gew(i), zgv.w(1)*1.001, 14); % 10 propagating (±k) and a quartet of complex modes
kK = datK.k;
isReal = abs(imag(kK)) < 1e-10*abs(kK);
isPartner = abs(kK - conj(kK.')) < 1e-8*abs(kK); % isPartner(m,n): km = conj(kn)
lastwarn('');
datKN = normalizeComplex(datK);
[~, id] = lastwarn;
assert(isempty(id), 'All partners are present: there should be no warning.');
assert(isequal(datKN.k, datK.k) && isequal(datKN.w, datK.w), 'k and w should be unchanged.');
P = zeros(numel(kK)); % cross power flux of all pairs (m, n)
for n = 1:numel(kK)
    P(:,n) = crossPowerFlux(datKN, n*ones(size(kK)));
end
assert(max(abs(abs(P(isPartner)) - 1)) < 1e-8, 'Partner modes should have unit cross power flux.');
assert(max(abs(P(~isPartner))) < 1e-8, 'Modes should be orthogonal to all but their partner.');
% propagating modes: same as normalizeReal, including the sign of the power flux
Px = real(powerFluxAxial(datK));
PxN = real(powerFluxAxial(datKN));
assert(max(abs(abs(PxN(isReal)) - 1)) < 1e-8, 'Real modes should have unit power flux.');
assert(isequal(sign(PxN(isReal)), sign(Px(isReal))), 'The sign of the power flux should be kept.');
% missing partner of a complex mode: warning, mode stays unchanged
datK11 = computeK(gew(i), zgv.w(1)*1.001, 11); % the 11th mode is complex without partner
clear cleanup % when rerun as a script: restore the state now instead of when overwriting "cleanup" below
warnStat = warning('off', 'GEWTOOL:normalizeComplex:noPartner'); % issued on purpose: do not display, lastwarn still registers it
cleanup = onCleanup(@() warning(warnStat)); % restore even if the test fails
lastwarn('');
datK11N = normalizeComplex(datK11);
[~, id] = lastwarn;
assert(strcmp(id, 'GEWTOOL:normalizeComplex:noPartner'), 'A missing partner should give a warning.');
assert(isequal(datK11N.Psi(11,:,:), datK11.Psi(11,:,:)), 'A mode without partner should stay unchanged.');
% at constant wavenumber (lossless): same result as normalizeReal
datN = normalizeComplex(dat(i));
datR = normalizeReal(dat(i));
assert(max(abs(datN.Psi(:) - datR.Psi(:))) < 1e-10*max(abs(datR.Psi(:))), ...
    'At constant wavenumber, normalizeComplex should equal normalizeReal.');

%% normalizeComplex(): piezoelectric plate with electric power flux
matP = MaterialPiezoelectric('aluminum_nitrate');
gewP = Plate(matP, 1e-3, 10).Lamb;
gewP = gewP.fixGdof(gewP.geom.gdofBC{1}(3,:)); % electrically closed (potential is the 3rd unknown)
datP = computeK(gewP, 2*pi*3e6, 12);
datPN = normalizeComplex(datP);
kP = datP.k;
isRealP = abs(imag(kP)) < 1e-10*abs(kP);
PxN = real(powerFluxAxial(datPN)); % includes the electric power flux
assert(max(abs(abs(PxN(isRealP)) - 1)) < 1e-8, 'Real piezoelectric modes should have unit power flux.');

%% crossPowerFlux(): partners, missing partners and orthogonality (piezoelectric)
matP = MaterialPiezoelectric('aluminum_nitrate');
gewP = Plate(matP, 1e-3, 10).fullyCoupled;
gewP = gewP.fixGdof(gewP.geom.gdofBC{1}(4,:)); % electrically closed (potential is the 4th unknown)
w1 = 2*pi*3e6;
datP = computeK(gewP, w1, 18); % complete pairs and quartets of complex modes
kP = datP.k;
[Pmn, partner, found] = crossPowerFlux(datP);
assert(isequal(size(Pmn), size(kP)) && isequal(size(partner), size(kP)), 'Outputs should have the size of dat.k.');
assert(all(found), 'All partners should be found.');
assert(max(abs(kP(partner) - conj(kP))) < 1e-10*max(abs(kP)), 'Partners should have conjugate wavenumbers.');
isRealP = abs(imag(kP)) < 1e-10*abs(kP);
Px = powerFluxAxial(datP); % includes the electric power flux
assert(max(abs(Pmn(isRealP) - Px(isRealP))) < 1e-10*max(abs(Px(isRealP))), 'Pmm should be the axial power flux.');
% orthogonality of all pairs (m, n) at the same frequency (Auld):
isPartner = abs(kP - conj(kP.')) < 1e-8*abs(kP);
P = zeros(numel(kP));
for n = 1:numel(kP)
    P(:,n) = crossPowerFlux(datP, n*ones(size(kP)));
end
assert(max(abs(P(~isPartner))) < 1e-8*max(abs(P(isPartner))), 'Modes should be orthogonal to all but their partner.');
% missing partner: found is false, Pmn and partner are NaN
Np = find(~isRealP, 1); % first complex mode: its partner follows later
datP1 = computeK(gewP, w1, Np);
[Pmn1, partner1, found1] = crossPowerFlux(datP1);
assert(~found1(end) && isnan(Pmn1(end)) && isnan(partner1(end)), 'A missing partner should be marked.');


%% 
% clear dd; 
% clc
% dd = excitabilityLUS(dat,'top')
% dd{1}

function pass = testFunction(dat, fHandle, integr, nComponents, args)
    fprintf('testing function %s()\n', char(fHandle));
    % test computation on a single GEWdat object:
    i = 1; % test on this one
    pass = true; 
    try
        result = fHandle(dat(i), args{:}); 
        if integr
            validateIntegral(result, dat(i), nComponents); 
        else
            validateContinuous(result, dat(i), nComponents); 
        end
        % test computation on a vector of GEWdat objects:
        result = fHandle(dat, args{:}); 
        if integr
            validateIntegral(result, dat, nComponents); 
        else 
            validateContinuous(result, dat, nComponents); 
        end
    catch
        pass = false; 
    end
end

function validateIntegral(result, dat, ndims)
    i = 1; % only test the i-th waveguide problem dat(i)
    if isscalar(dat)
        validateattributes(result, {'numeric'}, {'size', [dat.Nk, dat.Nw, ndims]})
    else 
        validateattributes(result, {'cell'}, {'vector', 'numel', length(dat)})
        validateattributes(result{i}, {'numeric'}, {'size', [dat(i).Nk, dat(i).Nw, ndims]})
    end
end

function validateContinuous(result, dat, ndims)
    i = 1; % only test the i-th waveguide problem dat(i)
    if isscalar(dat)
        validateattributes(result, {'cell'}, {'vector', 'numel', dat.gew.geom.nLay})
        validateattributes(result{1}, {'numeric'}, {'size', [dat.Nk, dat.Nw, dat.gew.geom.N(1), ndims]})
    else 
        validateattributes(result, {'cell'}, {'vector', 'numel', length(dat)})
        validateattributes(result{i}, {'cell'}, {'vector', 'numel', dat(i).gew.geom.nLay})
        validateattributes(result{i}{1}, {'numeric'}, {'size', [dat(i).Nk, dat(i).Nw, dat(i).gew.geom.N(1), ndims]})
    end
end