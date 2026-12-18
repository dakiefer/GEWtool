function datRed = extractModes(dat, indk, indw)
% EXTRACTMODES - Returns the data of the indicated modes (wavenumber-frequency). 
% 
% Usage: 
% > datRed = extractModes(dat, indk, indw);
% or
% > datRed = extractModes(dat, sel);
%
% Arguments: 
% - dat:   dispersion data structure as returned by the solver functions
% - indk:  vector that indexes the desired wavenumbers (first dimension in dat fields)
% - indw:  vector that indexes the desired frequencies (second dimension in dat fields)
% - sel:   logical array of same size as dat.k or vector with linear indices.
%          Only entire rows or entire columns are removed if possible, the remaining
%          undesired data points are set to NaN.
% 
% Return value: 
% - datRed:   dispersion data structure consistent to dat but reduced to the
%             desired modes. This means that datRed.k(i,j) == dat.k(i,j) is 
%             guaranteed if i and j are within bounds in both. datRed may
%             contain many nan values to accomodate for this. To remove these,
%             use compress().
% 
% 2024-2026 - Daniel A. Kiefer, Institut Langevin, CNRS, France

if ~isscalar(dat) % extract recursively for every waveguide problem in the vector "dat"
    extract = @(datObj) extractModes(datObj, indk, indw);
    datRed = arrayfun(extract,dat,'UniformOutput',true); % apply to every object in the array "dat"
    return;
end

if nargin < 3 
    if islogical(indk) && all(size(indk) == size(dat.k))
        sel = indk; 
    else % assume indk is a list of linear indices to keep.
        % We will actually keep entire rows and columns NaN remaining entries:
        sel = false(size(dat.k)); 
        sel(indk) = true; 
    end
    indw = any(sel,1);
    indk = any(sel,2);
    % overwrite with NaN, only necessary if the below cropping is not
    % sufficient, atConst="none" should run both if cases:
    if dat.atConst ~= "k" % at constant w or none
        if isreal(dat.k)
            dat.k(~sel) = nan; 
        else 
            dat.k(~sel) = nan + 1i*nan; 
        end
    end
    if dat.atConst ~= "w" % at constant k or none
        dat.w(~sel) = nan;
    end
end

% crop: 
k = dat.k(indk,indw); 
w = dat.w(indk,indw); 
if ~isempty(dat.Psi)
    Psi = dat.Psi(indk,indw,:);
else
    Psi = []; 
end

if isa(dat,'GEWdatLeaky')
    datRed = GEWdatLeaky(dat.gew, k, w, Psi); 
else
    datRed = GEWdat(dat.gew, k, w, Psi); 
end
datRed.atConst = dat.atConst; 

end
