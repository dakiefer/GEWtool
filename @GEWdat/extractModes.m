function datRed = extractModes(dat, varargin)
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
% - datRed:   dispersion data structure reduced to the desired modes such that
%             datRed.k = dat.k(indk,indw) and similar for all other fields. The
%             argument sel is first converted into (indk,indw) and additionally
%             sets entries in these rows/columns that have not been requested to
%             NaN.
% 
% datRed may contain many NaN values. For data at constant k or w, sortAndCrop() 
% re-sorts the modes and removes rows/columns that contain only NaN.
% 
% See also sortAndCrop.
% 
% 2024-2026 - Daniel A. Kiefer, Institut Langevin, CNRS, France

if ~isscalar(dat) % extract recursively for every waveguide problem in the vector "dat"
    if islogical(varargin{1}) && ~all(arrayfun(@(d) isequal(size(d.k), size(dat(1).k)), dat))
        error('GEWTOOL:extractModes:sizeMismatch', 'All objects in dat must have the same size [Nk x Nw] when indexing with logical indices.');
    end
    datRed = arrayfun(@(d) extractModes(d, varargin{:}), dat); % apply to every object in the array "dat"
    return;
end

% extract arguments:
indk = varargin{1}; % or sel
if nargin == 3, indw = varargin{2}; end

% sel-argument was provided:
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
    % sufficient, atConst="none" should run both if-cases:
    if dat.atConst == "w" || dat.atConst == "none"
        if isreal(dat.k)
            dat.k(~sel) = nan; 
        else 
            dat.k(~sel) = nan + 1i*nan; 
        end
    end
    if dat.atConst == "k" || dat.atConst == "none" % at constant k or none
        if isreal(dat.w)
            dat.w(~sel) = nan;
        else
            dat.w(~sel) = nan + 1i*nan; 
        end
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
