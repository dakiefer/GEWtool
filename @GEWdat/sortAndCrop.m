function datRet = sortAndCrop(dat)
% sortAndCrop - Sort modes by increasing eigenvalue.
% 
% Usage: 
% > datRet = sortAndCrop(dat);
%
% Arguments: 
% - dat:   dispersion data object as returned by the solver functions
% 
% Return value: 
% - datRet:   dispersion data object, reordered. 
% 
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, France

if ~isscalar(dat) % extract recursively for every waveguide problem in the vector "dat"
    fun = @(datObj) sortAndCrop(datObj);
    datRet = arrayfun(fun,dat,'UniformOutput',true); % apply to every object in the array "dat"
    return;
end

if dat.atConst == "k" % sort frequencies
    k = dat.k(:,1); 

    % sort w:
    [w, ind] = sort(dat.w,2); 

    % find linear indices to sort Psi according to w:
    [n,m] = size(dat.w);
    rows = repmat((1:n).', 1, m); 
    lin = rows + (ind-1)*n;  % linear indices for sorting (also Psi later on)

    % crop w:
    indw = ~all(isnan(w),1);
    indk = true(size(k)); % keep all
    w = w(indk,indw); % crop trailing NaN entries
elseif dat.atConst == "w" % sort wavenumbers
    w = dat.w(1,:); 

    % find sort indices in k:
    sortAccuracy = 1e6; % multiple modes with same magnitude up to numerical precision
    khRounded = round(dat.k*dat.gew.np.h0*sortAccuracy)/sortAccuracy; % sort on digits with sufficient presition only
    [~, ind] = sort(khRounded,1,'ComparisonMethod','abs'); % sort by real part, 
    
    % sort k to ind:
    [n,m] = size(dat.k);
    cols = repmat(1:m, n, 1);
    lin = ind + (cols-1)*n;  % linear indices for sorting (also Psi later on)
    k = dat.k(lin);
    
    % crop:
    indk = ~all(isnan(k),2);
    indw = true(size(w)); % keep all
    k = k(indk,indw); % crop trailing NaN entries
else
    warning('GEWtool:sortAndCrop','I do not know how to sort this data. Not doing anything.')
    datRet = dat;
    return;
end

if ~isempty(dat.Psi)
    p = size(dat.Psi,3);
    Y = reshape(dat.Psi, n*m, p);
    Psi = reshape(Y(lin(:), :), n, m, p);
    Psi = Psi(indk,indw,:); % crop trailing NaN entries
else 
    Psi = []; 
end

if isa(dat,'GEWdatLeaky')
    datRet = GEWdatLeaky(dat.gew, k, w, Psi); 
else
    datRet = GEWdat(dat.gew, k, w, Psi); 
end
datRet.atConst = dat.atConst;

end
