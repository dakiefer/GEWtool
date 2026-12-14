function datTraced = traceModes(dat)
% traceModes - reorder modes such that the eigenvalues change smoothly.
% 
% This will enable you to plot the complex wavenumber spectrum as curves for
% each mode, e.g., 
% >> plot3(real(datTraced.k.'), imag(datTraced.k.'), datTraced.w.', '-'); 
% 
% If you find unexpected results, increase nModes and N. 
% 
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

if ~isscalar(dat) % extract recursively for every waveguide problem in the vector "dat"
    fun = @(datObj) traceModes(datObj);
    datTraced = arrayfun(fun,dat,'UniformOutput',true); % apply to every object in the array "dat"
    return;
end

try
    [kk, ind] = reorderByProximity(dat.k); % matches the modes such that the wavenumbers change as little as possible with frequency
catch exception
    warning('I was not able to re-order modes by proximity (tracing). Modes will be unordered.')
    return;
end

% reorder frequencies in the same way as k:
ww = dat.w;
for i = 1:size(ww,2), ww(:,i) = ww(ind(:,i),i); end % same ordering as wavenumbers

% reorder eigenvectors in the same way as k:
if ~isempty(dat.Psi) % vectorized sort of Psi
    [n,m,p] = size(dat.Psi);
    lin = ind + (0:m-1)*n;  % n x m -> linear indices per column
    Psi = reshape(dat.Psi, n*m, p); % (n*m) x p
    Psi = reshape(Psi(lin(:), :), n, m, p); 
else 
    Psi = []; 
end

% return value:
if isa(dat,"GEWdatLeaky")
    datTraced = GEWdatLeaky(dat.gew,kk,ww,Psi); % note: dat.beta is extracted from Psi -> we are all good
else
    datTraced = GEWdat(dat.gew,kk,ww,Psi);
end
datTraced.atConst = dat.atConst; 

end