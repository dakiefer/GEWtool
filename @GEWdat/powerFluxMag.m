function [Pmag] = powerFluxMag(dat)
% powerFluxMag - Power flux magnitude.
%
% Computes the magnitude of the power flux vectors P. In a plate, the power flux
% vector P might lie in any direction within the plane of the plate.
% 
% Usage: 
% > Pmag = powerFluxMag(dat);
% 
% Arguments: 
% - dat:    GEWdat object that stores the computed modes. 
%
% See also: powerFlux, powerFluxAxial, powerFluxTransverse
% 
% 2022-2026 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, France

if ~isscalar(dat) % compute recursively for every waveguide problem in the vector "gew"
    Pmag = arrayfun(@powerFluxMag,dat,'UniformOutput',false); % apply to every object in the array "dat"
    return;
end

if isa(dat.gew,"CylinderCircumferential")
    warning('Circumferential waves do not support this function yet. The results will be wrong.');
end

Px = powerFluxAxial(dat);
Py = powerFluxTransverse(dat); 
Pmag  = sqrt(Px.^2 + Py.^2); 

end
