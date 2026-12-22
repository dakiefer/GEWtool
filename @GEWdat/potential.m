function [phi] = potential(dat)
% POTENTIAL returns the electrostatic potential phi. 
% 
% Only piezoelectric layers have a potential. Zeros of appropriate size are 
% returned for all other layers.
% 
% Usage: 
% > phi = potential(dat);
% 
% Arguments: 
% - dat:    GEWdat object that stores the computed modes. 
%

if ~isscalar(dat) % compute recursively for every waveguide problem in the vector "gew"
    phi = arrayfun(@potential,dat,'UniformOutput',false); % apply to every object in the array "dat"
    return;
end

field = dat.u;
phi = cell(size(field));

dofPhi = length(dat.gew.udof)+1; % potentials are stored after all displacement components
for i = 1:length(phi) % for every layer
    if isa(dat.gew.lay{i}, 'LayerPlatePiezo') % extract potential
        phi{i} = field{i}(:,:,:,dofPhi);
    else % layer without potential -> set to zero
        phi{i} = zeros(size(field{i}, 1:3));
    end
end

end
