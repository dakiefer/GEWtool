function [u] = fieldComponents(dat)
% fieldComponents - restructure eigenvectors Psi into each of the field components. 
% Example: if Psi = [3*N x 1] is a vector containing ux, uy and uz components,
% then u = [N x 3] array where u(:,i) = ui. In practice we have eigenvectors at
% Nk wavenumbers with Nw frequencies. Then the above Psi is of size [Nk x Nw x 3*N], 
% while u is of size [Nk x Nw x N x 3]. The actual u returned by this function
% is a cell array with components for each layer. The ux displacements across
% the layer lind = 3 of the mode at kind = 5 and wind = 10 is
% >> u{lind}(kind,wind,:,1)
% 
% Usage: 
% > u = fieldComponents(dat);
% 
% Arguments: 
% - dat:    GEWdat object that stores the computed modes. 
%
% 2024 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, France

if ~isscalar(dat) % compute recursively for every waveguide problem in the vector "dat"
    u = arrayfun(@fieldComponents,dat,'UniformOutput',false); % apply to every object in the array "dat"
    return;
end

geom = dat.gew.geom; Psi = dat.Psi;
gdofOfLay = geom.gdofOfLay; N = geom.N; Nudof = geom.Nudof; gdofFree = geom.gdofFree;
indPsi = zeros(1, geom.Ndof);
indPsi(gdofFree) = 1:numel(gdofFree); % position of each global dof in Psi, 0 if fixed (Dirichlet-BC)

u = cell(geom.nLay, 1); % allocate 
for l = 1:geom.nLay
    ind = indPsi(gdofOfLay{l});
    if all(ind) % read directly from Psi: avoids copying all of Psi
        ulay = Psi(:,:,ind);
    else % fill in the fixed dofs with zeros
        ulay = zeros(dat.Nk, dat.Nw, numel(ind));
        ulay(:,:,ind > 0) = Psi(:,:,ind(ind > 0));
    end
    u{l} = reshape(ulay, [dat.Nk, dat.Nw, N(l), Nudof(l)]);
end

end
