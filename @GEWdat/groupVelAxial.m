function [cg] = groupVelAxial(dat)
% groupVelAxial - Group velocity component cg_x = dw/dk along the wave vector k.
% 
% The axial group velocity is computed based on the eigenvectors. No explicit
% differntiation of the solutions is performed, i.e., the accuracy is
% independent of the discretization of your k-w axes and the computation is
% performed for every single mode independently. 
% 
% The group velocity is only meaningul for nondissipative waveguides. In a more
% general setting, you can compute the energy velocity, which for the
% nondissipative case is identical to the group velocity.
% 
% Usage: 
% > cgx = groupVelAxial(dat);
% 
% Arguments: 
% - dat:    GEWdat object that stores the computed modes. 
%
% See also: energyVel, energyVelVec.
% 
% 2022-2026 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, France

if ~isscalar(dat) % compute recursively for every waveguide problem in the vector "dat"
    cg = arrayfun(@groupVelAxial,dat,'UniformOutput',false); % apply to every object in the array "dat"
    return;
end

gew = dat.gew;
if gew.isDissipative
    warning('GEWTOOL:groupVel:dissipative', ...
        'The waveguide is dissipative and the group velocity is not meaningful. You should compute the energy velocity instead. I will proceed anyways.');
end
if any(~isreal(dat.k))
    warning('GEWTOOL:groupVel:complex', ...
        'The group velocity of modes with complex wavenumbers is meaningless, use energyVelAxial() instead. I will proceed anyways and real modes will yield a meaningful group velocity.');
end
M = gew.op.M; % mass matrix 
L2 = gew.op.L2; % stiffness matrix in k^2
L1 = gew.op.L1; % stiffness matrix in k
w = dat.w/gew.np.fh0*gew.np.h0; % normalize frequency like the above operators
k = dat.k*gew.np.h0; % wavenumbers
P = reshape(dat.Psi, numel(k), []).'; % eigenvectors as columns: [Ndof x Nk*Nw]

% cg = Psi'*(2k L2 - i L1)*Psi / (2w Psi'*M*Psi) for every mode. Apply each
% matrix once to all eigenvectors instead of forming 2k L2 - i L1 for every
% mode, which would cost O(Ndof^2) memory traffic per mode:
PL2P = sum(conj(P).*(L2*P), 1); % Psi'*L2*Psi for every mode [1 x Nk*Nw]
PL1P = sum(conj(P).*(L1*P), 1); % Psi'*L1*Psi for every mode
PMP  = sum(conj(P).*(M*P), 1);  % Psi'*M*Psi  for every mode
cg = (2*k(:).'.*PL2P - 1i*PL1P) ./ (2*w(:).'.*PMP);
cg = real(reshape(cg, size(k)))*gew.np.fh0;

end
