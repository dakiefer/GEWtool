function T = stress(obj, F, np, udof)
% stress - Compute stress for the displacement gradient F = grad(u).
% The last two dimensions of F are interpreted as the dimensions of the 2nd rank 
% displacement gradient F. Only the degrees of freedom "udof" are considered.
% 
% Literature: 
% K.-J. Langenberg, R. Marklein, and K. Mayer, Ultrasonic Nondestructive
% Testing of Materials: Theoretical Foundations (translated from German),
% 1st ed. Boca Raton: CRC Press, 2012. doi: 10.1201/b11724.
%
% Arguments:
% - obj:   Material object 
% - F:     displacement gradient F = grad(u): [Nudof x Nudof] with possibly preceeding dimensions
% - np:    (struct) normalization parameters, i.e., SI value to interpret as unit values
% - udof:  [Nudof x 1] indicating which components of stiffness tensor to use
%
% Return values:
% - T:     (same size as F) stress tensors
% 
% 2026 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris | PSL, CNRS, France

if nargin < 4, udof = [1;2;3]; end

c = obj.c(udof,udof,udof,udof)/np.c0; % normalized stiffness
nF = ndims(F); % F(..., m, n): tensor dimensions are the last two
if isscalar(udof)
    % TODO: wrong result. The singleton tensor dimensions of F are trailing and
    % thus not stored by MATLAB, i.e., ndims(F) does not tell where they are.
    % Previous implementation kept until fixed:
    dims = [1:nF-2, nF+1, nF+2, nF, nF-1];
    T = sum(sum(shiftdim(c, -(nF-2)).*permute(F, dims), nF+2), nF+1);
else
    T = contraction(F, c, [nF, nF-1], [3, 4]); % T_ij = c_ijkl F_lk (double contraction)
end

end
