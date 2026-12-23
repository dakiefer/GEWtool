%% Composite plate with many layers
% The layup of the transversely isotropic fiber composite is [0/+90/+45/-45]50s, i.e., 
% the indicated rotations of the fibers are repeated 50 times and then also repeated 
% symmetrically. This results in 400 layers in total. Each of the layers has a 
% thickness of 0.125 mm.
%
% The example is from:
% [1] A. M. A. Huber and M. G. R. Sause, "Classification of solutions
% for guided waves in anisotropic composites with large numbers of layers," The
% Journal of the Acoustical Society of America, vol. 144, no. 6, pp. 3236–3251,
% Dec. 2018, doi: 10.1121/1.5082299.
% 
% GEWtool computes the dispersion curves in about three seconds without parallel pool and 
% under one second on eight cores of a current notebook. Compared to the computational 
% time reported in [1] (101 min.), this corresponds to a speedup of roughly 
% factor 10000 (8 cores, uncertainty due to different hardware). This speedup comes 
% largely due to GEWtool knowing that waves of the same family do not cross, hence, 
% we can take arbitrarily large steps in the wavenumber k. We also exploit subspace 
% eigenvalue solvers, sparse matrix representation and parallel computing (on 8 cores).
% To enable the latter, start the parallel pool in Matlab before running the script. 
% The semi-analytical approach of GEWtool allows for trivial parallelization as each 
% of the eigenvalue problems is independent.
% 
% 2023-2026 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, France

%% material layup:
mat = Material('T800_913');  % load material data from file "T800_913.json" 
p00 = mat; p00.name = '+00'; % fibers at 0 degrees (propagation direction) 
p90 = mat.rotateEuler(-90/180*pi, 'z'); p90.name = '+90'; % turns the coordinate system, not the fibers, hence the minus sign.
p45 = mat.rotateEuler(-45/180*pi, 'z'); p45.name = '+45';
m45 = mat.rotateEuler(+45/180*pi, 'z'); m45.name = '-45';
plies = [p00,p90,p45,m45];   % list of materials. visualize by executing {plies.name}.'
half = repmat(plies, 1, 50); % lower half: 200 layers
mats = [half, fliplr(half)]; % mirror to obtain a symmetric plate

%% geometry and choice of wave families:
hl = 0.125e-3; % layer thickness
Nl = 4;        % nodes per layer; 4 is enough because the layers are very thin
plate = Plate(mats, hl, Nl); % create waveguide description
gew = plate.fullyCoupledSA;  % Lamb and SH waves are coupled. Decompose into symmetric/antisymmetric.

%% calculate dispersion curves
k = linspace(1e-2, 20, 400)/plate.h; % calculate on these wavenumbers
nModes = 6; tic;                     % number of modes to compute
dat = computeW(gew, k, nModes); toc  % compute and time

%% plot:
figure(1); clf; hold on;
fh = dat(1).w*plate.h/2/pi/1e3; 
cp = dat(1).w./dat(1).k/1e3;
plot(fh, cp, 'SeriesIndex',1,'DisplayName','symmetric');
fh = dat(2).w*plate.h/2/pi/1e3; 
cp = dat(2).w./dat(2).k/1e3;
plot(fh, cp, 'SeriesIndex',2,'DisplayName','anti-symmetric');
xlim([0, 3.5]), ylim([0, 8]),
xlabel('frequency-thickness $f h$ in MHz mm', 'Interpreter','latex')
ylabel('phase velocity $c_\mathrm{p}$ in mm/$\mu$s', 'Interpreter','latex')
title('layup [0/+90/+45/-45]50s'); 

% plot reference extracted from Huber [1] on top:
root = fileparts(fileparts(which('Plate'))); % GEWtool root directory
fileHuber = fullfile(root, 'tests', 'data', 'dispersionHuber.mat'); % file where the reference is stored
load(fileHuber, "dispersionHuber"); % variable name will be dispersionHuber
plot(dispersionHuber.f(:), dispersionHuber.cp(:), 'o', 'MarkerEdgeColor', [.5,.5,.5], 'MarkerSize', 4, 'DisplayName','Huber 2018');
legend(legendUnq,'Location','southeast'); drawnow; % legendUnq removes duplicate legend entries, plot draws one line for each mode

%% group velocity 
cgx = groupVelAxial(dat); % component aligned with k

figure(2); clf; hold on; 
plot(dat(1).w*plate.h/2/pi/1e3, cgx{1}/1e3,'SeriesIndex',1,'DisplayName','symmetric');
plot(dat(2).w*plate.h/2/pi/1e3, cgx{2}/1e3,'SeriesIndex',2,'DisplayName','anti-symmetric');
yline(0); % draw a line at ce = 0 for reference.
xlim([0, 3.5]), ylim([-0.8, 7]), drawnow;
xlabel('frequency-thickness $f h$ in MHz mm', 'Interpreter','latex')
ylabel('axial group velocity $c_{\mathrm{g}x}$ in mm/$\mu$s', 'Interpreter','latex')
title('layup [0/+90/+45/-45]50s');
legend(legendUnq,'Location','southeast'); drawnow; % legendUnq removes duplicate legend entries
disp('Rapid crossover in energy velocity curves is expected. Compute more wavenumbers to resolve.')
figure(1); % show first
