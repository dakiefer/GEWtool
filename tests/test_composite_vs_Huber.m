% Compare guided waves in a composite plate with 400 layers to the solutions by
% Huber and Sause [1]. The layup is [0/+90/+45/-45]50s.
%
% [1] A. M. A. Huber and M. G. R. Sause, “Classification of solutions for guided
% waves in anisotropic composites with large numbers of layers,” The Journal of
% the Acoustical Society of America, vol. 144, no. 6, pp. 3236–3251, Dec. 2018,
% doi: 10.1121/1.5082299.
%
% Run using: runtests(). To see the plot, run the script directly:
% >> show = true; test_composite_vs_Huber
% see also:
% https://fr.mathworks.com/help/matlab/matlab_prog/write-script-based-unit-tests.html
%
% See also: composite_plate (in the examples directory).
%
% 2026 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, France

% material layup (rotateEuler turns the coordinate system, not the fibers):
mat = Material('T800_913');              % fibers at 0 degrees
p90 = mat.rotateEuler(-90/180*pi, 'z');  % fibers at +90 degrees
p45 = mat.rotateEuler(-45/180*pi, 'z');  % fibers at +45 degrees
m45 = mat.rotateEuler(+45/180*pi, 'z');  % fibers at -45 degrees
half = repmat([mat, p90, p45, m45], 1, 50); % lower half: 200 layers
mats = [half, fliplr(half)];             % mirror to obtain a symmetric plate

% waveguide description:
hl = 0.125e-3;                           % layer thickness
N = 4;                                   % number of nodes per layer
plate = Plate(mats, hl, N);
h = plate.h;                             % total thickness
gew = plate.fullyCoupledSA;              % symmetric and anti-symmetric waves

%% Compare to Huber
% The reference consists of points (fh, cp) that were extracted from the plot in [1].
% Compute at the wavenumbers k = w/cp of these points and compare fh.
load('data/dispersionHuber.mat', 'dispersionHuber'); % fh in MHz mm, cp in mm/us
valid = dispersionHuber.cp > 0.1;        % ignore NaN and the point at the origin (k = 0/0)
fhRef = dispersionHuber.f(valid);
cpRef = dispersionHuber.cp(valid);
k = 2*pi*fhRef./cpRef/h;                 % wavenumbers in rad/m
dat = computeW(gew, k, 6);               % compute 6 modes of each family
fh = [dat.w]*h/2/pi/1e3;                 % all modes in MHz mm: [Nk x 12]
dev = min(abs(fh - fhRef), [], 2);       % deviation to the closest mode

% plot if the variable "show" has been set to true
if exist('show', 'var') && show
    maxDev = max(dev)
    fhS = dat(1).w*h/2/pi/1e3; cpS = dat(1).w./dat(1).k/1e3; % symmetric
    fhA = dat(2).w*h/2/pi/1e3; cpA = dat(2).w./dat(2).k/1e3; % anti-symmetric
    figure(1); clf; hold on
    plot(fhRef, cpRef, 'o', 'Color', 0.7*[1,1,1], 'DisplayName', 'Huber');
    plot(fhS(:), cpS(:), '.', 'SeriesIndex', 1, 'DisplayName', 'GEWtool sym.');
    plot(fhA(:), cpA(:), '.', 'SeriesIndex', 2, 'DisplayName', 'GEWtool anti-sym.');
    xlim([0, 3.5]); ylim([0, 8]);
    xlabel('frequency-thickness $f h$ in MHz mm', 'Interpreter', 'latex')
    ylabel('phase velocity $c_\mathrm{p}$ in mm/$\mu$s', 'Interpreter', 'latex')
    title('reference: Huber doi 10.1121/1.5082299', 'Interpreter', 'none')
    legend('Location', 'southeast')
end

assert( max(dev) <= 0.02 ); % in MHz mm, limited by reading the points off the plot
