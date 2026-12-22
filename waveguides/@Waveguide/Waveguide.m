classdef Waveguide < matlab.mixin.Copyable
% Waveguide - Represents guided waves in plates or cylinders.
% Waveguide objects are handle objects, i.e., they are passed by reference.
% Usually, you do not need to use this class directly. For simpler interfacing, use 
% the derived classes "Plate" or "Cylinder" instead.
% 
% See also Plate, Cylinder.
% 
% 2022 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, France

properties (Access = public)
	geom = []   % geometry object describing the discretized, multilayered structure
	lay         % layers as {1 x Nlay} cell array
	op = [] 	% operators describing the wave propagation
    coordNames = ["x", "y", "z"]; % name strings for the orthonormal coordinates
    udof = []   % polarization: displacement components accounted for
	np  		% normalization parameters (material parameters, geometry)
    family = '' % family of waves, e.g., Lamb/SH/Lamb symmetric/etc...
end % properties

properties (Access = protected)
    mat         % materials {1 x Nlay} (user interface should rather use obj.lay{i}.mat)
end

properties (Dependent)
    h          % total thickness
    displComp  % names of mechanical polarization components
end % properties Dependent


methods 
	function obj = Waveguide(mats, rs, Ns, Nudof)
        % Waveguide - Create a waveguide object.
        % Arguments: 
        % - mats:  materials {1 x Nlay}, either of class "Material" or a struct
        %          needs to support mats.rho (scalar) and mats.c (3x3x3x3) at least.
        % - rs:    coordinates of interfaces in meter [1 x Nlay+1]
        % - Ns:    discretization order [1 x Nlay], each entry corresponds to one layer
        % - Nudof: number of unknowns per node [1 x Nlay], each entry corresponds to one layer
        %          (optional; usually omitted, polarization() sets it)

        % initialize geometry:
        if isscalar(Ns) && length(mats) > 1 % use same discretization for all layers
            Ns = Ns*ones(size(mats)); % expand into a vector of nodal numbers
        end
		if nargin < 4, Nudof = []; end % the DOF maps are set up by polarization()
        if any(diff(rs) <= 0)
            error('GEWTOOL:Waveguide',...
            'All layers should have a positive thickness.');
        end
        obj.geom = Geometry(rs, Ns, Nudof);
        % convert mats to Material class:
        if isstruct(mats) % convert from struct to objects of Material class
            matsObj = Material.empty(0, length(mats)); % initialize
            for i = 1:length(mats)
                matsObj(i) = Material(mats(i));
            end
            mats = matsObj;
        end
        if ~iscell(mats)
            mats = num2cell(mats);
        end
		obj.mat = mats; % protected property is later used in constructor of subclass
        % choose normalization parameters (physical units for the calculation):
        np.h0 =   (rs(end)-rs(1))/length(mats);       % unit distance
		np.c0 =   averageProp(mats, 'c');   % unit stiffness
		np.rho0 = averageProp(mats, 'rho'); % unit mass
        np.eps0 = averageProp(mats, 'epsilon'); % unit permittivity
        np.e0 =   sqrt(np.eps0*np.c0);      % unit piezoelectric constants
		np.fh0 =   sqrt(np.c0/np.rho0);     % unit frequency-thickness
		obj.np = np; % save normalization parameters
        function arg = averageProp(mats, propName)
            cum = 0; 
            count = 0;
            for i = 1:length(mats)
                mati = mats{i}; 
                if isprop(mati, propName)
                    propi = mati.(propName); % tensor quantity
                    cum = cum + norm(propi(:),inf);
                    count = count + 1;
                end
            end
            arg = cum/count;
        end
	end

    function h = get.h(obj)
        h = sum( cellfun(@(l)l.h, obj.lay) );
        if obj.geom.symmetrized, h = 2*h; end
    end

    function displComp = get.displComp(obj)
        displComp = "u"+obj.coordNames(obj.udof); 
    end

    function obj = polarization(obj, udof, n)
        % POLARIZATION - Set the polarization and circumferential order.
        % Argument:
        % - udof:   desired polarization (displacement components) as a vector.
        %           e.g. [1 2 3], [1 2], [3].
        % - n:      order of the waves (circumferential order in cylinders).
        %           ignore if not needed. default: 0.
        % Call assembleLayers() to obtain the final matrices.
        % 
        % See also: Lamb, sh, decouplesLambvsSH.
        polarizationNames = "u"+obj.coordNames(udof); % NOTE: udof ≠ obj.udof
        if ~obj.decouplesPolarization(udof,n)  % print a warning 
            printNames = polarizationNames(1); % initialize for parsing a nice string to use in the warning
            for astr = polarizationNames(2:end), printNames = strcat(printNames, ", ", astr); end
            warning('GEWTOOL:Waveguide:donotdecouple', 'You are doing bêtises! The [%s]-displacements do not decouple from the remaining ones. I will proceed anyways.', printNames);
        end
        Nunknowns = nan(size(obj.lay)); % initialize 
        for i = 1:length(Nunknowns)
            Nunknowns(i) = obj.lay{i}.Nunknowns(udof); % number of unknowns depends on the physics 
        end
        if ~isequal(obj.geom.Nudof(:), Nunknowns(:)) && ~isempty(obj.geom.gdofDBC)
            warning('GEWTOOL:polarization:DBCconflict','The specified DOFs for Dirichlet BCs (DBCs) are no longer valid because the numbering of global DOFs changed with the new polarization. I am removing all DBCs.');
            obj.geom.gdofDBC = [];
        end
        obj.geom.Nudof = Nunknowns;
        polStr = strjoin(polarizationNames,'-')+"-polarized"; 
        if n ~= 0, polStr = polStr+sprintf(", n = %d",n); end
        obj.udof = udof;  % remember polarization
        obj.family = char(polStr);
        if isa(obj,'Cylinder'), obj.n = n; end  % remember circumferential wavenumber
	end

	function gew = fullyCoupled(obj, n)
        % fullyCoupled - Assemble wave operators describing the coupled set of Lamb- and SH-polarized waves.
        % 
        % See also: Lamb, sh, decouplesLambvsSH.
        gew = obj.polarization(1:3, n);
        gew = gew.assembleLayers(1:3, n);
	end

	function gew = Lamb(obj, n)
        % Lamb - Assemble wave operators describing the Lamb polarized waves (in-plane).
        % 
        % See also: sh, fullyCoupled, decouplesLambvsSH.
        gew = obj.polarization(obj.udofLamb, n);
        gew = gew.assembleLayers(obj.udofLamb, n);
    end

	function gew = sh(obj, n)
        % sh - Assemble wave operators describing the shear-horizontal (SH) polarized waves (out-of-plane).
        %
        % See also: Lamb, fullyCoupled, decouplesLambvsSH.
		gew = obj.polarization(obj.udofSH, n);
        gew = gew.assembleLayers(obj.udofSH, n);
    end

    function dis = isDissipative(obj)
        % ISDISSIPATIVE - Check if waveguide dissipates energy. 
        % returns
        % - true: if any of the layers is composed of a dissipative material
        % - false: otherwise
        dis = false; 
        for l = obj.lay
            if isDissipative(l{1}.mat)
                dis = true; 
                return;
            end
        end
    end
    
    function lin = isLinearizableInK(obj)
        % isLinearizableInK - Test if the problem can be linearized in k without increasing the problem size.
        if isempty(obj.op)
            warning('GEWTOOL:isLinearizableInK', 'Setup problem first. Ignoring your request.'); 
            lin = false; return; 
        end
        if isempty(obj.op.L1) && ~isempty(obj.op.L2)
            lin = true; return; % already linearized
        end
        if obj.geom.Nudof ~= 2, lin = false; return; end % TODO Only Lamb waves for now
        if obj.geom.nLay > 1, lin = false; warning('Not implemented for multilayers.'); return; end  % TODO implement for multiple layers
        dofx = obj.geom.gdofRedX; dofz = obj.geom.gdofRedZ;
        iszero = @(block, L) all(abs(block) <= 1e4*eps*norm(L(:)), 'all'); % relative tolerance absorbs round-off
        L2test = iszero(obj.op.L2(dofz,dofx), obj.op.L2);
        L1test = iszero(obj.op.L1(dofx,dofx), obj.op.L1) & iszero(obj.op.L1(dofz,dofz), obj.op.L1);
        L0test = iszero(obj.op.L0(dofx,dofz), obj.op.L0);
        lin = L2test & L1test & L0test;
    end
    
    function gews = linearizeInK(gews)
        % linearizeInK - Linearizes the problem in the wavenumber k without increasing size. 
        % The matrices are manipulated without increasing their size. Use this before passing 
        % to the solver for faster computation of wavenumbers.
        %
        % Literature
        % [1] E. Kausel, “An explicit solution for the Green functions for
        % dynamic loads in layered media,” Massachusetts Institute Of
        % Technology, Research Report R81-13, 1981.
        % [2] H. Gravenkamp, “Efficient simulation of elastic guided waves
        % interacting with notches, adhesive joints, delaminations and inclined
        % edges in plate structures,” Ultrasonics, vol. 82, pp. 101–113, Jan.
        % 2018, doi: 10.1016/j.ultras.2017.07.019.
        for obj = gews % note: the objects are "by reference", i.e., the original ones are changed
            if ~obj.isLinearizableInK
                warning('GEWTOOL:Waveguide:nonlinearizable', 'This problem is not linearizable as intended.');
            end
            if ~isempty(obj.op.L1) % ignore if already linearized
                L2 = obj.op.L2; L1 = obj.op.L1; L0 = obj.op.L0;
                dofx = obj.geom.gdofRedX; dofz = obj.geom.gdofRedZ;
                L2(dofz,dofx) = L1(dofz,dofx); 
                L0(dofx,dofz) = L1(dofx,dofz);
                obj.op.L2 = L2; obj.op.L1 = []; obj.op.L0 = L0;
            end
        end
    end
    
    function decoupl = decouplesLambvsSH(obj,n)
        % decouplesLambvsSH - Tests whether the Lamb- and SH-polarized waves
        % decouple. For axial waves in cylinders this corresponds to decoupling of 
        % longitudinal from torsional waves. 
        % This function calls decouplesPolarization(obj,dof,n) with
        % dof = obj.udofLamb().
        %
        % Arguments: 
        % - n : circumferential wavenumber (only necessary for cylinders, if 
        %       previously specified, it is retrieved from obj.n)
        % 
        % See also: decouplesPolarization, Lamb, sh, fullyCoupled.
        dof = obj.udofLamb();
        if nargin < 2
            decoupl = obj.decouplesPolarization(dof);
        else
            decoupl = obj.decouplesPolarization(dof,n);
        end
    end

    function decoupl = decouplesPolarization(obj,dof,n)
        % decouplesPolarization - Tests whether 'dof' decouples from the remaining 
        % degrees of freedom.
        %
        % Arguments: 
        % - dof : vector of degrees of freedom, e.g., [1 3] for Lamb waves.
        % - n   : circumferential wavenumber (only necessary for axial waves in cyl.)
        % 
        % See also: decouplesLambvsSH
        if nargin < 3 && ~isprop(obj,'n')
            n = 0; % for Plates we simply set n = 0. It is not used further.
        elseif nargin < 3 && isprop(obj,'n') && ~isnan(obj.n)
            n = obj.n; 
        end
        for l = obj.lay % test each of the layers
            if ~l{1}.decouplesPolarization(dof,n)
                decoupl = false; return;
            end
        end
        decoupl = true;
    end

    function obj = addDOFtoDBC(obj, gdof)
        % addDOFtoDBC - Homogeneous Dirichlet BCs: mark degrees of freedom to be fixed to zero.
        %
        % Use this function BEFORE assembling: it does not change the matrices in
        % obj.op. The marked degrees of freedom are removed by the next call to
        % assembleLayers(). If the matrices are already assembled, e.g., after 
        % calling Lamb(), use fixGdof() instead. 
        % 
        % Calling addDOFtoDBC() successively has a cumulative effect. This function 
        % is used internally to implement the symmetric and anti-symmetric waves.
        % 
        % Argument:
        % - gdof:   global degrees of freedom, see Geometry.gdofBC and Geometry.gdofOfLay.
        % 
        % See also: fixGdof, assembleLayers.
        obj.geom.gdofDBC = unique([obj.geom.gdofDBC, gdof(:).']); % save for use after assembling the matrices
    end
    
    function obj = incorporateDirichletBCs(obj)
        % incorporateDirichletBCs - Remove all degrees of freedom marked by addDOFtoDBC().
        %
        % This function is used internally by assembleLayers(). It is only valid 
        % for newly assembled matrices that still contain all degrees of freedom. 
        % Do not call it a second time. To fix further degrees of freedom, use
        % fixGdof().
        % 
        % See also: fixGdof, addDOFtoDBC, assembleLayers.
        if isempty(obj.op)
            error('GEWTOOL:Waveguide:notassembled', 'Define the waveguide problem first by calling, e.g., fullyCoupled().');
            return
        end
        ops = fields(obj.op);
        gdof = obj.geom.gdofDBC;
        for i=1:length(ops)
            opName = ops{i};
            if isempty(obj.op.(opName)), continue; end % L1 is empty after linearizeInK()
            obj.op.(opName)(gdof,:) = []; % remove row
            obj.op.(opName)(:,gdof) = []; % remove column
        end
    end

    function obj = fixGdof(obj, gdof)
        % fixGdof - Homogeneous Dirichlet BCs: fix degrees of freedom to zero.
        %
        % Use this function AFTER assembling, i.e., after calling Lamb(), LambS(), 
        % fullyCoupled(), etc. The rows and columns of the specified degrees of 
        % freedom are removed from the matrices in obj.op right away. To specify the 
        % BCs before assembling, use addDOFtoDBC() instead. 
        % 
        % Calling fixGdof() successively has a cumulative effect. Degrees of freedom 
        % that are already fixed are ignored. Always specify the global degrees of 
        % freedom of the full problem: their numbering does not change when some of 
        % them are fixed. 
        % 
        % Argument:
        % - gdof:   global degrees of freedom, see Geometry.gdofBC and Geometry.gdofOfLay.
        % 
        % Example: 
        % gew = plate.Lamb;                      % piezoelectric plate: [ux, uz, phi]
        % gew.fixGdof(gew.geom.gdofBC{1}(3,1));  % potential phi = 0 at the bottom
        % gew.fixGdof(gew.geom.gdofBC{1}(3,2));  % potential phi = 0 at the top
        % 
        % See also: addDOFtoDBC, assembleLayers.
        if isempty(obj.op)
            error('GEWTOOL:Waveguide:notassembled', 'Define the waveguide problem first by calling, e.g., fullyCoupled().');
        end
        if ~all(ismember(gdof, 1:obj.geom.Ndof), 'all')
            error('GEWTOOL:Waveguide:wrongGdof', 'The degrees of freedom should be integers between 1 and %d.', obj.geom.Ndof);
        end
        ind = ismember(obj.geom.gdofFree, gdof); % position in the matrices (fixed DOFs are already removed)
        obj.addDOFtoDBC(gdof); % remember (updates gdofFree)
        ops = fieldnames(obj.op);
        for i = 1:length(ops)
            opName = ops{i};
            if isempty(obj.op.(opName)), continue; end % L1 is empty after linearizeInK()
            obj.op.(opName)(ind,:) = []; % remove row
            obj.op.(opName)(:,ind) = []; % remove column
        end
    end

    function ret = isPiezoelectric(obj)
        ret = false; 
        for l = obj.lay 
            if isa(l{1}, "LayerPlatePiezo")
                ret = true; 
                return;
            end
        end
    end

    function wc = cutoffFreq(obj, wmax, includeZeroFreq)
        % cutoffFreq - Compute the cutoff frequencies at k = 0. 
        % 
        % Uses eig() for stability as the problem is usually singular at k = 0. 
        %
        % Usage: 
        % > wc = gew.cutoffFreq; % lists all cutoff frequencies
        % > wc = gew.cutoffFreq(2*pi*1e6); % limits to 1 MHz
        % > wc = gew.cutoffFreq(2*pi*1e6, false) % removes the wc's at 0 Hz
        % 
        % Arguments: 
        % - obj               Waveguide object (array) 
        % - wmax              (optional, scalar) Maximum angular frequency of interest
        % - includeZeroFreq   (true | false) remove cutoffs at w = 0. 
        % 
        % Return value: 
        % - wc                (double array) listing all cutoff frequencies in rad/s
        % 
        % 2025-2026 - Daniel A. Kiefer, Institut Langevin, ESPCI Paris, CNRS, France
        if nargin < 3
            includeZeroFreq = false;
        elseif ischar(includeZeroFreq)
            if strcmp(includeZeroFreq, 'includeZeroFreq')
                includeZeroFreq = true; 
            else
                includeZeroFreq = false;
            end
        elseif ~islogical(includeZeroFreq)
            error('GEWTOOL:cutoffFreq:wrongArg', 'Provide argument "includeZeroFreq" as a boolean/logical or char.');
        end
        if nargin < 2 
            wmax = inf; 
        end
        if ~isscalar(obj) % compute recursively for every waveguide problem in the vector "gew"
            wc = arrayfun(@(obj)cutoffFreq(obj, wmax, includeZeroFreq),obj,'UniformOutput',false); % apply to every object in the array "dat"
            wc = sort(vertcat(wc{:}));
            return;
        end
        if isempty(obj.op)
            error('GEWTOOL:cutoffFreq:chooseWaves', 'First choose the waves you want to compute: Lamb(), sh(), fullyCoupled().');
        end
        if size(obj.op.M,1) < 5
            error('GEWTOOL:cutoffFreq:chooseWaves', 'Matrices need to be at least of size 5x5.');
        end
        
        wnCutoff = real(sqrt(eig(-full(obj.op.L0), full(obj.op.M), 'chol'))); % calculate cutoff frequencies
        wnCutoff = sort(wnCutoff);
        if ~includeZeroFreq % remove 0 Hz: relative to 4th cutoff as we have at most 3 cutoffs at 0 Hz.
            wnCutoff = wnCutoff(wnCutoff > 1e-4*wnCutoff(5));
        end
        wc = wnCutoff*obj.np.fh0/obj.np.h0; % in Hz.
        wc = wc(wc <= wmax); % limit to maximum frequency if provided
    end

    function nM = nModes(obj, wmax)
        nM = length(obj.cutoffFreq(wmax, 'includeZeroFreq'));
    end

    function udof = udofAxial(obj)
        lb = obj.udofLamb; 
        udof = lb(lb ~= 3); % the 3-component is always the out-of-plane one
    end

    function udof = udofTransverse(obj)
        udof = obj.udofSH; % the SH-component corresponds to the transverse in-plane one
    end

    function udof = udofGrad(obj)
        % udofGrad - Components represented in the gradients and the fields.
        % These are the components of the displacement gradient F, potential
        % gradient G, stress, strain and electric flux density. They may differ
        % from the displacement components "obj.udof". By default, all
        % components are represented. Subclasses may reduce them.
        udof = 1:3;
    end

    % declare functions implemented in external files:
	gew = assembleLayers(obj, udof, n)
end

methods (Static)
    function udof = udofLamb()
        % udofLamb - return the displacement degrees of freedom of Lamb polarization 
        udof = [1 3]; 
    end
    function udof = udofSH()
        % udofSH - return the displacement degrees of freedom of SH polarization 
        udof = 2; 
    end
    function dof = dofInplane(polarization)
        % dofInplane - return the in-plane displacement degrees of freedom 
        % It is [1 2] if [ux, uy, uz]-pol, 1 if [ux, uz]-pol, etc.
        udof = [1 2]; 
        dof = find(ismember(polarization,udof)); % local dof of in-plane displacements
    end
    function dof = dofOutofplane(polarization)
        % dofOutofplane - return the out-of-plane displacement degrees of freedom 
        % It is 3 if [ux, uy, uz]-pol, 2 if [ux, uz]-pol, etc.
        udof = 3;
        dof = find(ismember(polarization,udof)); % local dof of out-of-plane displacements
    end
end

methods (Abstract)
    F = displGrad(obj, dat)  % to be implemented by subclasses
    % G = potentialGrad(obj, dat) % to be implemented by subclasses
end

end % class
