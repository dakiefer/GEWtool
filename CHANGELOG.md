# Changelog 

Documents the changes to GEWtool.

## 2.2 (2026-12-23)

- CHANGE  `install.m` no longer calls savepath(): it only sets the path for the current session. To **make the installation permanent** run `install('startup')`, which adds the call to your `startup.m` (see `edit startup`). If you installed GEWtool before, the old entries remain in your saved path until you remove them (Home -> Set Path). A local `startup.m` allows to use a different GEWtool version per working folder.
- CHANGE `crossPowerFlux` now returns `Pmn` as a [Nk x Nw] matrix of each mode $k$ with its partner at $k^*$, instead of a [Nk x Nk x Nw] array of all combinations of modes. You can still construct this sparse array by iteratively providing the additional argument `partner`. New return values are `partner` and `found`. See the help.
- FEATURE `normalizeReal` now allows data computed at constant frequency. 
- SPEEDUP `groupVelAxial` and `groupVel` are much faster (scale linearly instead of quadratically), especially for waveguides with many layers.
- SPEEDUP `dat.u` and `displacement` are about three times faster for waveguides with many layers. They avoid unnecessary temporary arrays.
- SPEEDUP `displGrad`, `potentialGrad` and dependent functions are faster and need much less memory for many nodes or many modes. Achieved using `contraction()`.
- SPEEDUP `computeK` and `traceModes` use vectorized sorting of eigenvectors.
- SPEEDUP `normalizeReal` by working directly on eigenvectors dat.Psi instead of dat.u.
- FEATURE `sortAndCrop` to resort and **remove NaN entries** of removed modes.
- FEATURE `traceModes` to manually **reorder complex k solutions by proximity**. 
- FEATURE `matchModesAtConstW` **finds best match between modes of two datasets** computed at the same frequencies. Use this to match solutions of a perturbed waveguide. 
- FEATURE `extrudeAxial` **extrudes the field by exp(1i*k*x)**.
- FEATURE `addDOFtoDBC` remembers global dofs to be fixed  at assemble-time. `incorporateDirichletBCs` removes the corresponding global dofs from the assembled matrices. `fixGdof` adds the global dof to the DBC list and incorporates it directly.
- FEATURE `GEWinspector` improved plotting. Show selected mode indices. Extrude wave fields.
- FEATURE `GEWdat` now remembers whether data is at constant frequency (`w`), wavenumber (`k`), or just a list of (w,k) (`none`). The solvers set this correctly.
- FEATURE `contraction(A, B, i, j)` sums over dimensions `i` of `A` and `j` of `B` as one matrix product, like `tensorprod` in MATLAB R2022a and newer. Efficient thanks to Matlab's BLAS call for matrix-vector products.
- FEATURE added `Material.isClose(a, b, tol)`.
- FEATURE Added materials to the database.
- CHANGE  The wave operators `gew.op.M`, `L0`, `L1`, `L2` are now **sparse** matrices. This saves memory and speeds up computations for waveguides with many layers. The solvers still use dense matrices with `eig()` for small problems. If your own code calls `eig(A, B)` or `rcond()` on these matrices, convert them first with `full()`.
- CHANGE `Geometry` now uses **dependent properties** for consistency and **caching** for speed.
- CHANGE `polarization` no longer calls `assembleLayers`. This is done in `fullyCoupled`, `Lamb`, etc. 
- CHANGE `Material.transformBasis` **no longer rounds**. Instead, do comparisons of materials with relative tolerance using `Material.isClose(a, b, tol)`.
- CHANGE `Material.slownessCurve` improved choice of axes in the plane of rotation (ex is now usually on the horizontal, ey on the vertical, unless the rotation axis is (almost) collinear with ex).
- CHANGE `Waveguide` avoids computing the dof map when initializing the Geometry. Done calling polarization().
- BUGFIX stacking of **piezoelectric and elastic** layers now works independent of layer ordering. `potential` is now correct in this case.
- BUGFIX `crossPowerFlux` now **works for piezoelectric waveguides** and was validated. `normalizeComplex` now uses crossPowerFlux.
- BUGFIX `stress`, `strain`, `electricFluxDensity` and dependent functions are now correct for **SH waves in plates**, also when piezoelectric. The gradient fields are of size 3x3 in this case.
- BUGFIX `Waveguide.fixGdof` can now be called **repeatedly** and also after `LambS`, `LambA`, etc., where some degrees of freedom are already fixed.
- BUGFIX `extractModes` correctly handles arrays of dats as well as (w,k)-lists.
- BUGFIX `GEWdat` now **ensures that eigenvectors Psi are always Nk x Nw x NgdofFree**, even when Nw = 1.
- BUGFIX `isInvariantOnReflection` and `decouplesSA` wrongly returned true for some specific cases.
- BUGFIX `poyntingVecTransverse` incorrectly returned the z-component for Lamb waves in plates instead of zero. Relevant for lossy, non-symmetric plates, where pz≠0.
- BUGFIX `excitabilityLUS` now correctly returns zeros for SH waves instead of an empty array.
- BUGFIX `GEWdat.plot` avoids running into NaN error when determining frequency range to plot.
- BUGFIX `Material.eq` ensure same class and compares with a relative tolerance.
- BUGFIX `computeK` correct `opt.target` for multi-problem Waveguide objects.
- BUGFIX `GEWintegrate` now correctly returns total integral of symmetrized geometry.
- BUGFIX `Plate.symmetrizeGeometry` keeps the original normalization parameters for consistency.
- BUGFIX `Layer.eq` corrected thickness comparison.
- BUGFIX `computeZGV` eigenvectors are now always sorted as k and w. Corrected argument checks that lead to wrong code execution.
- BUGFIX `Geometry.layerNodeCompOf` corrected for multilayered waveguides.

## 2.1.1 (2026-02-27)

- FEATURE `Waveguide.cutoffFreq()` now supports mutliple waveguide problems (vector gew object)
- BUGFIX  `GEWinspector` does no longer throw warnings if latex is not your default interpreter

## 2.1 (2026-02-24)

- FEATURE Add **graphical user interface** `GEWinspector` to visualize dispersion and modal structure
- FEATURE `computeK`: **trace complex-valued dispersion curves**. This is the new default. Deactivate by setting opts.trace = false.
- CHANGE  GEWdat: all field quantities are now returned in **normalized** units (as in Waveguide.np). Wave velocities, frequency and wavenumbers are still returned in SI units.
- FEATURE GEWdat: computation of **energy velocity in piezoelectric** waveguides.
- FEATURE GEWdat: field computations account for **piezoelectric wave fields** 
- FEATURE GEWdat: added `electricField`, `potential`,`electricFluxDensity`, `energyDensityElectric`, `energyElectric`
- FEATURE `GEWdat.polarizationAngleAt()`: computes the angle between the SH-direction and the wave's polarization
- FEATURE `GEWdat.displacement()` extracts displacement field from piezoelectric field
- FEATURE `GEWdat.extractModes()` now supports logical indices and linear indices
- FEATURE `GEWdat.isreal()` returns true if wavenumber k and frequencies w are real-valued
- FEATURE `GEWdat.isPiezoelectric()` returns true if a piezoelectric layer is present
- FEATURE Added Material files: gold (pvdf), aluminum nitrate, molybdenum, platinum, silicon dioxide, titanium, tungsten.
- CHANGE  stress and electric flux density are now computed by Material/MaterialPiezoelectric instead of GEWdat (specialization required)
- FEATURE Material class: support for extrinsic and active rotations
- FEATURE Material: convert from Material to MaterialPiezoelectric, support for scalar epsilon (permittivity)
- BUGFIX  waveguide of symmetric/antisymmetric waves now returns full thickness instead of half the thickness.
- BUGFIX  in computeK/computeW: check if problem is singular. Switch to eig() for singular problems.
- CHANGE  Waveguide: added property coordNames. Re-implemented "displComp" as dependent property. Removed displacementNames().
- BUGFIX  GEWinterpolate() now interpolates on normalized coordinates for stability
- CHANGE  GEWinterpolate() better guessing of parity assumption for extrapolation of S/A waves
- FEATURE GEWinterpolate() argument to specify parity of function to be extrapolated
- FEATURE Geometry.layerNodeCompOf(): retrieves layer number, node number and dof number for a specified global dof. 
- FIX     corrected laser-ultrasonic excitability to that of a point source step function in time
- CHANGE  examples/rod_displacements_animation: support for flexural modes

## 2.0 (2025-01-29)

- FEATURE **piezoelectric plates** are now supported. Simply pass a piezoelectric material to the Plate class.
- FEATURE **More convenient post-processing**. `GEWdat` is now a class. It saves the computed results and the Waveguide object for later post-processing. Properties: `gew` (waveguide object), `k` (wavenumbers), `w` (angular frequencies), `Psi` (eigenvectors), `Nk` (number of wavenumbers), `Nw` (number of frequencies), `cp` (phase velocity), `ce` (energy velocity magnitude), `cex` (energy velocity's axial component), `cey` (energy velocity's transverse component), `u` (field components). Functions: `plot()` wavenumber-frequency dispersion curves.
- FEATURE **use subspace methods** per default when matrices are big. Much faster computation of multilayered guides.
- FEATURE `Waveguide.family` property informs about the type of waves, e.g., Lamb, etc
- FEATURE `Waveguide.displComp` property stores the names of the mechanical polarization components, e.g., ["ux", "uz"] for Lamb waves.
- `fieldComponents()`: function to re-structure eigenvectors to array of size of the modeled field components (displacement components, potential, etc). Accessible as `GEWdat.u`. 
- `decouplesPolarization()` can now test the decoupling of any set of unknowns
- `polarization()` now warns when the requested polarization does not decouple from the rest. Used internally by Lamb(), etc.
- `computeZGVScan()` now also returns the eigenvectors

**WARNING**: Take into account the following backward-incompatible changes when running your old code: 

- directory structure updated: **you will need to re-run `install.m`** after updating to v2.0.
- `rotateEuler()` **changed from extrinsic to intrinsic rotations**! Reverse the order of rotation sequences in your scripts to get the same results as before. See `help rotateEuler` for more information.
- **changed coordinate system**
  - plate: ex-ey-ez system: ex is propagation direction, _ez is normal_ to the plate surface (previously, this was ey)
  - cylinder: ex-ephi-er system: ex is propagation direction, er is the radial direction
- solver functions: return a `GEWdat` object instead of a `struct`
- postprocessing functions: now only require the `GEWdat` object returned by the solver, e.g., 
  `cex = energyVelAxial(dat);` instead of `cex = energyVelAxial(gew,dat);`
- renamed the following properties of the Layer class: Pd -> D, PdPd -> DD, PPd -> PD.

## 1.6 (2024-11-25)

- FEATURE **circumferential waves** in hollow cylinders. Rods (full cylinders do not support this at the moment). 
- FEATURE `computeZGV` now supports non-Hermitian matrices
- `Waveguide`: material list (mat) and layers list (lay) are now a cell arrays instead of vectors
- `Waveguide`: reports the modeled displacement components in "unknowns"
- BUGFIX Convert to standard EVP only when mass matrix is well conditioned
- BUGFIX `computeK`: wrong iteration length
- ZGV methods: BUGFIX and *speed improvements* 
- `Material`: isotropic materials are now converted to anisotropic when concatenating
- `Material`: method to convert to struct (use by save)
- `Material`: support 3rd-order tensors (for piezoelectricity)
- readme.md: added literature. general update.

## 1.5 (2024-07-12)

- FEATURE **faster computation of zgv points** with `computeZGVScan()`. It is now based on a Sylvester-Arnoldi method and exploits the structure of the operator determinants of the multi-parameter eigenvalue problem. The k-domain scanning strategy has also been improved.
- FEATURE `GEWdat` functions now support simultaneous postprocessing of **array of waveguide problems** (as returned by `LambSA()`). 
- BUGFIX the excitability of modes is proportional to the particle velocity, not the displacement as previously assumed.
- groupVel(): ignore imaginary part (no meaning). Warn when computing for complex waves.

## 1.4.1 (2024-06-14)

- FEATURE `computeZGV()` and `computeZGVScan()` now allow to pass an array of Waveguide objects. 
- better **backward compatibility** to Matlab releases before R2022a
- BUGFIX in computeZGV() that lead to wrong determination of initial guess. 

## 1.4 (2024-06-14)

- FEATURE `GEWdat` functions now fully support postprocessing in cylindrical coordinates.
- FEATURE `GEWintegrate()`: now allows to specify the layer(s) on which to integrate.
- FEATURE Consistent behavior of `energyVel`, `energyVelVec`, `energyVelAxial`, `energyVelTransverse`, `groupVel`, `groupVelAxial`.
- FEATURE Waveguide class: now remembers circumferential order n of chosen waves in a cylinder (`gew.n`).
- FEATURE `GEWdat`: more efficient power flux and energy computation (exploit equipartition of energy, avoid computing unnecessary components in power flux)
- Cylinder.decouplesLambvsSH() no longer needs the circumferential wavenumber as argument if the waves have already been selected.
- GEWintegrateEachLayer() added: compute integral on each layer separately.
- Plate/displGrad(): compute the displacement gradient in Cartesian coordinates. 
- Cylinder/displGrad(): compute the displacement gradient in cylindrical coordinates. 
- GEWdat/energyVelVec() added: energy velocity vector.
- GEWdat/energyVelMag() added: magnitude of the energy velocity vectors.
- GEWdat/energyVelAxial() added: energy velocity component aligned with the wave vector.
- GEWdat/energyVelTransverse() added: energy velocity component orthogonal to the wave vector.
- GEWdat/energyVel() is now alias to energyVelMag().
- GEWdat/groupVelAxial() added: group velocity component aligned with the wave vector.
- GEWdat/groupVel() now returns the group velocity magnitude when Lamb and sh polarizations decouple. 
- GEWdat/poyntingVecTransverse() added: compute only the ez-component.
- GEWdat/powerFluxMag() added: computes the magnitude of the power flux.
- GEWdat/powerFlux() now returns a vector instead of only the axial component.
- GEWintegrate() now correctly integrates in cylindrical coordinates when an object of class Cylinder is passed.
- GEWdat/strain() and GEWdat/stress() are now based on the Waveguide.displGrad().
- MaterialIsotropic class: now tests range of validity before assigning parameter values.
- eigenVecs() re-assembles the displacement arrays dat.u back into eigenvectors.
- example scripts now respect the default line color order.
- BUGFIX in GEWintegrate() that lead to wrong size of array when computing the power flux vectors.
- BUGFIX in strain() that lead to wrong results for triclinic plates.

## 1.3 (2024-06-07)

- FEATURE faster computations with computeW() and computeK(): new option "eigenvecs" (whether eigenvectors should be computed) and "standardEVP" (whether to convert the generalized eigenvalue problem into a standard eigenvalue problem described by only one matrix).
- FEATURE postprocessing: GEWinterpolate() implements barycentric Lagrange interpolation to obtain the field at any coordinates yi. 
- FEATURE postprocessing: GEWextrapolateCircumference() extrapolates the field in angular direction of a cylindrical waveguide. 
- FEATURE postprocessing: extractModes() allows to reduce the data in the "dat" structure to the desired mode(s).
- FEATURE polarization() allows to choose any arbitrary polarization by selecting the displacement components yourself. 
- FEATURE Material now computes the universal anisotropy index (AU). 
- FEATURE Material uniform Voigt and Reuss homogenization (for anisotropy index).
- FEATURE Material plotSlownessCurve() now supports the standard plot arguments.
- FEATURE Material compute energy velocity of bulk waves. Plot ray curve.
- FEATURE Material rotateEuler() now supports arbitrary rotation sequences.
- FEATURE Material isConservative() test if it is nondissipative.
- FEATURE Material convert quaternions to Euler angles. 
- FEATURE Material rotateVoigtMatrix() can rotate the 6x6 Voigt notated matrix directly. This is faster than rotating the tensor and is useful for fast homogenization.
- Hermitian matrices: now makes sure that the assembled matrices of nondissipative waveguides are all hermitian even in finite precision context. This can make the computations faster, since the LU method can be used instead of QZ method in eig().
- Waveguide now remembers the polarization components of the assembled wave operators.
- Cylinder: more useful error mesages.
- Added example that animates the modal field in a rod.
- Material tests invariance on reflection within 12 digits accuracy.
- Material now warns you when the stiffness is not positive definite or not symmetric.
- BUGFIX Material: transformBasis() now keeps only 12 digits accuracy and avoids breaking the symmetry of the stiffness tensor.
- BUGFIX Waveguide and Plate: correctly keep information on whether the geometry has been symmetrized. Throw an error when it is not possible to symmetrize.

## 1.2 (2024-05-16)

- FEATURE Waves in rods (solid cylinders) can now be computed
- FEATURE Integration on Gauss-Legendre points (used for rods)
- FEATURE Waveguide classes allow to retrieve waves of any polarization (specified as a vector)
- examples: added example for waves in a rod
- examples: updated Lamb waves example to be more minimalistic
- tests: compare waves in a rod to solutions by disperse and also to a paper by Zemanek
- BUGFIX that prevented to specify a scalar number of nodes for multilayered cylinders
- BUGFIX corrected underlying equations in the reference implementations/cylindrical

## 1.1 (2023-12-23)

- FEATURE Provide targets for the angular frequency or the wavenumbers. You can pass the target in `opts.target` when calling `computeW()` or `computeK()`.
- FEATURE Introduce aliases for common terminology used in cylindrical waveguides: `longitudinal` -> `Lamb(0)`; `torsional` -> `sh(0)`, and `flexural(n)` -> `fullyCoupled(n)`.
- BUGFIX Correct decoupling of longitudinal and torsional waves (this is possible of waves of circumferential order zero).
- BUGFIX Allow to iteratively build matrices of symmetric/anti-symmetric waves. 
- EXAMPLEFILE dispersionSurface_silicon_ZGV.m is more robust when computing for other materials. 

## 1.0 (2023-11-11)

- Initial release.