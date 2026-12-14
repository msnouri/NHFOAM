# NHFOAM

**A non-hydrostatic, free-surface wave model for OpenFOAM**, in the spirit of
NHWAVE and SWASH, on surface- and terrain-following (σ) meshes that can be
**unstructured in the horizontal**.

NHFOAM solves the incompressible Navier–Stokes equations for water only. The
free surface z = η(x, y, t) is the top boundary of a σ-mesh that moves with it.
Because it lives inside OpenFOAM, the horizontal mesh can be any 2D mesh
(quads, triangles, polygons) extruded into vertical columns. It also uses
OpenFOAM's parallelism, boundary conditions, turbulence models, fvOptions and
function objects.

> Status: research code. 2DV and 3D, pressure on the layer interfaces as in
> NHWAVE (2–3 layers resolve dispersion up to kh = 7), second order in time,
> prescribed seabed motion (tsunami generation, solid landslides),
> depth-induced breaking (hydrostatic front approximation and a breaking
> eddy viscosity with a breaking age), wetting and drying (moving
> shorelines, run-up) after NHWAVE, wave generation in relaxation zones or
> by a boundary wavemaker with active absorption (regular, stream-function
> and irregular/directional waves, with a return current, or measured gauge
> and paddle records, on a steady current, or nested in the records of a
> larger model), sediment transport with a moving bed, a stabilised
> k–ω closure, periodic (cyclic) lateral boundaries, exact restarts and
> wave-averaged output. See *Limitations* and *Roadmap* below.
>
> **Report:** the model, its verification and its validation against NHWAVE
> (following the tests of Ma et al. 2012, with wetting and drying) are
> documented in
> [`doc/report/NHFOAM_report.pdf`](doc/report/NHFOAM_report.pdf) (LaTeX
> sources in `doc/report`).

---

## 1. Method

**Pressure.** The kinematic pressure is written as

    p_rgh = p/ρ + g z = g η + q

where `g η` is the hydrostatic part and `q` is the non-hydrostatic part. The
momentum equation is

    ∂U/∂t + ∇·(φ_rel U) − ∇·(ν_eff ∇U) = −∇p_rgh  (+ relaxation-zone forcing)

Gravity never appears explicitly, so still water stays exactly at rest on any
mesh, however skewed the σ-cells are over steep bathymetry.

**Where the pressure lives (`pressureLocation`).** Two vertical arrangements
are available:

- `interface` (default), as in NHWAVE and SWASH: p_rgh is stored on the
  layer interfaces (σ-levels). There is one unknown on the bottom face of
  every cell (the bed and the internal interfaces) and one surface unknown
  per column, p_s = g η^{n+1}, so that q = 0 exactly at the free surface.
  Inside a cell the vertical gradient is compact, (p_top − p_bottom)/Δz.
  A cell's centre value is the mean of its two interfaces, and the
  horizontal gradient is the mean of the two interface gradients (NHWAVE's
  choice). In practice, the momentum equation takes the Gauss gradient with
  the interface values on the layer faces and the interpolated centre values
  on the side faces. Continuity is imposed on interface-centred control
  volumes, half a cell above and half a cell below each interface, as in
  NHWAVE's Poisson equation. Each side face gives half of its flux to the
  interface below and half to the one above, and the vertical fluxes at the
  cell centres connect neighbouring interfaces. After the solve, the side
  fluxes follow from the differences of the centre values. The layer fluxes
  are then integrated upward from the bed, so every cell conserves volume
  exactly, and η^{n+1} follows from the flux through the surface.
- `cell`: OpenFOAM's usual cell-centred pressure, with the free-surface
  condition applied as a Robin condition (below). For the same dispersion it
  needs more layers, up to ten times as many for short waves (section 5.2),
  and a step costs about two thirds of an interface step.

**Interface pressure matrix.** The unknowns are the interface values of all
cells plus one surface value per column. The flux through a side face depends
on the difference of the two centre values, so it couples the four
interfaces of its two cells (the bottom and top interfaces of the owner and
of the neighbour). Each cell couples its own two interfaces, and the
surface row holds the kinematic condition. The matrix is symmetric positive
definite, but it is not diagonally dominant where layers are thicker than
the horizontal spacing, and incomplete Cholesky (DIC) can then break down. NHFOAM solves it
with PCG and the `sigmaColumn` preconditioner. This preconditioner solves
the tridiagonal block of each column exactly (line relaxation in the
vertical), so it also handles thin layers and the strong vertical coupling
of breaking columns. On ordinary matrices it falls back to DIC, so a case can
name it in either layout. Three kinds of terms would need more couplings, so
they are lagged and updated in every non-orthogonal corrector:

- the non-orthogonal correction of the side faces;
- the part of the vertical flux through sloping σ-planes that comes from the
  gradient along the layer. The flux is split as in OpenFOAM's over-relaxed
  `corrected` Laplacian. If S_mid is the area vector of the cell's sloping
  mid-plane and A the column area (its vertical component), the implicit
  vertical coefficient carries |S_mid|² = A² + |S_mid,h|², not just A². The
  lagged part then holds no vertical pressure difference, and the iteration
  converges however steep the layers are. With A² alone, it diverged under
  the bore fronts of the breaking case (5.6);
- on processor boundaries, the couplings to the cell above the remote cell.
  The face is written in a compact form that bounds the exact one, and the
  difference is lagged, so the iteration converges.

**σ-mesh motion (ALE).** Each face of the `surface` patch defines one water
column. Points move only vertically:

    z = z_b + σ (η − z_b)

σ ∈ [0, 1] is taken from the initial mesh, so any vertical grading is kept.
η is stored per column and interpolated to the surface points with
horizontal inverse-distance weights, synchronised across processors. The
equations are solved in physical coordinates on the moving mesh. There are no
σ-transformation metric terms, and OpenFOAM's swept-volume mesh fluxes handle
space conservation.

**Semi-implicit free surface.** The kinematic condition

    (η^{n+1} − η̂)/a = φ_s/A_h

(where φ_s is the absolute flux through the surface face and A_h the
horizontal column area) is combined with the dynamic condition
p_rgh = g η^{n+1}. In the interface layout this is simply the equation of the
surface unknown of each column: with η^{n+1} = p_s/g and the relaxation
zones,

    A_h ((1 + a σ_z) p_s/g − η̂ − a σ_z η_t)/a = φ_s

In the cell layout the two conditions give a **Robin condition** for p_rgh
on the surface patch, implemented through OpenFOAM's `mixed` patch field:

    p_rgh_s  = f·refValue + (1 − f)·p_rgh_c
    refValue = g (η̂ + a σ_z η_t + a φHbyA_s/A_h)/(1 + a σ_z)
    f        = (1 + a σ_z)/(1 + a σ_z + β),   β = g a rAU_f |S_f| Δ_f / A_h

Either way, each pressure solve delivers q and η^{n+1} together. There is
no gravity-wave Courant limit, the matrix stays symmetric, and no pressure
reference is needed. Volume is conserved to round-off in closed basins.
Time integration follows `ddt(U)`: Euler, backward (BDF2, with
variable-Δt coefficients) or Crank–Nicolson (`nhCrankNicolson`, 6.40) for
both U and η. With backward
η̂ = (c₀ ηⁿ − c₀₀ ηⁿ⁻¹)/c and a = Δt/c, with Crank–Nicolson
η̂ = ηⁿ + ψ a (∂η/∂t)ⁿ and a = Δt/(1 + ψ). σ_z and η_t are the relaxation
rate and target of the forcing zones.

**Algorithm per time step** (PIMPLE):

1. Move the mesh to the extrapolated surface. Optionally, move it to the
   latest η in every outer corrector (`moveMeshOuterCorrectors`).
2. Rebuild the flux on the moved faces from the face velocity Uf, and make it
   relative to the mesh motion. In the first outer corrector, Uf is
   extrapolated from the last two time levels,
   (1 + r) Uf<sup>n</sup> − r Uf<sup>n−1</sup> with r = Δt/Δt₀
   (`fluxExtrapolation`, default with backward). Convecting with the flux of
   level n instead makes the scheme only first order in time for nonlinear
   waves: a solitary wave of H/h = 0.5 lost three times more height and fell
   0.8 m behind in 150 m (section 6.2).
3. Momentum predictor, with the pressure gradient of the last corrector.
4. Pressure correctors. Each one solves for the interface pressures and p_s
   (or, in the cell layout, sets the surface Robin coefficients from φHbyA
   and solves for p_rgh), then updates the flux, η^{n+1}, U and Uf.

**Wave generation and absorption.** Relaxation zones relax U and η towards a
target with rate σ(χ) = σ_max χⁿ, implicitly in both the momentum equation and
the surface condition. Type `wave` uses a linear (Airy) target and both
generates and absorbs waves. Type `sponge` uses still water and only absorbs.

**Moving bottom.** A prescribed displacement z_b = z_b0 + Δz(x, y, t) moves
the bottom points, and the σ-mesh follows. The new boundary condition
`nhMovingSlipVelocity` gives the fluid the bottom's normal velocity
(slip tangentially), so the flux through the bottom equals the swept volume.
The free-surface condition needs no change, because the surface flux already
contains the volume pushed up by the bottom. Two motions are built in:
- `uplift`: a box raised with an exponential (Hammack 1973), half-cosine or
  linear time history;
- `slide`: a rigid quasi-Gaussian slide moving down a plane slope with the
  law of motion s(t) = s₀ ln cosh(t/t₀) (Grilli & Watts 2005; Enet & Grilli
  2007).

**Breaking.** The default set (`breaking { model hybrid; }`, 6.17) keeps
the whole broken wave hydrostatic (`persistence wave`) and adds an eddy
viscosity with the depth as mixing length (`viscosity depth`), capped as
in SWASH (`nuLimit 1`), with the onset α = 0.6 (0.5 with two layers,
0.35 with one; 6.27, 6.31) and β = 0.3. The set before it (the front alone with the eddy
viscosity of Kennedy et al. 2000; 6.7) is `persistence threshold;
viscosity kennedy; betaFinal 0.15; Tstar 5; delta 1.2;`. For the
undertow, `verticalViscosity 0.01; rollerStress 1;` add the turbulence and
the roller stress of the breaking fronts (6.32), `rollerFlux 0.9;` the
mass flux of the roller (6.34) and `rollerMomentum 1;` its momentum flux
(6.36), and with the k–ω closure `kOmegaLF` `kSurfaceFlux 0.1;` lets the
turbulence of the breaking fronts in through the surface (6.42), all off
by default. The parts are
described in turn.

For breaking that is limited by steepness, in deep water or on an opposing
current, `onset slope` starts it where the front is steeper than `slopeOn`
(0.3; 6.25). A column starts breaking when ∂η/∂t > α√(gD) (Smit, Zijlema &
Stelling 2013; α = 0.6, and 0.4 by default with one layer, with which the
fronts steepen later, 6.17; with `persistence wave` α grows with the
layers, 6.27, 6.31, 6.38), or optionally when the horizontal velocity of its surface
cell in the direction of propagation exceeds B_k C (kinematic onset after
Barthelemy et al. 2018, `onset kinematic`). The crest speed C and the
direction n come from the front faces in the column and its two rings of
neighbours (∂η/∂t > 0, |∇η| > `crestSlope`): for a wave of permanent form
∂η/∂t = C|∇η| there, so C = Σ∂η/∂t / Σ|∇η| and n = −Σ∇η/|Σ∇η|. Without
front faces C = √(gD). The two rings stop at processor boundaries. A
column keeps breaking, and a neighbouring column joins it, while
∂η/∂t > η_t* (`persistence threshold`). With
`persistence crest` a breaking column keeps breaking until its surface
stops rising, i.e. until the crest has passed, and η_t* only decides
whether a neighbour joins: this is what SWASH does (its routine
`SwashBreakPoint`). With `persistence wave`, the default, the column stays breaking
through the whole wave: over the crest, down the back and under the next
front, and it is released at the next crest only if that front never rose
faster than β√(gD), i.e. when the wave has reformed. (Behind the crest a
rise slower than `riseFraction` β√(gD) does not count as a new front.) A
new column then joins only ahead of a steep front, next to a column of
that front whose surface is higher; otherwise the breaking region, which
now outlasts the front, would grow seawards to where the fronts reach β
instead of α. The broken wave is then a hydrostatic bore from its toe to
the next front (6.14). Without `betaFinal`,
η_t* = β√(gD) as in Smit et al. With `betaFinal`, η_t* falls from β√(gD) to
β_F√(gD) over the age t − t₀ of the breaking event, T* = T_s√(D/g), as in
the eddy-viscosity model of Kennedy et al. (2000); a column that joins next
to an older breaker takes over its age, so the age travels with the wave and
the breaking region grows over the face of a mature bore. The joining
neighbours include columns across cyclic patches and processor boundaries. Two
treatments act in the breaking columns (`model HFA`, `eddyViscosity` or
`hybrid` for both):

- *Hydrostatic front approximation (HFA).* The non-hydrostatic pressure is
  switched off: the vertical coupling of the column in the pressure matrix is
  multiplied by a large factor (`hydrostaticFactor`). In the interface layout
  this is the coefficient between the two interfaces of each cell, up to the
  surface unknown. In the cell layout it is an extra coupling across the
  layer faces plus a large mobility of the surface face. p_rgh is then
  uniform in the vertical (q = 0, since the surface value is g η), and the
  fluxes through the layer faces follow from continuity. The factor acts on
  the vertical difference of the pressure only. Scaling the face mobility
  itself would also scale the non-orthogonal correction on the sloping layer
  faces, i.e. the horizontal pressure gradient under a steep front, which
  drives spurious vertical fluxes.
- *Breaking eddy viscosity* (Kennedy et al. 2000). The momentum equation
  gets ∇·(ν_b∇u) with ν_b = B δ_b² D ∂η/∂t, B = min[max(η_t/η_t* − 1, 0), 1],
  δ_b = 1.2, uniform over the column. It acts through the side faces
  (horizontal mixing; `verticalMixing` puts a fraction 0–1 of ν_b on the
  layer faces, `yes`/`no` = 1/0), not
  through closed faces of dry columns, and is implicit in u. The
  non-hydrostatic pressure is kept.
- *Turbulence and roller of the breaking fronts, for the undertow*
  (optional, 6.32). `verticalViscosity M` puts ν_v = M D √(gD) on the
  layer faces of the breaking columns. `rollerStress R` gives the momentum
  that a rising breaking front loses to the water above the trough, the
  roller of the undertow models (Svendsen 1984b; Deigaard & Fredsøe 1989),
  τ/ρ = R ¾ g a² (∂η/∂t)/(D √(gD)) with a the rise since the last trough
  (over the passage of a bore of height H this adds up to g H³/(4D√(gD)),
  the momentum flux the bore dissipates), and takes the same momentum from
  the whole column, so the depth-integrated momentum is unchanged. Both
  grow with the age a_f of the breaking front, the time since the wave over
  the column started to break, as min(a_f/T*, 1) with T* = 5√(D/g)
  (`Tstar`, the breaking age of Kennedy et al. 2000): the turbulence that
  breaking leaves below the trough builds up over the transition region.
- *Mass flux of the roller, for the undertow* (optional, 6.34).
  `rollerFlux A` lets the roller pass a rising breaking front at the rate
  A 2a ∂η/∂t along the front (A H² per wave, A = 0.9 after Svendsen 1984a),
  grown with the age of the front. Each column keeps the running mean of
  this flux over `rollerTime` √(D/g) (50), and the surface layer carries
  it as a volume flux, which enters the continuity of the cells, the free
  surface, the convecting flux and the scalars, and which the water column
  returns. The convecting flux gives that water the velocity of the surface
  cell.
- *Momentum flux of the roller* (optional, 6.36). `rollerMomentum M` adds
  the momentum flux of the roller relative to the water under it,
  δ(c − u)² with δ = q/c (Schäffer et al. 1993), c = √(gD) and u the
  velocity of the surface cell along the front while the front rises:
  each column keeps the running mean of q(c − u)²/c over the time of the
  roller flux, and its divergence along the front, times M, acts on the
  surface layer. `rollerMomentumForm mean` takes Q(c − ū) instead, ū the
  running mean of the velocity of the surface cell, which is the roller
  term ρc²A/L of the radiation stress of Svendsen (1984a) less what the
  convecting flux already carries.
- *Turbulence through the surface of the breaking fronts* (optional, with
  the k–ω closure `kOmegaLF`, 6.42). `kSurfaceFlux C` gives the k
  equation a source in the surface cell of each rising breaking front,
  the flux C ¾ g a² (∂η/∂t)/D per unit area spread over the height of the
  cell, in the columns of the roller stress and grown with the age of the
  front as it is. Over the passage of a bore of height H the flux adds up
  to C g H³/(4D) per unit area and density, the share C of the energy the
  bore dissipates, as in the surface flux of k of Feddersen & Trowbridge
  (2005). `kSurfaceLength L` keeps ω of those cells at or above
  √k/(C_μ^¼ κ (L a + Δz/2)), a length scale of the turbulence at the
  surface (6.44).
  With `viscosity depth`, the default, the eddy viscosity is the one that
  SWASH's `BREAK` command adds in its breaking points instead: a mixing
  length equal to the depth,
  ν_b = n_f D² |S_h| with n_f = 1 (`nufac`) and the horizontal strain rate
  S_h² = 2u_x² + 2v_y² + (u_y + v_x)² of the column (|u_x| in two
  dimensions, as in SWASH).
  Either viscosity can be capped. SWASH keeps its breaking viscosity below
  the stability limit of its explicit scheme, ν_lim = 1/(2Δt Σ1/Δx_i²).
  `nuLimit 1` is that cap and the default with `viscosity depth`; other
  values are in units of it (`nuLimit 0.5`, `nuLimit 2`), and `nuLimit 0`,
  the default with `viscosity kennedy`, is no cap. In 3D the column area stands for Δx² = Δy², so on
  columns that are not square the cap is higher than SWASH's; in 2D Δx is
  the length of the column. `nuMax` caps ν_b at a value in m²/s. Here the term
  is implicit and does not need a cap for its own stability, but without
  one ν_b reaches hundreds of m²/s in single columns at the front of a
  large bore, and runs at prototype scale stopped there (6.15, 6.17). The
  log gives the number of capped columns at each step.

Subgrid turbulence comes from OpenFOAM's turbulence library. The LES
Smagorinsky model with `delta cubeRootVol` is the model NHWAVE uses for the
longshore current (Ma et al. 2012): ν_t = (C_s Δ)²√(2S:S) with
Δ = (Δx Δy Δσ D)^(1/3) and C_s = 0.168 for the default constants.

**Stratified flows.** With a `stratification` dictionary (section 3) one
or more scalars sᵢ (salinity, temperature, a dye) are transported and set
the density ρ = ρ₀(1 + Σ βᵢ(sᵢ − sᵢ₀)), with an optional quadratic term
for each. The buoyancy (ρ/ρ₀ − 1)g
enters the momentum equation (Boussinesq), and the pressure equation finds
the baroclinic pressure with it, so nothing is assumed hydrostatic. The
subgrid diffusivity of a scalar is ν_t/Pr_t, with its own Pr_t and
molecular diffusivity. With the Smagorinsky model this is the large-eddy
simulation of stratified shear flows that Zhou et al. (2017) run with
NHWAVE (5.13, 5.16, 6.21, 6.28).

The wave front then travels as a bore. The conservative momentum equation
with a TVD convection scheme dissipates its energy.

**Wetting and drying.** Dry columns keep a thin film (`minDepth`), as in
NHWAVE, and the mask is updated at the start of each step with NHWAVE's
rules: a dry column floods when a wet neighbour has a higher surface and more
than the film; a wet column dries when its depth is down to the film. Faces
between a wet and a dry column are closed: no flux, and the pressure gradient
treats them as walls, so still water stays at rest against a dry beach. Dry
columns (and puddles whose faces are all closed) are held at rest. What had
to change for the implicit free surface and the collocated mesh:

- *Positivity.* The pressure solve can draw more water from a shallow column
  than it holds; the side outflows of such a column are scaled down after the
  solve so that its surface stays at the film. Volume is conserved, unlike
  NHWAVE's clip `D = max(D, MinDep)`.
- *Upwind face depth.* The side fluxes carry the water depth of the upwind
  column, D_f = η_f − z_b,f with η_f the TVD (van Leer) reconstruction of the
  upwind surface (`faceDepth`; first-order upwind next to near-dry columns),
  as in the staggered schemes of Stelling & Duinmeijer (2003) and SWASH, and
  as NHWAVE's MUSCL–HLL fluxes do. With the centred depth of the mesh faces
  the fronts ran too slowly (run-up R/d = 0.41 instead of 0.51).
- *Supercritical faces.* Where the upwind column is supercritical (Fr > 1,
  `upwindFroude`), the predicted face flux is that of the upwind cell, as an
  HLL flux with both wave speeds positive. Blending it in below Fr = 1 makes
  the collocated mesh noisy.
- *Opened faces.* In the step after a column floods, its new faces only let
  water in; a lower neighbour gets at least the dam-break velocity
  ⅔√(g(D − minDepth)), so puddles drain downhill.

`postProcessing/wettingDrying/<t0>/shoreline.dat` holds the number of wet
columns, the highest wet bed and the highest surface on land at every step.
Section 6.6 compares the method with NHWAVE's and tests it.

**Bottom friction** (optional): a quadratic stress C_d |u_b| u_b on the
bottom cells, with constant C_d or C_d = g n²/D^(1/3) from a Manning
coefficient.

**Nonlinear waves.** The wave-making zones take a linear (Airy) target or a
stream-function wave of any height (Fenton 1988), whose Fourier coefficients
`validation/stream_function.py H T h [N]` computes (zero mass flux, i.e. with
the return current of a closed flume). In a flat flume the zone made the
wave of Ting & Kirby (1994), H = 0.125 m, T = 2 s, h = 0.4 m (Ursell number
27), with H = 0.1246–0.1249 m over 10 m and no beating of free harmonics.

**Convection.** For waves that do not break, use filtered central
differencing, `Gauss filteredLinear2V 0.2 0`: it damps as little as central
differencing, and its filter on grid-scale oscillations kept it stable in
40–65 s runs over the submerged bar and in 3D. The TVD scheme
`Gauss limitedLinearV 1` damps steep short waves even when they do not break
(8.5% of a standing wave at kD = 3π in 30 s, against 1.7%; section 6.1), but
bores need it. Where waves travel a long way before they break, use both:
`Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1` takes the
filtered scheme where the surface moves slowly against the long-wave speed
and the TVD scheme in steep fronts, in breaking columns and in thin water
(6.18). With two layers the TVD scheme alone took 5% of the height of
irregular waves in eight wavelengths, the blended one 1%, and the surf
zone of the breaking tests did not change. Plain central differencing
(`Gauss linear`) fails in long nonlinear runs and behind bores.

---

## 2. Building

You need the ESI OpenFOAM line (openfoam.com). The code builds and the
regression suite passes with v1912 and with v2412 (see *Compatibility*).

```sh
source /usr/lib/openfoam/openfoam2412/etc/bashrc   # or your own installation
./Allwmake
```

With the conda-forge package of v2412 (Linux), three settings are needed
that the package does not make: its headers are in
`include/OpenFOAM-2412/src`, its libraries look for the MPI version of
`libPstream` in `lib/sys-mpich` while it is installed in `lib/mpich-3.3`,
and the linker has to be told where that library is:

```sh
micromamba create -p ~/of2412 -c conda-forge openfoam=2412 gxx_linux-64 make
micromamba activate ~/of2412
ln -s include/OpenFOAM-2412/src $CONDA_PREFIX/src
ln -s $(basename $CONDA_PREFIX/lib/mpich-*) $CONDA_PREFIX/lib/sys-mpich
export FOAM_EXTRA_CXXFLAGS="-Wl,-rpath-link,$CONDA_PREFIX/lib/sys-mpich -Wl,-rpath,$CONDA_PREFIX/lib/sys-mpich"
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib/sys-mpich:$CONDA_PREFIX/lib
./Allwmake       # libraries and solver go into $CONDA_PREFIX/lib and bin
```

Without the second line a parallel run takes the serial `libPstream` of
the package, and without the third the link of the solver fails with
undefined references to `Foam::reduce`.

This builds:

| target | what |
|---|---|
| `libNHFOAM` | σ-column structure, mesh motion, the interface pressure matrix and the `sigmaColumn` preconditioner, wave theories (linear, irregular, stream function, measured time series), relaxation zones, seabed motion, the conditions `nhMovingSlipVelocity`, `nhWaveVelocity` (boundary wavemaker) and `nhStressFreeVelocity` (surface without tangential stress), the source `resistanceTurbulence` (turbulence of stems and stones in a RAS model) |
| `libNHFOAMturbulenceModels` | `kOmegaLF`: k–ω (Wilcox 2006) with the stabilisation of Larsen & Fuhrman (2018), and the source of k of the breaking fronts (`kSurfaceFlux`) when the solver provides it |
| `NHFOAM` | the solver |
| `nhSetWaves` | initial conditions: `standing`, `solitary`, `linear`, `circularMode` |

*Compatibility.* The code is built and run with OpenFOAM v1912 (from
source) and v2412 (the conda-forge package, gcc 16), from the same
sources. Two changes made the port: the solver performance of the
interface pressure is stored through `mesh.data()` where the mesh has
one (`meshState`, newer versions) and in the mesh itself otherwise,
chosen at compile time, and the solver includes `unitConversion.H`,
which v2412 no longer brings in. With v2412 the 31 regression cases give
the stored gauge records of v1912 to the last digit written (one value
of the turbulence of the pores, ν_t, differs by 3·10⁻⁸ m²/s), the seven
restarts reproduce the continuous runs to 4·10⁻¹¹ m, and the seven
parallel runs, with MPICH, the serial runs to 5·10⁻⁷ m, as with v1912
and Open MPI. The case `tkk` of 6.42, added later, gives the record of
v1912 to 10⁻¹⁰ with v2412, its restart the continuous run to 5·10⁻¹¹ m
and its parallel run the serial run to 3·10⁻⁷ m. The case `tkbed` of
6.45 does the same (10⁻¹⁰, 4·10⁻¹¹ m and 3·10⁻⁷ m, with 7·10⁻¹⁰ m²/s² in
the bed shear stress of the parallel run), and the case `sedwave` of
6.46 gives the record of v1912 to the last digit written (4·10⁻¹¹ m and
3·10⁻⁷ m, with 10⁻⁹ m²/s² in the skin friction of the parallel run).
The case `sedmix` of 6.47 does that too, with its record of the
suspended load (no difference in the load of the restart, 6·10⁻⁷ of the
largest load in the parallel run), and so does the case `sedirr` of
6.48, with its record of the concentration at heights (no difference in
the restart, 3.5·10⁻⁶ m at the gauge of the parallel run, as with
v1912).
Releases after v2412
have not been tried. `./Allwclean`
removes the build.

*Tests.* `validation/regression.py <workDir>` runs thirty-eight short cases (about
13 minutes with its checks, 7 of them for the cases: standing and solitary waves, the boundary wavemaker
with regular and irregular waves and with measured elevation and paddle
records, a dam break and the run-up with wetting and drying, breaking on
Ting & Kirby's beach with two breaking sets, with the vertical viscosity and roller stress of 6.32, with the mass flux of the roller of 6.34 and with its momentum flux of 6.36, with the blended convection scheme and the time scheme `nhCrankNicolson` of 6.40, with the k–ω model, the flux of k and the surface without stress of 6.42, with the k–ω model on a no-slip bed with the quadratic friction and the record of the bed shear stress of 6.45, with sand and the skin friction of the wave boundary layer of 6.46, with the near-bed mixing of the waves of 6.47, irregular waves over sand with the record of the concentration at heights of 6.48 and the time-averaged stress of 6.49, a basin with gauges interpolated between the columns (6.50) and with a bed displacement read from files (6.51), the k–ω model, k–ε with the turbulence of stems in a channel flow and of the pores of a block under waves, a lock exchange with salinity and the Smagorinsky model, one with salinity and temperature, waves on a current, short-crested waves with their bound long waves between periodic sides, station records at a boundary, suspended sediment, a migrating hump, a sand-laden channel flow with van Rijn's closures, a bottom uplift and a triangulated
beach) and compares their gauge records with the
stored references (`regression_ref.json`). It also checks that a parallel
run (2 processors, the breaker crossing the processor boundary) and a run
restarted at half time reproduce the serial, continuous run (with Open
MPI or MPICH), that the recorded bed shear stress is the one of the
recorded velocity of the bottom layer, that the recorded skin
friction of the sediment under waves is the one of its law (6.46), and
that the suspended load with the near-bed mixing of the waves is that
of a resolved column (6.47), and that the record of the concentration at
heights is the profile of the bottom cell and keeps the balance of the
load (6.48), that the interpolated gauges are the interpolation of the
written elevation (6.50), and that the bottom of the mesh is the
interpolation of the files of the bed motion (6.51).
`--update` stores new references.

---

## 3. Setting up a case

**Mesh.** Use a vertical extrusion between a top patch (`surface`) and a
bottom patch (`bottom`). Mesh points must lie on vertical lines. Any of these
works:

- `blockMesh` with vertical block edges (sloping bottoms are fine);
- `extrudeMesh` from a 2D mesh;
- gmsh `Extrude {…} {Layers{n}; Recombine;}`, then `gmshToFoam`
  (triangles become prisms; `validation/unstructured.py` has two examples,
  a beach on a triangulated strip and a cylinder in a mesh refined around
  it, with the points then moved onto the bathymetry).

Build the bathymetry into the mesh, with the top of the mesh at the still
water level. The solver detects the columns at start-up and reports
`Sigma columns: N columns ..., layers per column n`. Periodic lateral
boundaries are pairs of `cyclic` patches (the tutorial `longshoreCurrent`);
the field files then need their constraint entries,
`#includeEtc "caseDicts/setConstraintTypes"` in `boundaryField`.

**Layers.** With the interface pressure (the default), uniform layers are
best: 2 layers keep the period error of standing waves within 0.6% up to
kh = 7 and 3 layers within 0.21% (section 5.2). Refining the layers towards
the surface does not help in this layout. With `pressureLocation cell`, many
more layers are needed (about 20 at kh = 7), and a blockMesh `simpleGrading`
of 0.25–0.5 in z (top layer a quarter to half the bottom one) cuts the
period error at kh = 5 from 5.8% to 2.1% with 5 layers.

**Fields** (`0/`):

| field | `surface` | `bottom` / walls | notes |
|---|---|---|---|
| `U` | `zeroGradient` | `slip` or `noSlip` | |
| `p_rgh` | **`mixed`** | `fixedFluxPressure` | the mixed coefficients are overwritten by NHFOAM; in the interface layout, walls and bottom must be flux conditions (`fixedFluxPressure` or `zeroGradient`) |
| `eta` | `zeroGradient` | `zeroGradient` | free-surface elevation; one value per column (all cells of a column carry it) |

Outputs: `eta`, `q` (non-hydrostatic pressure), `p` (total p/ρ), `p_rgh`, `U`,
and in the interface layout `pI` (p_rgh on the bottom interface of each
cell); with breaking `breaking` (1 in breaking columns) and `nuBreaking`, and
with `averaging` the time averages `UMean` and `etaMean` (averaged at fixed
σ; with uniform layers the layer average of `UMean` in a column is the mean
depth-averaged velocity).

**Restarts.** With the fields NHFOAM writes its state: the time levels of η
(`etaOld`, `uniform/NHFOAMState`), the face velocities of the last two
levels (`Uf`, `UfN`), the surface pressure unknowns (`pSurf`), the breaking
flags and ages (`breakingAge`) and the averaging time. A run restarted from
a written time keeps the mesh it was written with and continues as if it had
not stopped (Ting & Kirby with breaking and wetting and drying, restarted
after 6 s: η within 6·10⁻¹⁴ m of the continuous run after another 6 s;
bottom uplift within 10⁻¹⁸ m). This needs the fields written at full
precision (`writePrecision 17`, or `writeFormat binary`): with 10 digits the
truncated state differs by 10⁻¹⁰ relative, and in breaking runs the on/off
breaking flags can turn that into millimetres within seconds. Without the
state (older output) it starts afresh: Euler first step, mesh placed on η.

**`constant/NHFOAMProperties`:**

```c++
surfacePatch    surface;     // top patch (default: surface)
bottomPatch     bottom;      // bottom patch (default: bottom)
minDepth        1e-4;        // smallest depth used to place mesh points
stillWaterLevel 0;           // reference for relaxation-zone targets
pressureLocation interface;  // pressure on the layer interfaces (default) or
                             // at the cell centres (cell)

gauges                       // free-surface time series of the nearest column
{                            // -> postProcessing/gauges/<t0>/eta.dat
    G1  (5.7 0 0);
}
gaugeInterpolation nearest;  // or linear: eta interpolated at the gauge
                             // between the columns (6.50); the velocity,
                             // stress and concentration records keep the
                             // nearest column
gaugeVelocity   no;          // yes: also U.dat with the depth-averaged,
                             // surface-layer and bottom-layer velocity
gaugeBedStress  no;          // yes: also tauBed.dat with the bed shear
                             // stress over the density [m2/s2] as the
                             // momentum equation has it: bottomFriction
                             // and the stress of a no-slip bottom patch;
                             // with sediment also tauSkin.dat, the skin
                             // friction that the sediment takes and the
                             // velocity of the bottom cell (6.46), and
                             // sedLoad.dat, the suspended load of the
                             // column, the concentration of its bottom
                             // cell and its suspended transport (6.47)
gaugeConcentrationHeights (0.015 0.05 0.1);
                             // with a suspended load: sedConc.dat, the
                             // concentration at these heights above the
                             // bed [m] at the gauge columns, along the
                             // exponential profile between two cell
                             // centres and, with waveMixing, along the
                             // profile that the bottom cell carries
                             // (6.48)

forcingZones
{
    inlet                    // generation + absorption
    {
        type        wave;
        start       (8 0 0); // sigma = 0 here ...
        end         (0 0 0); // ... sigmaMax here
        sigmaMax    20;      // [1/s]
        exponent    2;
        waveHeight  0.02;  wavePeriod 2.02;  depth 0.4;
        direction   (1 0 0);
        rampTime    4.04;
        // returnCurrent no;  // default yes (linear, irregular): -M/h,
        //                    // M = g a^2/(2c), so the target carries no
        //                    // net volume (closed flume, as NHWAVE)
        // secondOrder yes;   // irregular waves: the bound long waves of
        //                    // all pairs of components (default no)
        // secondOrderCutoff 0.5;  // [Hz] highest difference frequency
        //                    // (default: all)
        // theory streamFunction; waveNumber ...; uMean ...;
        // etaCoeffs (...); psiCoeffs (...);  <- validation/stream_function.py
        // theory irregular;  Hs 0.03;  Tp 1.5;  gamma 3.3;  // JONSWAP
        // nFrequencies 100;  fMin 0.33;  fMax 2;  seed 1;
        // nDirections 11;  spreading 10;  maxAngle 60;     // cos^2s((th-th0)/2)
        // summation single;  // every component has its own frequency
        //                    // (default); double: all directions at every
        //                    // frequency, which locks their phases (6.26)
        // periodicWidth 5.6; // directions moved to fit a periodic width
        // components ((0.01 1.5 0 0) (0.005 1.2 20 1.3)); // or explicit:
        //                    // amplitude [m], period [s], angle [deg], phase
    }
    outlet
    {
        type        sponge;
        start       (46 0 0);
        end         (54 0 0);
        sigmaMax    20;
        // relaxEta false;   // damp the velocity only and keep the water
                             // volume (e.g. ahead of a truncated beach, where
                             // the wave setup must not be drained)
    }
}
```

Optional entries in the same file:

```c++
breaking
{
    model       hybrid;      // HFA | eddyViscosity | hybrid (both) | none
                             // the entries below are the defaults
    onset       etaT;        // etaT | kinematic
    alpha       0.6;         // onset:       d(eta)/dt > alpha sqrt(g D);
                             //   default with persistence wave 0.6 with
                             //   three layers, 0.7 with five, 1.0 with
                             //   ten or more (6.38), 0.5 with two, 0.35
                             //   with one (6.31); otherwise 0.6, 0.4
                             //   with one layer
    alphaVisc   0;           // > 0: eddy viscosity before the onset, the
                             //   ramp of Kennedy et al. from alphaVisc
                             //   sqrt(g D) in the columns that do not
                             //   break (6.38; off)
    hydrostaticDelay 0;      // > 0: the rising front of a breaker younger
                             //   than this times sqrt(D/g) keeps the
                             //   non-hydrostatic pressure, the columns
                             //   behind the crest turn hydrostatic at once
                             //   (6.39; off, 2 tested)
    newWave     yes;         // with persistence wave: a wave that arrives
                             //   from non-breaking columns has to meet
                             //   the onset itself (6.27); no: the rules
                             //   before, where the breaking region moved
                             //   seawards with every wave
    Bkin        0.85;        // kinematic onset: u_s.n > Bkin C, crest speed
    crestSlope  0.01;        //   C from the front faces steeper than this
    beta        0.3;         // persistence: d(eta)/dt > beta  sqrt(g D)
    persistence wave;        // wave: a column stays breaking through the
                             //   whole wave, until the crest of a wave
                             //   whose front stayed below beta sqrt(g D);
                             //   crest: it stops when the crest has
                             //   passed (SWASH), and beta only lets
                             //   neighbours join; threshold: it stops
                             //   below beta sqrt(g D)
    riseFraction 0.5;        // wave: behind the crest, a rise slower than
                             //   this times beta sqrt(g D) is no new front
    viscosity   depth;       // eddy viscosity: depth (nu_b = nufac D^2
                             //   |S_h|, SWASH's BREAK) | kennedy
    nufac       1;           // depth: factor
    nuLimit     1;           // cap of nu_b in units of the explicit
                             //   stability limit 1/(2 dt sum(1/dx_i^2)):
                             //   1 is SWASH's cap (default with depth),
                             //   0 none (default with kennedy)
    nuMax       0;           // cap of nu_b [m2/s]; 0 none (default)
    // betaFinal 0.15;       // optional: persistence threshold falls from
    // Tstar     5;          //   beta to betaFinal over Tstar sqrt(D/g)
    delta       1.2;         // kennedy: nu_b = B delta^2 D d(eta)/dt
    verticalMixing 0;        // fraction of nu_b between the layers
                             //   (yes = 1, no = 0)
    verticalViscosity 0;     // eddy viscosity M D sqrt(g D) between the
                             //   layers of the breaking columns, M this
                             //   value (0.01 in undertow models; 6.31),
                             //   grown over the age of the breaking front
    rollerStress 0;          // R: the momentum a breaking front loses goes
                             //   to the water above the trough (the
                             //   roller) and is taken from the column;
                             //   1 is the bore's loss (6.32)
    rollerFlux  0;           // A: mass flux of the roller, A H^2 per wave
                             //   carried by the surface layer (0.9,
                             //   Svendsen 1984a; 6.34)
    rollerTime  50;          // its running mean over rollerTime sqrt(D/g)
    rollerMomentum 0;        // M: momentum flux of the roller relative to
                             //   the water under it, delta (c - u)^2
                             //   (Schaffer et al. 1993), times M (6.36)
    rollerMomentumForm front; // or mean: Svendsen's rho c^2 A/L
    kSurfaceFlux 0;          // C: a share C of the energy the breaking
                             //   fronts lose enters their surface cells
                             //   as k (kOmegaLF only; 0.1, or 0.05
                             //   with the roller; 6.42)
    kSurfaceLength 0;        // L: with kSurfaceFlux, omega of those cells
                             //   not below that of the mixing length
                             //   kappa (L a + dz/2); 0: omega free (6.44)
    hydrostaticFactor 1000;  // extra vertical coupling in HFA columns
}

averaging                    // time averages UMean and etaMean, written
{                            // with the fields
    timeStart   95;
    // fields   (k nut C shields);  // also <name>Mean of these scalar
                             // fields (turbulence, sediment)
}

etaMax          yes;         // highest free surface of each column while it
                             // is wet, written as the field etaMax (columns
                             // never wet keep their bed): inundation, run-up

surfaceSnapshots (15.3 15.8 16.3); // x, y, bed and eta of every column at
                             // the steps nearest to these times [s] ->
                             // postProcessing/surface/<t>.dat (shorelines
                             // without writing the full fields)

discharge                    // flux through vertical sections, e.g. over a
{                            // crest (overtopping) -> postProcessing/
    crest                    // discharge/<t0>/discharge.dat: Q [m3/s],
    {                        // positive along the normal, and its time
        point   (12 0 0);    // integral V [m3] for every section
        normal  (1 0 0);     // horizontal normal of the plane
        // box  (11 0 -1) (13 5 1);  // only faces with their centre inside
    }
}

forces                       // pressure force on patches [N] and its moment
{                            // [N m] -> postProcessing/forces/<t0>/<name>.dat
    wall
    {
        patches (right);     // walls, a cylinder, the bed
        origin  (0 0 -1);    // point of the moment (default the origin)
        rho     1000;        // density (default)
        // box  (0 0 -1) (1 5 1);    // only faces with their centre inside
    }
}

stratification               // density from transported scalars
{
    scalars
    {
        S                    // name (file 0/S with boundary conditions)
        {
            beta        7.6e-4;  // (1/rho0) d(rho)/dS at the reference
            reference   0;       // S of the reference density
            kappa       1e-9;    // molecular diffusivity [m2/s]
            Prt         1;       // turbulent Prandtl (Schmidt) number
        }
        T                    // a second scalar, here temperature
        {
            beta        -2.1e-4; // thermal expansion: negative
            beta2       0;       // quadratic term, rho/rho0 - 1 =
                                 //   beta (T - ref) + beta2 (T - ref)^2
            reference   20;
            kappa       1.4e-7;
        }
        // dye { beta 0; }   // a passive tracer
    }
    // one scalar can also be written as before:
    // field S;  beta 7.6e-4;  S0 0;  kappa 1e-9;  Prt 1;
}

sediment                     // suspended load, bedload and bed change
{
    d50         2e-4;        // grain diameter [m]
    density     2650;        // of the grains [kg/m3]
    porosity    0.4;
    // settlingVelocity 0.02;  default: Soulsby (1997) from d50
    // criticalShields  0.05;  default: Soulsby & Whitehouse (1997)
    // ks       5e-4;          skin roughness, default 2.5 d50
    suspended   yes;
    pickup      vanRijn;     // vanRijn (pick-up function) | reference
                             // (reference concentration at
                             // referenceHeight) | cohesive (erosionRate,
                             // tauCe, tauCd) | none
    bedload     vanRijn;     // none | MPM | vanRijn | grass (A, m)
    slopeFactor 1;           // q_b -= slopeFactor |q_b| grad z_b
    bedChange   yes;
    morFac      1;           // factor on the bed change
    morStart    0;           // bed change from this time [s]
    // reposeAngle 32;       // avalanching above this slope [deg]
    // erodibleRange (5 1e9); thickness 0.1;   loose bed in a range of x
    // fast flows over sand (6.30):
    // pickupDamping yes;    // van Rijn et al. (2019): pick-up/theta for
    //                       //   Shields numbers theta > 1
    // hinderedSettling yes; // w_s (1 - C)^n, n from the particle Reynolds
    //                       //   number, or hinderedExponent 4;
    // densityCoupling yes;  // the suspension drives the flow
    // van Rijn's method (6.24):
    // skinFriction depthAveraged;  u*' = sqrt(g) u/C', C' = 18 log(12 D/ks)
    //                              (or efficiency: the local stress of the
    //                              flow times (C/C')^2, totalRoughness)
    // under waves (6.46):
    // skinFriction wave;           the log law at the edge of the wave
    //                              boundary layer, where it has the wave
    //                              friction factor, for the velocity there
    // wavePeriod 2;                period of the waves [s], needed by it
    // waveAveraging 5;             periods of the running mean and
    //                              amplitude of the near-bed velocity
    // waveFrictionMax 0.3;         upper bound of the wave friction factor
    // waveMixing yes;              near-bed mixing of the waves (van Rijn
    //                              2007) and a bottom cell that carries
    //                              the load of its profile (6.47); needs
    //                              wavePeriod, and belongs with pickup
    //                              reference
    // waveMixingCoeff 0.018;       coefficient of that mixing
    // waveMixingLayerMin 0.1;      limits of the thickness of the mixing
    // waveMixingLayerMax 0.5;      layer [m], twice the wave boundary layer
    // waveMixingLayer 0.05;        or the thickness itself [m]
    // waveRoughness 5e-4;          wave roughness of that boundary layer
    //                              (default ks)
    // waveMixingAmplitude rms;     amplitude of the near-bed velocity in
    //                              that mixing: sqrt(2) rms (rms, the
    //                              amplitude of a regular wave) or 2 rms
    //                              (significant, the amplitude that goes
    //                              with the significant height of
    //                              irregular waves; 6.48), also of the
    //                              time-averaged stress below
    // referenceStress timeAveraged;  the reference concentration from the
    //                              time-averaged effective stress of van
    //                              Rijn (2007) in place of the skin
    //                              friction of each time step (6.49);
    //                              needs skinFriction wave and pickup
    //                              reference (default instantaneous)
    // waveEfficiency 0.17;         efficiency of its wave part (default
    //                              0.7/D* between 0.14 and 0.35)
    // referenceHeight 0.0125;      level a of the reference concentration
    // pickupHeight 4.6e-4;         bed level of the pick-up function
    //                              (2 d50; Rouse profile up to the centre
    //                              of the bottom cell)
    // beta vanRijn;                factor on the turbulent mixing of the
    //                              sediment: 1 + 2 (w_s/u*)^2 up to betaMax
    //                              (default), or a number (1 in 6.24)
    // mixingDamping vanRijn;       damping of that mixing by the
    //                              suspension (default none)
    // shearStressDeviation 0.21;   [Pa] fluctuating skin stress (default 0)
    // nu 1.14e-6;                  viscosity of the water (D*, w_s)
    // settlingFlux exponential;    settling and mixing through the layer
    //                              faces (default; or scheme)
    // pickupFactor 1; bedloadFactor 1;   calibration factors
}

channelMixing                // eddy viscosity of an open-channel flow:
{                            // kappa u* z (1 - z/D) below mid-depth,
    ks          0.025;       // kappa u* D/4 above (van Rijn 1984)
}

vegetation                   // rigid stems: drag and inertia on the flow
{
    meadow
    {
        xRange    (10 18);   // horizontal extent (default: everywhere)
        yRange    (0 5);
        height    0.25;      // canopy height above the bed (default: up
                             //   to the surface)
        density   1110;      // stems per m2 of bed
        diameter  0.052;     // width of a stem seen by the flow
        Cd        0.5;       // drag coefficient
        Cm        0;         // inertia coefficient (default 0)
        area      1.6e-6;    // cross-section of a stem for the inertia
                             //   (default pi diameter^2/4)
        vertical  no;        // drag on the vertical velocity too, as
                             //   NHWAVE has it (default: horizontal only)
        Cfk       1;         // with a k-epsilon or k-omega model: the
        Cfe       1.85;      //   work of the drag makes turbulence
                             //   (defaults; Cfk 0: none; 6.35)
    }
}

porosity                     // rubble: U is the filter velocity
{
    breakwater
    {
        xRange    (5 6.6);   // extent (default: everywhere); yRange and
                             //   zRange likewise
        profile   ((5 -0.4) (5.6 -0.1) (6 -0.1) (6.6 -0.4));
                             // or the top of the structure z(x); it
                             //   reaches down to the bed
        n         0.49;      // porosity
        D50       0.0159;    // stone size
        alpha     200;       // laminar coefficient (default)
        beta      1.1;       // turbulent coefficient (default)
        gamma     0.34;      // added mass (default)
        KC        0;         // Keulegan-Carpenter number; or
        period    0;         //   wave period, KC = |U| period/(n D50)
        // linear 0.5; quadratic 20;   // or a [1/s] and b [1/m] directly
        turbulence yes;      // with a k-epsilon or k-omega model: the
        kInf      3.7;       //   turbulence of the pores (defaults;
        epsInf    39;        //   needs D50; 6.35)
    }
}

wettingDrying                // moving shorelines (pressureLocation interface)
{
    minDepth         0.005;  // film of the dry columns [m]
    tolerance        1e-6;   // drying when D - minDepth <= tolerance
    faceDepth        vanLeer;// depth of the side fluxes: upwind | minmod |
                             // vanLeer | MC | mesh (centred)
    faceDepthBelow   1e15;   // ... only where a column is shallower [m]
    upwindFroude     1;      // upwind predicted flux above this Froude
                             // number (0: off)
    hydrostaticDepth 0;      // q = 0 in columns shallower than this [m]
}

bottomFriction               // quadratic bottom stress
{
    Cd          0.006;       // or: manning 0.012;  or: ks 0.0008; (log
                             // law [kappa/ln(30 z1/ks)]^2 at the centre z1
                             // of the bottom cell, NHWAVE's Zob)
}

bottomMotion                 // prescribed seabed motion
{
    type        uplift;      // or slide, file (src/NHFOAM/bottomMotion)
    min         (-0.305 -1 0);
    max         ( 0.305  1 0);
    amplitude   0.0005;      // [m], + up
    history     exponential; // exponential | halfCosine | linear
    riseTime    0.1;         // [s]
}

bottomMotion                 // rigid slide on a plane slope
{
    type        slide;
    centre      (0.551 0 0); // initial horizontal position of the centre
    direction   (1 0 0);     // down-slope direction
    slopeAngle  15;          // [deg]
    thickness   0.082;       // T, normal to the slope
    length      0.395;       // b, along the slope
    width       0.680;       // w, across (<= 0: 2D slide)
    epsilon     0.717;       // shape parameter of the sech^2 profile
    terminalVelocity     1.70;   // u_t: s(t) = (u_t^2/a_0) ln cosh(a_0 t/u_t)
    initialAcceleration  1.12;   // a_0
    // stopDistance      2.1;    // the slide is brought to rest at this
    // stopLength        0.1;    //   distance along the slope, over
    //                           //   stopLength (default: it never stops)
}

bottomMotion                 // displacement read from files (6.51)
{
    type        file;
    directory   "constant/bottomMotion"; // x, y (optional), times, 0, 1, ...
    timeInterpolation  pchip;    // or linear
}
```

*Stratification.* Every scalar needs its `div(phi,S)` in `fvSchemes` (a
bounded scheme such as `Gauss limitedLinear 1`) and a solver in
`fvSolution` (`"(S|T|SFinal|TFinal)"`). `rhoPrime` (ρ/ρ₀ − 1) is written with the fields. For an LES
`constant/turbulenceProperties` selects `LESModel Smagorinsky` with `delta
cubeRootVol`; C_s = 0.2 is `Ck 0.1188` with `Ce 1.048`
(C_s² = C_k √(C_k/C_e)). `validation/stratified.py` and
`validation/two_scalars.py` write complete cases.

*Sediment.* The volume concentration C is carried by the flow, settles at
w_s and mixes with ν/Sc + ν_t/Sc_t:

    ∂C/∂t + ∇·((u − w_s k) C) = ∇·((ν/Sc + ν_t/Sc_t) ∇C)

Nothing passes the free surface. At the bed the pick-up E enters the bottom
cells and the deposition w_s C_b leaves them. The skin friction is the log
law at the centre of the bottom cell, u* = κ u₁/ln(30 z₁/k_s), with the
Shields number θ = u*²/((s − 1) g d₅₀) and the transport stage
T = θ/θ_cr − 1. The pick-up is E = 0.00033 √((s − 1) g d₅₀) D*^0.3 T^1.5
(van Rijn 1984), or the upward flux E = w_s c_a of the reference
concentration c_a = 0.015 (d₅₀/a) T^1.5/D*^0.3 at the height a (van
Rijn's E_a method of 1986). The pick-up acts at a level a above the bed
(`pickupHeight` or `referenceHeight`), and the concentration there follows
from the bottom cell, c(a) = R C₁, with the equilibrium profile between a
and the cell centre z₁ (a Rouse profile with the mixing coefficient of the
bottom cell, parabolic below z₁). With z₁ above a, a layer of constant flux
joins the two levels and the net flux into the cell is (E − w_s R C₁)/R;
with z₁ below a it is E − w_s R C₁. So the load does not depend on the
height of the bottom cell. `skinFriction depthAveraged` takes u*′ from the
depth-averaged velocity and C′ = 18 log(12 D/k_s), as van Rijn does, so it
does not depend on the layers; `efficiency` takes the bed stress of the
flow from the log law at the bottom cell with `totalRoughness` and
multiplies it by (C/C′)², which follows the near-bed velocity where the
flow speeds up or slows down. `skinFriction wave` is for waves on layers
of centimetres, where the boundary layer of the waves is millimetres
thick and the log law at the cell centre has a third to a half of the
skin friction (6.45). It takes the log law at the edge of the wave
boundary layer, the level where the log law has the wave friction factor
of Soulsby (1997) for the running amplitude of the velocity of the
bottom cell, with the running mean of that velocity brought down to the
level by the log law and the rest of it kept (6.46). A steady flow keeps
the log law at the cell centre with it, and so does a bottom cell that
is thinner than the boundary layer. With `shearStressDeviation σ′` the skin
stress fluctuates (van Rijn 1986): T^1.5 and T^2.1 are averaged over a
Gaussian of standard deviation σ′ about the mean stress, the pick-up
counting both directions and van Rijn's bedload going with the sign of
the stress; where the mean stress is below the critical one the
fluctuations still pick up sand. The sediment mixes with β φ times the
turbulent part of the mixing (ν_t/Sc_t and the channel mixing), with β
van Rijn's (1984) 1 + 2 (w_s/u*)² up to `betaMax` (the default; 1 without
the channel mixing) or a number,
and φ = 1 or, with `mixingDamping vanRijn`, the damping by the suspension
1 + (C/0.65)^0.8 − 2 (C/0.65)^0.4 (van Rijn 1984). The settling and the
mixing through the layer faces are fitted exponentially (Allen & Southwell
1955): the settling takes the mean of the two cells and the face mixes
with D_m (P/2) coth(P/2), with D_m the logarithmic mean of the two cells
and P = w_s δ/D_m. That is the flux of the exact steady profile between
the two cell centres, so a Rouse profile is reproduced at the cell
centres whatever the layer height (6.24); `settlingFlux scheme` takes the
scheme of `div(phiC,C)` for the settling instead.
`waveMixing yes` is for sand under waves on layers of centimetres, where
the turbulence of the bottom cell knows nothing of the wave boundary
layer and the suspended load would follow the height of that cell
(6.47). It puts the near-bed mixing of van Rijn (2007) on the faces
between the layers within δ_s of the bed, ε_w = 0.018 β_w δ_s U_w, with
δ_s twice the thickness of the wave boundary layer (within
`waveMixingLayerMin` and `waveMixingLayerMax`, 0.1 and 0.5 m, and half
the depth at most), combined with the turbulent mixing as
√(ε_c² + ε_w²). The bottom cell then carries the load of the equilibrium
profile between the level a and its top, in place of the value of that
profile at its centre. U_w is the running amplitude of the velocity of
the bottom cell, as for `skinFriction wave`, and T is `wavePeriod`. In
van Rijn's model this mixing acts above a reference level of 1 cm or
more, with his reference concentration there, so the option belongs
with `pickup reference`. Van Rijn gives his coefficients for the orbital
velocity of the significant wave height. Under irregular waves
`waveMixingAmplitude significant` takes twice the rms of the velocity of
the bottom cell for U_w in the mixing, where the default takes √2 times
the rms, the amplitude of a regular wave (6.48).
`referenceStress timeAveraged` takes the reference concentration of the
time-averaged effective stress of van Rijn (2007), the log law of the
mean velocity of the bottom cell plus μ_w f_w U_w²/4 with his friction
factor of `waveRoughness`, in place of the skin friction of each time
step (6.49), with A_w the peak orbital excursion. Against the
measurements of 6.48 it gave six of eight Delta Flume tests within a
factor of two and raised the concentrations under weak waves, with van
Rijn's inputs for ripples. It stays off by default.
`gaugeConcentrationHeights` (in `NHFOAMProperties`, next to the gauges)
writes the concentration at given heights above the bed at the gauge
columns to `sedConc.dat`. Between two cell centres it follows the
exponential profile that joins them, above the centre of the top cell it
is the value of that cell, and below the centre of the bottom cell it is
the value of that cell or, with `waveMixing`, the profile that the cell
carries above the level of its exchange with the bed. A sample taken a
few centimetres above the bed lies inside the bottom cell of most
meshes, so the record is what such a sample compares with.
`cohesive` has E = M (τ_b/τ_ce − 1)/ρ_s and deposition below τ_cd. The
bedload is 8 (θ − θ_cr)^1.5 √((s − 1) g d₅₀³) (Meyer-Peter & Müller), van
Rijn's 0.053 √((s − 1) g) d₅₀^1.5 T^2.1/D*^0.3, or A |u|^(m−1) u with the
depth-averaged velocity (Grass), along the near-bed velocity and down the
slope. The bed follows

    (1 − p) ∂z_b/∂t = morFac (−∇·q_b + w_s C_b − E)

per column, with the bedload of the faces from a TVD interpolation
(`bedloadScheme vanLeer`), and the σ-mesh follows the bed. The velocity in
these formulas is taken from the face fluxes (5.15). The bed stays fixed in
the columns at boundaries with a prescribed velocity (`fixedBedPatches` for
another choice). `0/C` is optional (zero with zero-gradient boundaries, which
at an inflow means the concentration of the interior). `fvSchemes` needs
`div(phiC,C)` (a bounded scheme) and `fvSolution` a solver for `C`. The
fields `C`, `bedChange`, `qBed` and `shields` are written, and the log has
the suspended volume, the bed solids and the eroded and deposited volumes.
With `densityCoupling` the suspension enters the buoyancy term as (s − 1) C.
`validation/sediment.py` writes complete cases.

*Currents and nesting.* A wave dictionary (boundary wavemaker or wave zone)
takes a steady current under the waves:

```c++
wave
{
    theory      linear;  waveHeight 0.02;  wavePeriod 1.2;  depth 0.5;
    current     (-0.1 0 0);  // depth-averaged current [m/s]
    // currentRampTime 15;   // default: rampTime
    // currentRoughness 1e-4;  logarithmic profile with this z0
}
```

`wavePeriod` is the period at a fixed point. The wave number follows from
(ω − k·U)² = g k tanh(kh) and the orbital velocity from the intrinsic
frequency ω − k·U; a component that the current blocks is an error. With
`waveHeight 0` the patch lets a current in or out and absorbs the waves
that reach it, and a `sponge` zone takes `current` as its target velocity.
`theory streamFunction` and `secondOrder` do not take a current. Further
entries of `nhWaveVelocity`:

```c++
fixedDischarge  yes;     // target velocity times depth/(actual depth): the
                         // discharge of a river inflow
meanLevelTime   20;      // the absorption leaves the mean level of the
                         // patch alone (running mean over this time): for
                         // the inflow of a current against friction
localDepth      yes;     // absorption with sqrt(g/D) of each boundary
dryDepth        0.4;     // column, no flow where D is below dryDepth
```

Records of a larger model along a boundary drive a nested run:

```c++
wave
{
    theory      timeSeries;  depth 20;  direction (-1 0 0);
    stations                 // ordered along the boundary; the records are
    (                        // interpolated between them
        { position (6709 20 0);
          eta { type tableFile; file "$FOAM_CASE/constant/nest/s1_eta.dat"; }
          u   { type tableFile; file "$FOAM_CASE/constant/nest/s1_u.dat"; }
          v   { type tableFile; file "$FOAM_CASE/constant/nest/s1_v.dat"; } }
        ...
    );
    // profilePeriod 1.0;    cosh profile of a wave of this period ...
    // recordLevel -0.531;   ... for a record of u at this z/h (FUNWAVE);
    //                       default: the record is the depth mean
}
```

`u` and `v` are optional (without them the velocity follows from η as for a
single record). The patch imposes the recorded velocity and absorbs the
difference between the elevation inside and the recorded one. With
`gaugeVelocity yes` a coarse NHFOAM run writes such records itself.
`validation/nesting.py` builds the boundaries from FUNWAVE-TVD station files,
and `validation/spectra.py` turns SWAN spectral files (1D and 2D, SPECout)
or tables of the variance density into the `components` of
`theory irregular`:

```python
f, dirs, E = spectra.read_swan("point.sp2")
comps = spectra.components_2d(f, dirs, E, main=0.0, n=400)   # or components_1d
print(spectra.wave_entries(comps))
```

*Vegetation and porous structures.* In the cells of a region the momentum
equation is

    (1 + I) ∂U/∂t + … = −∇p − (a + b|U|) U,

with the drag implicit, so it also enters the pressure equation. A cell
that lies partly in a region takes its share of the coefficients, and
the shares follow the σ-mesh in every step. For stems b = ½ C_D d N and
I = C_M A N (Morison), on the horizontal velocity only unless `vertical
yes`. For rubble U is the filter velocity (porosity times the velocity in
the pores) and, after Van Gent (1995),

    a = α (1−n)²/n³ ν/D50²,  b = β (1 + 7.5/KC) (1−n)/n³ /D50,
    I = (1 + γ (1−n)/n)/n − 1.

Where the free surface is inside a porous structure it moves with
n ∂η/∂t, n being the porosity of the top cell, so that the water volume
in the pores is conserved. The convective term is not divided by n².

With a k–ε or k–ω model the stems and stones also make turbulence, through
sources that the solver adds to the k and ε (or ω) equations of the model
(the fvOption `resistanceTurbulence` of libNHFOAM). Stems turn the work of
their drag P_v = b|U|³ into turbulence, C_fk P_v in the k equation and
C_fε (ε/k) P_v in the ε equation (López & García 2001; Ma et al. 2013),
with C_fk = 1 and C_fε = 1.85 by default (6.35). Stones hold k and ε at
the values of a uniform flow through the pores, k∞ = 3.7 (1−n)/√n |U|²
and ε∞ = 39 (1−n)^2.5/n |U|³/D50 (Nakayama & Kuwahara 1999; Hsu et al.
2002), through ε∞ in the k and C₂ ε∞²/k∞ in the ε equation, as in Ma et
al. (2014). A k–ω model gets the same sources through ω = ε/(C_μ k). The
field
`resistance` (the share of each cell inside the regions) is written with
the other fields. Section 5.12 has the tests.

*Structures.* A `discharge` section is the set of faces between the
columns on either side of a vertical plane, so it follows the column
boundaries nearest to the plane, and `box` cuts a piece out of it (one
crest of several). The file has the discharge of the whole section and
its header the length of the section, which is the mesh thickness in a
2DV case. The volume V is advanced with the weights of the free-surface
equation, which makes it the change of the water volume behind the
section, and a restart continues it. `forces` integrates the pressure
above atmospheric, hydrostatic and non-hydrostatic, over the faces of the
patches, as the force of the water on the boundary, and takes the
hydrostatic variation over each face into the moment. Friction is not
part of it. The run-up is in `postProcessing/wettingDrying` (highest wet
bed and highest surface over land in every step). Section 5.11 has the
tests and 6.19 the run-up and overtopping of a dike.

With wetting and drying, build the beach into the mesh up to the highest
run-up, with the top of the mesh at the still water level where the bed is
below it and at the bed plus the film where it is above
(`validation/make_case.py`: `beach_profile`); NHFOAM puts the surface of the
dry columns on the film at the start.

With a moving bottom, use `nhMovingSlipVelocity` for U on the bottom patch,
and add `libs ("libNHFOAM.so");` to `system/controlDict` so that utilities
such as `decomposePar` know that condition.

**A surface without tangential stress.** `nhStressFreeVelocity` for U on
the surface patch (`type nhStressFreeVelocity; value uniform (0 0 0);`)
sets the tangential traction of the surface to zero: the normal
derivative of the tangential velocity balances the gradient of the normal
velocity along the surface, which the default `zeroGradient` leaves out.
It acts only where an eddy viscosity mixes between the layers (a RANS
closure, `verticalViscosity`), and on Ting & Kirby's beach with the k–ω
closure it changed the undertow and the turbulence little (6.42). The
utilities need
`libs ("libNHFOAM.so");` here too.

**Boundary wavemaker and absorbing boundary.** Instead of a wave-making
zone, a side patch can make the waves itself: `nhWaveVelocity` imposes the
velocity of the target wave (the same entries as a `wave` zone, any theory,
with the return current) at the face centres, which follow the free surface,
and lets out the waves that come back from the inside (active absorption,
Schäffer & Klopman 2000):

```c++
// 0/U
inlet
{
    type             nhWaveVelocity;
    activeAbsorption yes;            // default yes
    absorptionCelerity shallow;      // sqrt(g h) | wave (phase speed of the
                                     // target) | a value [m/s]
    layerAverage     no;             // yes: the target is the average of
                                     // the wave's velocity profile over
                                     // each face, not its value at the
                                     // face centre (for 1 or 2 layers)
    wave
    {
        theory      linear;          // linear | irregular | streamFunction
        waveHeight  0.041;  wavePeriod 1.01;  depth 0.4;
        direction   (1 0 0);
        rampTime    2.02;
    }
    value            uniform (0 0 0);
}
```

U = U_target + (c/h)(η − η_target) n, with n the outward normal and η the
elevation of the boundary column, uniform over the depth. With
`waveHeight 0` the patch is an absorbing boundary (give the period of the
waves to absorb with `absorptionCelerity wave`). `p_rgh` and `eta` keep the
wall conditions (`fixedFluxPressure`, `zeroGradient`); add
`libs ("libNHFOAM.so");` to `controlDict` for the utilities. The tests are
in 5.7. The value of the profile at the face centre is the midpoint rule
for the flux through a layer: with ten layers it is exact to a fraction of
a percent, but one layer at kh = 1 gets 4% less flux than the wave has,
and two layers at kh = 1.7 get 3% less. `layerAverage yes` integrates the
profile of each component over the face (6.13).

**Measured records.** `theory timeSeries` makes the waves from a record of
the surface elevation (a wave gauge, e.g. the incident gauge of a laboratory
test) or of the displacement of a piston paddle, given as any OpenFOAM
`Function1` of time (`table`, `tableFile`, `csvFile`), in the boundary
wavemaker or in a wave zone:

```c++
wave
{
    theory      timeSeries;
    depth       0.218;
    direction   (1 0 0);
    origin      (12.64 0 0);     // where the record holds (the patch)
    eta                          // the elevation [m] ... or the paddle:
    {                            //   paddle { ... }  displacement [m]
        type    tableFile;       // file: ((t eta) ...)
        file    "$FOAM_CASE/constant/gauge4.dat";
    }
    celerity    1.50;            // optional: u = c eta/(h + eta), default
                                 //   c = sqrt(g (h + eta))
    timeShift   265;             // record time = t + timeShift [s]
    scale       1;               // factor on the record (0.01 for cm)
    // velocity linear;          // u = eta sqrt(g/h) instead
    // differenceStep 0.025;     // step of the time derivatives [s]
    //                           //   (default: half the sampling interval)
    // verticalVelocity no;      // w = 0 instead of continuity
}
```

The velocity is uniform over the depth, as in a long wave, with w = (z_b/c)
du/dt from continuity. A paddle record gives u = dX/dt and η from the same
relation (the target of the absorption); the paddle stays at its rest
position, which suits strokes that are small against the distances to the
gauges. In a wave zone the record arrives after the travel time
(x − x₀)·d/c₀, c₀ = √(gh). A table keeps its first and last values outside
its range, so a record should start and end at rest. Keep the active
absorption with an elevation record, so that the reflected waves leave the
domain; a paddle record without it (`activeAbsorption no`) reflects them, as
the laboratory paddle at rest does. The default velocity is the relation of
the NTHMP benchmarks; for a single pulse of height H up to about 0.3h,
`celerity` √(g(h + H)) makes it more accurate, while for steeper pulses
the default is the better choice (5.7, 6.10).

**Turbulence.** Any incompressible turbulence model of OpenFOAM can be used
(`constant/turbulenceProperties`): the Smagorinsky LES model for the
longshore current (6.8), or the stabilised k–ω model `kOmegaLF` of
`libNHFOAMturbulenceModels` (Larsen & Fuhrman 2018) for surf zones resolved
with many layers:

```c++
simulationType  RAS;
RAS
{
    RASModel        kOmegaLF;
    turbulence      on;
    // kOmegaLFCoeffs { lambda1 0.875; lambda2 0.05; }  // lambda2 0: Wilcox
}
```

with `k`, `omega` and `nut` fields (wall functions `kqRWallFunction`,
`omegaWallFunction`, `nutkWallFunction` on a no-slip bottom; see
`validation/make_case.py`: `rans_files`). The model limits ω̃ from below by
λ₂ (β/(β*γ)) (p₀/p_Ω) ω, which keeps the eddy viscosity small in the nearly
potential flow before breaking.

You also need `constant/g` (along −z), `transportProperties` and
`turbulenceProperties`, as in pimpleFoam.

**`system/fvSchemes`: full ddt flux correction and low-dissipation
convection.**

```c++
ddtSchemes { default backward 1; }        // "1" = ddtPhiCoeff
//ddtSchemes { default nhCrankNicolson 1 1; }  // no damping of the waves:
//                                         // psi and ddtPhiCoeff (6.40)
divSchemes
{
    div(phi,U)  Gauss filteredLinear2V 0.2 0;  // waves that do not break
//  div(phi,U)  Gauss limitedLinearV 1;        // TVD, where waves break
//  div(phi,U)  Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1;
//                                             // both, chosen by the solver
}
```

With `localBlended` NHFOAM sets the weight of the two schemes in every
time step (the face field `UBlendingFactor`, which OpenFOAM's scheme looks
up; the cell field `convectionBlending` is written, 1 for the first
scheme). The second scheme acts where |∂η/∂t| exceeds 0.2 √(gD), in the
breaking columns, in dry columns and in two rings of columns around
these, and a column keeps its weight over 5 √(D/g). Below 0.1 √(gD) the
first scheme acts alone. An optional dictionary in
`constant/NHFOAMProperties` changes the numbers:

```c++
convection
{
    steepness (0.1 0.2);  // |d(eta)/dt|/sqrt(g D): first scheme below the
                          //   first value, second scheme above the second
    rings     2;          // rings of neighbours that take the second scheme
    hold      5;          // the weight decays over hold sqrt(D/g)
}
```

Without the ddt coefficient, OpenFOAM limits its Rhie–Chow ddt correction
and waves are visibly damped. In our standing-wave test, amplitude loss went
from 3.9% to 0.09% over 4.5 periods once the coefficient was set. NHFOAM
prints a warning if it is missing. Euler works, but it is far too
dissipative for wave propagation. Upwind-biased convection (`linearUpwind`,
`LUST`) damps progressive waves of moderate steepness, and the TVD
`limitedLinearV` damps steep short waves (section 6.1). Central
differencing (`Gauss linear`) damps least, but grid-scale noise grows in
long nonlinear runs and behind bores, and the runs fail; the filtered
version `filteredLinear2V 0.2 0` does not have this problem in the tests so
far, except with bores. The backward scheme damps a wave by
390 (Δt/T)³ c/c_g of its height per wavelength (6.18), which is 0.08% with
T/Δt = 100 in deep water and 0.6% with T/Δt = 50, so the time step has to
suit the shortest waves that matter, not the peak period.
`nhCrankNicolson 1 1` does not have this damping (a 2 Hz wave with
T/Δt = 50 loses 1.0% in 10 m where backward takes 17%, 6.40) and runs
breaking waves as backward does, but it overshoots the run-up of a bore
on a dry beach, so backward stays the scheme for those. OpenFOAM's own
`CrankNicolson` is refused for `ddt(U)` (6.40).

**Time step.** Resolve the shortest wave that matters, not only the peak
period. Behind the submerged bar, halving Δt to 5 ms (T/400 in case A,
T/200 in case C) cut the rms error by 40% and 60%, because the free higher
harmonics there have periods of T/2 and T/3 (see 5.4).

**`system/fvSolution`, PIMPLE:**

| entry | value |
|---|---|
| `nOuterCorrectors` | 1 (with flux extrapolation, a second one changes nothing in the tests) |
| `nCorrectors` | 2–3 |
| `nNonOrthogonalCorrectors` | 1 over sloping beds (it also updates the lagged terms of the interface matrix) |
| `fluxExtrapolation` | `true` (default with backward): second order in time with one outer corrector |
| `moveMeshOuterCorrectors` | `false` (default) |
| `ddtCorr` | `true` (default) |

**Pressure solver.** In the interface layout, use

```c++
p_rgh
{
    solver          PCG;
    preconditioner  sigmaColumn;   // falls back to DIC in the cell layout
    tolerance       1e-10;
    relTol          0.01;
}
```

The interface matrix is solved by NHFOAM's own lduMatrix with the controls
of `p_rgh`. Only PCG and PBiCGStab are used: other solvers (GAMG, smooth
solvers) are replaced by PCG, and any preconditioner except `diagonal` and
`none` by `sigmaColumn`. The unknowns are written as the field `pI` (the
pressure on the bottom interface of each cell); `p_rgh` holds the cell-centre
values, as in the cell layout.

**Initial conditions.** Set them with `nhSetWaves` (`system/nhSetWavesDict`).
NHFOAM moves the mesh onto the initial η at start-up.

**Parallel.** Whole columns must stay on one processor, so use the
`structured` decomposition method on the bottom patch:

```c++
method structured;
structuredCoeffs { method simple; patches (bottom); simpleCoeffs { n (2 1 1); } }
```

---

## 4. Tutorials

| case | what it shows |
|---|---|
| `standingWave` | 2DV closed basin, kh = 1, 10 layers: linear dispersion |
| `solitaryWave` | 2DV, H/h = 0.1, flat bottom: nonlinear propagation |
| `submergedBar` | Beji & Battjes (1993) / Luth et al. (1994) case A: shoaling, harmonic generation, wave-making and sponge zones; `Allrun-parallel` runs it on 2 processors |
| `circularBasin` | **3D unstructured** triangular-prism mesh (gmsh): first sloshing mode of a circular basin |
| `bottomUplift` | 2DV tsunami generation by a bottom uplift (Hammack 1973 type), `nhMovingSlipVelocity` bottom |
| `landslide3D` | 3D rigid slide of Enet & Grilli (2007), NTHMP landslide benchmark 2, on a coarse mesh (about 3.5 min on one core); `Allrun-parallel` for 2 processors |
| `breakingSlope` | Hansen & Svendsen (1979) spilling breakers on a 1:34 slope with the default breaking set, and a velocity-only sponge (about 8 min) |
| `beachRunup` | solitary wave (H/d = 0.28) breaking and running up a 1:20 beach with **wetting and drying** (Synolakis 1987; NTHMP benchmark 4; about 40 s); prints the maximum run-up (R/d = 0.52, lab about 0.5) |
| `longshoreCurrent` | **longshore current** on a 1:20 beach (Visser 1991, case 4; test 4.7 of Ma et al. 2012): oblique stream-function waves, periodic alongshore, the default breaking set, Smagorinsky model, log-law friction, wetting and drying, time-averaged velocity (48 000 cells, 100 s; about 1.5 h on one core) |
| `irregularWaves` | **JONSWAP waves** (Hs = 3 cm, Tp = 1.5 s) from the **boundary wavemaker** `nhWaveVelocity` with active absorption, and an absorbing boundary at the other end, without relaxation zones, with the blended convection scheme and the time scheme `nhCrankNicolson` (2DV flume, 120 s; about 8 min) |
| `recordedWave` | solitary wave (H/h = 0.3) made by the boundary wavemaker from a **record of the surface elevation** (`theory timeSeries`, the table `constant/record.dat`), as from a wave gauge, with active absorption (2DV, 10.5 s; about 40 s); the crest is within 0.5% of H from 4 to 12 m |

Each case runs with `./Allrun` and cleans with `./Allclean`. `validation/`
holds the scripts used to generate cases and make the figures below
(`make_case.py` builds every validation case).

The figures are typeset with LaTeX (Computer Modern), and `doc/figures` has
both PNG and vector PDF versions. Regenerating them needs `latex`, `dvipng`
and the `cm-super` fonts; without them, the scripts fall back to
matplotlib's own Computer Modern.

---

## 5. Verification and comparison with NHWAVE and REEF3D::NHFLOW

*These runs predate the fixes of section 6: they use `limitedLinearV` and
one outer corrector without flux extrapolation.*

Where possible, the benchmarks below were also run with two established
non-hydrostatic σ-layer models, on the same set-up: the same domain, bottom,
gauges, horizontal spacing and number of layers. Each model keeps its own
numerics and its usual wave input.

| | NHFOAM | NHWAVE | REEF3D::NHFLOW |
|---|---|---|---|
| version | this repository | `JimKirby/NHWAVE` master (1483007), MPI + HYPRE 3.2 | 26.08 (conda-forge build) |
| vertical pressure | layer interfaces (default) or cell centres | layer interfaces (σ-levels) | as distributed |
| momentum advection, time | `limitedLinearV` (TVD), BDF2 | HLPA TVD, 2nd-order Runge–Kutta | WENO reconstruction, HLL fluxes (defaults) |
| time step (bar) | fixed, 5 ms | adaptive, CFL 0.5 (≈ 4.6 ms) | adaptive, CFL 1 (≈ 9.7 ms) |
| wave input (bar) | 8 m relaxation zone, linear | linear, at the left boundary | 8 m relaxation zone, linear |
| absorption (bar) | 8 m sponge | 8 m sponge | 8 m relaxation zone |

`validation/other_models.py` writes their input files and reads their gauge
output, and the plotting scripts accept `nhwave:<dir>` and `reef3d:<dir>`
next to NHFOAM cases. REEF3D::NHFLOW has no slide model, so the landslide
runs are NHFOAM and NHWAVE only. SWASH could not be included: its only
download site was not reachable from the build machine.

### 5.1 Basic checks

Interface pressure (the default) unless noted.

| test | result |
|---|---|
| Still water over the bar bathymetry (1:20 and 1:10 slopes), 10 s | η ≡ 0 (exact); max\|U\| below 10⁻¹² m/s (round-off) and exactly 0 at the end |
| Volume conservation, closed basins | round-off: 10⁻¹⁴ m³ or less (2DV and 3D) |
| Standing wave, kh = 1, 10 layers, T/Δt = 200 | period +0.04%, amplitude −0.04% over 4.5 T (cell layout: +0.13%, −0.03%) |
| Solitary wave, H/h = 0.1, 10 layers | speed 3.283 m/s between x = 10 and 30 m vs √(g(h+H)) = 3.285; height −0.2% from x = 10 to 40 m |
| Circular basin, 3D unstructured prisms, 8 layers | period +0.07% vs analytical Bessel mode (cell layout: +0.20%) |
| Serial vs 2-processor run (solitary wave crossing the processor boundary) | max \|Δη\| = 7·10⁻⁸ m (H = 0.1 m) |
| Bottom uplift, ζ₀/h = 0.01, 5 layers | peaks within 1.5% of linear potential theory up to x/b = 20; volume conserved to 10⁻¹⁶ m³ |

![basin](doc/figures/circular_basin_3d.png)
![solitary](doc/figures/solitary_wave.png)

### 5.2 Dispersion and layer distribution

![dispersion](doc/figures/dispersion_vs_layers.png)

Standing waves in closed basins, 64 cells per wavelength, T/Δt = 200,
uniform layers, period from 4.5 periods. Period error:

| layers | interface layout (default), kh = 1 / 3 / 7 | cell layout, kh = 1 / 3 / 7 |
|---|---|---|
| 1 | −2.4 / +3.9 / +38% | +6.9 / +35 / +91% |
| 2 | −0.52 / −0.16 / +0.61% | +1.9 / +12 / +42% |
| 3 | −0.20 / −0.06 / +0.05% | +0.88 / +5.9 / +24% |
| 5 | −0.03 / +0.01 / +0.05% | +0.36 / +2.2 / +10.5% |
| 10 | +0.04 / +0.04 / +0.05% | +0.13 / +0.61 / +3.0% |
| 20 | +0.06 / +0.05 / +0.04% | +0.08 / +0.19 / +0.79% |

With 5 or more layers, what is left (−0.04 to +0.07%) comes from Δx and Δt.
In the cell layout, keeping the error below 1% takes about 3 layers for
kh ≤ 1, 5–6 for kh ≤ 2, 10 for kh ≤ 4 and 20 for kh ≤ 7. The interface layout
needs 2 for all of them. `validation/run_dispersion_study.sh` reproduces the
table (`PRESSURE=cell` for the cell layout).

![grading](doc/figures/layer_grading.png)

Refining the layers towards the surface no longer helps. With 3 layers, a
top layer a quarter of the bottom one moves the error at kh = 1–2 from
−0.2% to −0.45%, and at kh = 5 it stays at +0.05%. (In the cell layout the
same grading cut the error at kh = 5 from 5.8% to 2.1% with 5 layers.)

![dispersion_models](doc/figures/dispersion_models.png)

**Against NHWAVE** (same basins and resolution, same analysis). NHWAVE keeps
the period error within 0.8% with 2 layers and 0.45% with 3; NHFOAM within
0.61% and 0.21%. With 10–20 layers both converge, NHWAVE to −0.17% and
NHFOAM to +0.05%. NHWAVE damps more. After 4.5 periods, NHWAVE has lost
0.6–12% of the amplitude with 3 layers and 0.6–3.5% with 10. NHFOAM has lost
0.04–1.3% and 0.04–0.7%. The cell-centred results are shown dotted. Before
the interface arrangement, they were NHFOAM's main disadvantage against
NHWAVE.

### 5.3 Convection and the decay of progressive waves

![flume](doc/figures/flume_convection.png)

Waves of H = 4.1 cm and T = 1.01 s in 0.4 m of water (kh = 1.69, 10 layers,
Δx = 2 cm, interface pressure) lose 6.1% of their height over 12 m
(8 wavelengths) with `linearUpwind`, 4.7% with `LUST`, 4.4% with
`limitedLinearV` and 3.9% with central differencing. With the cell-centred
pressure the same runs lost 12%, 6.2%, 3.3% and 1.7%. The interface layout
thus narrows the spread between the schemes but adds some damping of steep
waves to the central and TVD schemes. Waves of H = 0.4 cm lose 0.7% over
10 m with `linearUpwind` (1.5% with the cell-centred pressure), so the
damping grows with steepness. Central differencing damps least, but over
longer runs it fails (5.4), so the default is `limitedLinearV`. The waves
leave the wave-making zone about 4% higher than the linear target, a
nonlinear effect of generating them with linear theory.

The phase speed of the small waves (H = 0.4 cm) is 0.24% below linear
theory (10 uniform layers, T/Δt = 100). With the cell-centred pressure it
was 0.60% below. About 0.13% of it is the BDF2 time step, and the layers
contribute less than 0.05% (5.2). The steep waves (H = 4.1 cm) travel 0.74%
below the linear speed (0.87% with the cell layout), where third-order
Stokes theory makes them 0.9% faster than linear waves. We have not
separated this deficit; the long waves and mean flows of the closed flume
(5.4) are a likely part of it.

### 5.4 Submerged bar (Luth et al. 1994)

![bar](doc/figures/bar_models_A.png)
![barC](doc/figures/bar_models_C.png)

All three models: Δx = 2 cm and 10 uniform layers. NHFOAM: interface
pressure, `limitedLinearV`, Δt = 5 ms; its cell-centred layout is shown for
reference. One time shift, fitted at x = 22 m, is applied to all gauges of
a run, and ΔH is the error of max − min over the lab record. All runs are
compared over the same window, the last 4 s before t = 50 s
(`validation/plot_bar.py --tend 50`). By then the wave train has reached the
last gauge (x = 41 m) about 10 periods earlier in case C. Why the window has
to be the same for all models is explained below.

| | NHFOAM | NHFOAM, cell layout | NHWAVE | REEF3D::NHFLOW |
|---|---|---|---|---|
| case A, rms over the 10 gauges | 0.17 cm | 0.21 cm | 0.29 cm | 0.25 cm |
| case A, mean \|ΔH\|/H | 5.1% | 6.6% | 4.7% | 6.3% |
| case C, rms over the 10 gauges | 0.65 cm | 0.59 cm | 1.02 cm | 0.92 cm |
| case C, mean \|ΔH\|/H | 4.9% | 4.7% | 6.1% | 5.1% |

In front of the bar (x ≤ 30.5 m) all models are within 0.06–0.42 cm rms of
the measurements. On and behind the bar, NHFOAM has the smallest errors at
every gauge in case C (0.46–0.90 cm, against 1.0–1.5 cm for the other two)
and at 6 of the 7 gauges in case A. In case C the difference is mostly
phase: NHWAVE and REEF3D::NHFLOW are 0.1–0.18 s early over the bar crest,
and NHFOAM is up to 0.1 s late. At x = 32.5–33.5 m in case C, where the lab
height drops from 4.5 to 4.2 cm (the lab waves seem to break slightly
there), NHFOAM's heights are 6–18% high and REEF3D::NHFLOW's 8–15%. NHWAVE
is within 3% there and 9–15% low just behind the bar.

**Long waves of the flume.** The phase over the bar changes with the time
at which it is measured, in all three models. Between t = 45 and 65 s, the
first harmonic at x = 35.7 m moves relative to x = 22 m. In NHFOAM it moves
0.21 s later, in NHWAVE 0.08 s later, and in REEF3D::NHFLOW 0.07 s earlier;
REEF3D's first-harmonic amplitude on the crest also drops by 20%. These
changes come with mean water levels that vary by a few millimetres along
the flume: ±2 mm in NHFOAM (+1.6 mm at 22 m and −1.8 mm behind the bar at
t = 65 s), ±1 mm in the other two. These are long waves of the closed flume,
released when the wave train starts and when it crosses the bar, which the
8 m zones absorb only partly. Over the 0.1 m deep crest, the current of such
a wave (a few cm/s) shifts the waves by tenths of a second. The rms error
over the 10 gauges therefore depends on the window, and so does the
ranking. Case C:

| window ending at | NHFOAM | NHFOAM, cell layout | NHWAVE | REEF3D::NHFLOW |
|---|---|---|---|---|
| 45 s | 0.49 cm | 0.47 cm | 1.08 cm (41 m not yet settled) | 0.93 cm |
| 50 s | 0.65 cm | 0.59 cm | 1.02 cm | 0.92 cm |
| 55 s | 0.94 cm | 0.77 cm | 0.97 cm | 0.92 cm |
| 60 s | 1.18 cm | 1.04 cm | 0.89 cm | 0.98 cm |
| 65 s | 1.39 cm | 1.19 cm | 0.77 cm | 1.10 cm |

NHFOAM's long waves are the largest of the three and shift its phase the
most. The lab flume had long waves of its own, which no model reproduces,
so the comparison above uses the earliest window in which all gauges are
settled. The drift was later traced to the missing return current of the
wave-making zone: with the return current (now the default) or the
boundary wavemaker, the runs are steady and the error is about 1.0 cm in
every window, with the waves 0.12 s early over the bar like those of the
other two models (5.7).

Behind the bar, the interface pressure also made NHFOAM's records nearly
periodic. Over the last 15 periods of case C, the heights at 37–41 m vary by
at most ±7% from wave to wave. With the cell-centred pressure they varied by
±25% (at 41 m between 3.5 and 5.7 cm, lab 3.9 cm), and the irregularity
reached the gauges in front of the bar after about 60 s.

Two numerical settings matter as much as the model (cell layout,
50 s windows):
- **Time step.** With Δt = 10 ms instead of 5 ms, NHFOAM's single-shift rms
  error was 65% higher in case A and 150% higher in case C. The free third
  harmonic behind the bar (T/3 = 0.34 s in case C) gets only 34 steps per
  period with Δt = 10 ms, and the phase error of BDF2 grows with the square
  of Δt/T.
- **Convection.** Central differencing failed after 62 s (case A) and 53 s
  (case C) with Δt = 5 ms; `limitedLinearV` runs to the end. `linearUpwind`
  loses 17% of the wave height before the bar in case C.

The bar measurements (digitised) are in the FUNWAVE-TVD benchmark
repository, `fengyanshi/BENCHMARK_FUNWAVE/car_luth_AC/lab_data`, and are not
redistributed here.

### 5.5 Seabed motion

![uplift](doc/figures/bottom_uplift.png)

**Bottom uplift** (Hammack 1973 type). A block of half-width b = 0.305 m
rises by ζ₀ = 0.5 mm in h = 5 cm of water with the exponential history
(t_c = 0.1 s). With 5 layers and Δx = 5 mm, the peaks at x/b = 0–20 are within
1.5% of linear potential theory, and the dispersive tail follows it. The two
pressure layouts differ by less than 2% of ζ₀ at any gauge.

![landslide](doc/figures/landslide_models.png)

**3D rigid landslide** (Enet & Grilli 2007, NTHMP benchmark 2, d = 61 mm).
Half tank, symmetry wall on the axis. NHFOAM: Δx = Δy = 2.5 cm, 5 uniform
layers (141 000 cells); the domain starts 0.2 m from the shoreline (no
wetting and drying). In deep water the layers are up to 12 times thicker
than Δx, so the interface matrix needs about 180 PCG iterations per solve.
The run takes 51 min on one core for 4 s, about 1.6 times the CPU time of
the cell layout. NHWAVE: its own benchmark set-up
(`examples/landslide_benchmarks/BM2_enet_grilli`: Δx = 2 cm, 3 layers, full
beach), with the gauges moved to the published positions. No time shift is
applied.

| gauge | first trough, lab / NHFOAM / NHFOAM cell layout / NHWAVE [mm] | first crest [mm] |
|---|---|---|
| g2 (1.469, 0.35) | −13.7 / −15.3 / −14.9 / −14.9 | 15.0 / 16.7 / 15.2 / 16.3 |
| g3 (1.929, 0) | −17.0 / −17.7 / −18.0 / −17.1 | 22.2 / 23.9 / 22.5 / 20.5 |
| g4 (1.919, 0.5) | −9.4 / −10.2 / −9.5 / −9.6 | 11.0 / 13.0 / 11.6 / 12.3 |

All runs get the leading trough within 12%. The leading crest is 8–18% high
with the interface pressure, 1–5% with the cell-centred pressure, and
between −7% and +12% for NHWAVE. NHFOAM has the leading waves on time,
NHWAVE about 0.05 t₀ early. The trailing waves (kh = 3–5) are where the
interface pressure matters. They now follow the measured phase, as NHWAVE's
do; with the cell-centred pressure they were too slow and fell further
behind with every wave. Their amplitude is still too large: the third and
fourth crests are up to 2–3 times the measured ones, while NHWAVE follows
the measured decay on the grid of its example (with Δx = 1 cm its trailing
waves are close to NHFOAM's, 6.50). The wall that replaces NHFOAM's beach is
not the cause (6.5). The lab records are in the same NHWAVE example folder.

### 5.6 Breaking

![breaking](doc/figures/hansen_svendsen_models.png)

**Spilling breakers** (Hansen & Svendsen 1979, test 061071): T = 1.67 s,
H = 6.9 cm at the toe of a 1:34.26 slope from h = 0.36 m. 10 layers,
Δx = 2 cm, Δt = 10 ms, HFA with α = 0.6 and β = 0.3, `limitedLinearV`. The
slope is cut at x = 11 m (h = 3.9 cm) and continues as a 3 m shelf with a
velocity-only sponge (`relaxEta false`). The run covers 40 periods (8 min on
one core with the interface pressure, 5 min with the cell layout), and the
statistics use the last 10.

| H (mean of max − min per period) | lab | NHFOAM (interface) | NHFOAM (cell) |
|---|---|---|---|
| near the toe, x < 1 m | 6.9–7.0 cm | −1% to +9% | +8% to +17% |
| shoaling, x = 2–7 m | 7.0–8.4 cm | −4% to +20% | −2% to +9% |
| largest | 10.4 cm at x = 8.2 m | 10.9 cm at x = 8.1 m | 10.6 cm at x = 9.0 m |
| surf zone, x = 8.3–11 m | 10.0 → 3.5 cm | +3% to +99% | −12% to +47% |
| rms before / after x = 8.3 m | | 0.55 / 2.98 cm | 0.56 / 1.79 cm |
| rms over all lab points | | 1.55 cm | 1.01 cm |

With the interface pressure, the incident waves are within a few percent of
the lab at the toe, and the waves break where they did in the flume: the
largest height is 5% high and 0.1 m from the measured position (the cell
layout broke 0.8 m too far inshore). Inside the surf zone, however, the
bores lose too little energy. They keep a sawtooth shape of 7–8 cm down to
x = 10 m, where the lab heights have halved. Through the surf zone, the
breaking switch flags about 7 columns at a time in both layouts. So the
onset is right, and the dissipation of the hydrostatic bores is what falls
short. The strong bores also reach the shallow end of the flume
(h < 6 cm). There, between t = 28 and 43 s, their troughs fell below the bed
for a few periods. The mesh survives this through `minDepth`, but those
values are not physical; the statistics window (the last 10 periods) is
clear of it. Without a beach, the mean water level
is off in both layouts: the interface run has a set-down of up to 9 mm in
the surf zone, against a measured setup of 4.5 mm.

The bore fronts are where the lagged terms of the interface matrix matter
most. With only the horizontal projection of the sloping mid-plane in the
implicit vertical coefficient, the pressure correctors diverged under the
first steep bores. This happened after 22 s, with a fixed or an adaptive
time step alike. The over-relaxed split described in section 1 fixed it.

**REEF3D::NHFLOW** on the same case, with the full beach (it has wetting and
drying), 10 layers, Δx = 2.5 cm, an 8 m linear wave zone and its breaking
algorithm (`A 550 1`, onset parameter 0.6), breaks too early instead:
largest H 9.4 cm at x = 6.9 m, rms 1.5 cm. Its incident waves are within 4%
of the lab at the toe, and inshore of x = 8.3 m its heights are 18–46% low. It overpredicts the setup at the shoreline
(14 mm at x = 11 m against 4.5 mm measured at 10.5 m). Neither model gets
this case right with default breaking parameters: the onset is the hard
part. NHWAVE is not included yet: our run of this case (10 layers, k–ε,
full beach) stopped after 4 s of simulated time without an error message.

NHFOAM does not reproduce the mean water level. There is no beach to hold
the setup, and the wave-making zone fixes the mean level offshore. With a
full sponge (η relaxed to zero) on the shelf, water drains out through the
sponge until the shelf dries and the run fails after 37 periods; the
velocity-only sponge keeps the volume.

The plunging case of the same experiments (T = 3.33 s, Ursell number 33)
needs nonlinear wave generation. With a linear target, the incident waves
are about 15% too low and change shape from gauge to gauge.

Making the HFA work in the cell layout needed two fixes to the first
implementation:
- Scaling the face mobility of the layer faces also scaled the explicit
  non-orthogonal correction, i.e. the horizontal pressure gradient on the
  sloping layer faces under the front. The large coupling is now applied to
  the difference of the cell values only.
- Overwriting the cell-centred w with values reconstructed from the face
  fluxes is ill-conditioned on the nearly vertical faces of a bore front and
  made the runs fail. The vertical momentum is now left alone, and the
  layer-face fluxes alone carry continuity.

Bores also need a TVD convection scheme everywhere. With central
differencing away from the breaking columns, grid-scale oscillations grow
behind the bores and the run fails within a wave period of the first
breaking. In the cell layout, the switch is also sensitive to the time
step: with Δt = 5 ms instead of 10 ms, the same case fails after 11
periods.

### 5.7 Wave input: boundary wavemaker, absorption, return current, irregular waves, measured records

`validation/wavemaker.py` writes the cases, `plot_wavemaker.py` makes the
figures. Flat flume, h = 0.4 m, 10 layers, Δx = 2 cm, Δt = 10 ms, regular
waves of H = 2 cm and T = 1.5 s (kh = 0.96) unless stated. Incident and
reflected amplitudes come from a least-squares fit of
A_j = a_I e^{ikx_j} + a_R e^{−ikx_j} to the first harmonic at 30–70 gauges
(Zelt & Skjelbreia 1992).

- **Boundary wavemaker** (`nhWaveVelocity` at x = 0, 6 m sponge at the far
  end): H = 0.995 H_target on average and within 0.7% over 13.5 m;
  reflection of the flume 0.4%. A 6 m (2.3 wavelengths) relaxation zone
  gives 0.998 H_target and 0.16%, with the domain 6 m longer.
- **Closed flume** (wall 10 m from the wavemaker): with active absorption the
  incident amplitude settles at 1.03 a within 5 periods and stays there for
  the 60 periods of the run (a_R/a_I = 0.99 at the wall). Without
  absorption the wavemaker reflects the returning waves, which beat with
  the generated ones: the incident amplitude swings between 0.1 a and 1.1 a
  with a period of about 40 s.
- **Absorbing boundary** (`waveHeight 0`, waves from a 6 m zone, boundary at
  14 m), reflection coefficient:

  | T | kh | `absorptionCelerity shallow` | `absorptionCelerity wave` | 8 m sponge instead |
  |---|---|---|---|---|
  | 2.5 s | 0.53 | 1.9% | 0.3% | 0.2% |
  | 1.5 s | 0.96 | 5.9% | 1.7% | 0.4% |
  | 1.0 s | 1.72 | 12.6% | 9.3% | < 0.1% |

  The shallow-water absorber follows (1 − c/√(gh))/(1 + c/√(gh)), the
  mismatch of its depth-averaged velocity with that of the wave; with the
  phase speed of the wave it reflects 3–6 times less for kh ≤ 1, but a
  depth-uniform correction cannot match the profile of shorter waves. A
  sponge of several wavelengths still absorbs best, at the cost of the
  domain.
- **Return current.** In a closed flume of constant depth (6 m wave-making
  zone, wall 10 m further on) the mean water level of the flume stays within
  0.1 mm with or without it, and with the boundary wavemaker within 0.2 mm;
  there the mismatch only steps the mean level inside the zone. Over the
  submerged bar it is what keeps long runs steady (below).
- **Irregular waves** (JONSWAP, Hs = 3 cm, Tp = 1.5 s, γ = 3.3, 100
  components, spectra over 200 s): from a 6 m relaxation zone and from the
  boundary wavemaker the spectra keep the target shape, and Hm0 is within
  −4% to +2% of the target over 12 m (8 peak wavelengths), with the peak
  period of the target. An earlier version of this text had Hm0 fall by 3–5%
  between 2 and 12 m from the generator in all runs. The variance of the
  records over the last 200 s does not confirm that (6.18). From the
  relaxation zone Hm0 is 28.9 mm at all six gauges, within 0.3%. From the
  boundary wavemaker it falls by 2% in the first 6 m (29.3 to 28.8 mm) and
  stays there, with the TVD and with the filtered scheme. The only band
  that decays on the way is the one above 1.8 Hz (2.7 f_p), by 11–17% in
  10 m, which is the damping of the time scheme at Δt = T/53.
- **Measured records** (`theory timeSeries`; `validation/timeseries_input.py`,
  `plot_timeseries_input.py`). A solitary wave is made at x = 0 from its own
  record, sampled every 0.02 s like a gauge, in a flat tank (h = 0.218 m,
  Δx = 2 cm, 5 layers, Δt = 5 ms, 3 m sponge at the far end), and compared
  12 m downstream with the exact wave of Babenko's equation. The elevation
  record runs with the active absorption; the paddle record is the time
  integral of the velocity c η/(h + η), without absorption. For reference,
  the same wave also starts as the exact initial condition:

  | H/h | input | crest / H | crest arrival | rms / H |
  |---|---|---|---|---|
  | 0.1 | exact initial condition | 1.000 | −9 ms | 0.4% |
  | 0.1 | elevation, c = √(g(h + η)) (default) | 0.993 | −2 ms | 0.3% |
  | 0.1 | elevation, c = celerity of the wave | 0.997 | −7 ms | 0.3% |
  | 0.1 | paddle | 1.000 | −9 ms | 0.4% |
  | 0.3 | exact initial condition | 0.997 | −6 ms | 0.6% |
  | 0.3 | elevation, c = √(g(h + η)) (default) | 0.979 | +17 ms | 1.8% |
  | 0.3 | elevation, c = celerity of the wave | 0.995 | −3 ms | 0.3% |
  | 0.3 | paddle | 0.996 | −3 ms | 0.2% |
  | 0.6 | exact initial condition | 0.980 | +3 ms | 0.5% |
  | 0.6 | elevation, c = √(g(h + η)) (default) | 0.991 | 0 ms | 0.5% |
  | 0.6 | elevation, c = celerity of the wave | 1.037 | −58 ms | 9.5% |
  | 0.6 | paddle | 0.937 | +56 ms | 8.1% |

  (Δt = 4 ms at H/h = 0.6.) Trailing waves stay below 0.1% of H at
  H/h = 0.1 and 0.7% above. For a wave of permanent form u = c η/(h + η)
  with its own celerity is the exact depth-averaged velocity (mass
  conservation). Up to H/h = 0.3 that input, and the paddle record, are as
  good as the exact initial condition, while the local √(g(h + η)) of the
  NTHMP benchmarks carries too little water on the flanks (2% low and
  17 ms late at H/h = 0.3). At H/h = 0.6 a velocity that is uniform over
  the depth no longer fills the boundary column under the steep crest: the
  paddle record, without absorption, makes the wave 6% low and 56 ms late,
  and with an elevation record the absorption makes up the difference, too
  much with the celerity of the wave (4% high) and about right with the
  default (1% low, on time). The default is therefore the safer choice for
  steep pulses, the celerity of the wave for H/h ≤ 0.3.

![wave input](doc/figures/wavemaker_regular.png)

![absorbing boundary](doc/figures/wavemaker_absorber.png)

![irregular waves](doc/figures/wavemaker_irregular.png)

![measured records](doc/figures/timeseries_input.png)

**The submerged bar: return current and long waves.** Case C of 5.4
(H = 4.1 cm, T = 1.01 s, 10 layers, Δt = 5 ms) on the same mesh, with the
8 m wave-making zone with and without the return current, and with the
boundary wavemaker at x = 0 (active absorption, return current):

| | rms error, windows ending at 45 / 50 / 55 / 60 / 65 s | lag of the first harmonic, 35.7 m behind 22 m, 45 → 65 s | spread of the mean level over the gauges |
|---|---|---|---|
| zone, no return current (5.4) | 0.49 / 0.65 / 0.94 / 1.18 / 1.39 cm | 0.98 → 1.19 s | 1.9–3.6 mm |
| zone, return current | 1.03 / 1.01 / 1.00 / 1.00 / 1.03 cm | 0.83 → 0.84 s | 0.7–0.8 mm |
| boundary wavemaker | 0.90 / 0.99 / 1.00 / 0.98 / 0.98 cm | 0.86 → 0.85 s | 0.7–2.5 mm |
| NHWAVE (5.4) | 1.08 / 1.02 / 0.97 / 0.89 / 0.77 cm | 0.80 → 0.84 s | 0.9–2.1 mm |
| REEF3D::NHFLOW (5.4) | 0.93 / 0.92 / 0.92 / 0.98 / 1.10 cm | 0.85 → 0.78 s | 0.9–1.6 mm |
| lab | | 0.96 s | |

The drift of section 5.4 came from the missing return current: without it
the wave-making zone imposes no mean flow while the closed flume needs one,
and the resulting mean currents and long waves shift the waves over the
0.1 m deep crest. With the return current, in the zone or at the
wavemaker, the run is steady: the phase no longer drifts, the mean level
varies by less than 1 mm along the flume, and the error is about 1.0 cm in
every window. NHFOAM then has the waves 0.12 s early at 35.7 m, as NHWAVE
and REEF3D::NHFLOW do (0.1–0.18 s); the smaller errors of the zone run in
short windows came from the drift passing the measured phase. Long runs are
now comparable.

![bar with the boundary wavemaker](doc/figures/bar_bc_C.png)

### 5.8 Unstructured meshes

`validation/unstructured.py` builds the meshes with gmsh (triangles extruded
into prisms), `plot_unstructured.py` makes the figures. A 3D run-up case on
unstructured quadrilaterals, refined where the flow needs it, is in 6.12.

**Run-up on a triangulated strip.** The breaking solitary wave of 6.6
(H/d = 0.28, HFA, 5 mm film, no friction, 3 layers) on a 10 cm wide strip
of Delaunay triangles with 2 cm edges (19 986 prisms, slip side walls) and
on a strip refined from 3 cm offshore to 1.5 cm from x = 7 m on (19 083
prisms), against the structured run of 6.6 (Δx = 2 cm, one cell wide):

| mesh | cells | max run-up R/d (at t√(g/d)) | profiles, rms difference to the structured run | shoreline at t√(g/d) = 60 | CPU |
|---|---|---|---|---|---|
| structured, 2 cm | 1 650 | 0.531 (42.5) | | 0.12 d | 39 s |
| triangles, 2 cm | 19 986 | 0.489 (45.3) | 0.05–2.0% of d | 0.35 d | 689 s |
| triangles, 3 → 1.5 cm | 19 083 | 0.490 (45.6) | 0.5–0.7% of d | | 576 s |
| lab | | 0.49–0.55 | | | |

Until the wave reaches the beach the profiles agree closely; on the
triangles it runs up 8% less, 3 t* later, and the backwash is slower.
With the upwind face depth instead of the vanLeer reconstruction the run-up
on the 2 cm triangles is 0.507 (structured: 0.531 with either), so about
half of the difference comes from the TVD reconstruction of the face depth
on triangles; the backwash stays slow (0.38 d at t* = 60). A prism costs
1.5 times a hexahedron per time step.

![run-up on triangles](doc/figures/unstructured_runup.png)

**Diffraction by a vertical cylinder.** Regular waves (H = 1 cm, T = 1 s,
h = 0.3 m: kh = 1.37) from the boundary wavemaker meet a vertical cylinder of
radius a = 0.2 m (ka = 0.92), half domain 8 m × 4 m with a symmetry wall on
the axis, triangles of 2.5 cm at the cylinder growing to 6 cm 0.6 m away,
4 layers (97 156 prisms, 30 min on one core for 16 s). Against the linear
diffraction theory of MacCamy & Fuchs (1954), the first-harmonic amplitude
over t = 8–12 s (before the waves scattered back by the side wall and the
wavemaker return) is within 0.07 a_I rms around the cylinder (largest
error 0.095 a_I) and 0.06 a_I rms at all 70 gauges; the run-up in front
of the cylinder is 1.62 a_I (theory 1.71). Later windows include the
reflections from the walls of the half domain (0.135 a_I rms).

![cylinder](doc/figures/cylinder_diffraction.png)

### 5.9 Parallel runs, restarts and the regression suite

- **Breaking across processor boundaries.** Ting & Kirby's beach with the
  default breaking model, 20 s on two processors with the boundary at
  x = 8 m in the surf zone, reproduces the serial run to 4·10⁻⁷ m at all
  gauges (3.0 cm before the breaking ages were exchanged through the
  processor patches). Gauges on a face between two columns now always take
  the same column, so that the records do not depend on the rounding of
  the mesh points.
- **Restarts** (section 3): 6·10⁻¹⁴ m after a restart with breaking, wetting
  and drying, with the fields written at full precision.
- **Regression suite** (`validation/regression.py`, section 2): thirty-eight
  short cases against stored references; the parallel runs of its eleven
  breaking cases (`structured` decomposition, the boundary near the
  breaking point; one with the earlier set, one with the default, one with the default and the blended convection scheme, one with the default and the options of 6.32, one with these and the roller flux of 6.34, one with the roller momentum of 6.36 too, one with the blended scheme and the time scheme `nhCrankNicolson` of 6.40, one with the k–ω model, the flux of k and the surface without stress of 6.42, one with the k–ω model on a no-slip bed with the quadratic friction and the record of the bed shear stress of 6.45, one with sand and the skin friction of the wave boundary layer of 6.46, one with the near-bed mixing of the waves of 6.47) match the serial ones to 5·10⁻⁷ m, the restarted runs
  to 10⁻¹¹ m at the gauges and 5·10⁻¹¹ m in the fields. The irregular
  waves of 6.48 (30 s, no breaking) give the serial run to 3.5·10⁻⁶ m at
  a gauge next to the processor boundary. The difference starts there
  at about 10⁻⁷ m and grows over the run.
- **Run time on 1 and 2 cores** (`structured` decomposition, an otherwise
  idle 2-core machine): Ting & Kirby's beach with breaking and wetting and
  drying (9 200 cells, 10 s) 102 s → 62 s (speed-up 1.64), the 3D landslide
  tutorial (35 280 cells, 4 s) 252 s → 131 s (1.92). The parallel runs
  reproduce the serial ones to 3·10⁻⁸ and 9·10⁻⁸ m.

### 5.10 Second-order wave generation

Two wave components of nearly the same frequency travel as groups, and
under the high waves of a group the mean level is lower. This set-down is
a long wave that is bound to the group and travels with it. A wavemaker
that sends the linear components alone leaves the bound wave out, and the
flume answers with a free long wave of the opposite sign, which travels
faster and is not there in nature. With `secondOrder yes` the target of
an irregular wave includes the bound long wave of every pair of
components (i, j) with ω_i > ω_j,

    η₂ = D a_i a_j cos(θ_i − θ_j),

where D is the interaction coefficient of Hasselmann (1962) for the
difference frequency, also with different directions. SWASH adds the same
term (Rijnsdorp et al. 2014). For two close frequencies D a_i a_j is the
set-down −g a_i a_j (2n − ½)/(gh − c_g²) of Longuet-Higgins & Stewart
(1962); the coefficient in the code agrees with it to 0.1% at kh = 0.7–1.9
and to 2% at kh = 0.37. The bound wave travels with c_b = (ω_i − ω_j)/|k_i
− k_j| and carries the flux c_b η₂. Part of this flux is already there,
because the linear velocity is applied up to the moving surface (η₁u₁ at
the difference frequency), so the wavemaker adds the depth-uniform
velocity u₂ = (c_b η₂ e − [η₁u₁]_ij)/h. The active absorption uses η₁ + η₂
as its target. Pairs with a component of kh < 0.4 are left out, as in
SWASH. The sums over the pairs are collected once per difference
frequency at each position, so 2 million pairs (2107 components) cost
nothing measurable at a boundary. In a wave zone every column keeps one
complex amplitude per difference frequency. The log gives the number of
pairs and H_m0 of the bound waves at the origin.

**Bichromatic groups in a flume of constant depth** (`second_order.py`):
two waves of 1.5 cm amplitude, 0.55 and 0.45 Hz, in 0.4 m of water
(kh = 0.77 and 0.61), two layers, 5 cm columns, 70 m with a sponge behind.
The bound wave has an amplitude of 2.12 mm and a wavelength of 16.1 m; a
free wave of this frequency is 22.1 m long, so the two beat over 59.6 m.

![Second-order generation: bichromatic groups](doc/figures/second_order.png)

| | amplitude at f₁ − f₂ at x = 1, 20, 40, 60 m | phase against the bound wave |
|---|---|---|
| theory, bound wave | 2.12 mm everywhere | 0° |
| linear generation | 0.16, 2.66, 4.07, 3.70 mm | 130°, 48°, 1°, −50° |
| second-order generation | 2.11, 1.98, 1.71, 1.48 mm | 0°, −3°, −5°, −10° |

With linear generation the long wave starts from nothing at the
wavemaker and grows to twice the bound amplitude after 45 m, the beat of
the bound wave with the free one. With second-order generation it has
the theoretical amplitude and phase at the wavemaker and no beat. Its
amplitude then falls by 30% over 60 m, where the product of the two
primary amplitudes falls by 5%; the reason is not known (two layers, or a
small free wave that is left). The primary waves gain as well: with the
free long wave in the flume the two components exchange energy (10.4 and
16.5 mm at 40 m), without it they stay within 14.2–14.7 mm.

Two waves that cross at an angle are in 6.26: the bound wave against the
theory for four angles, and the angle beyond which a linear wavemaker makes
no free long wave.

**The flume of Boers** (6.14, two layers, the breaking set of 6.14) is
where the missing bound waves showed: the long waves were 0.5–1.5 cm
higher than the measured incoming ones.

![Boers 1B with second-order generation](doc/figures/second_order_boers.png)

| Boers 1B, two layers | linear generation | second-order generation |
|---|---|---|
| H_m0 at the 35 gauges, rms (mean) | 0.93 (+0.76) cm | 0.69 (+0.33) cm |
| H_m0 below f_p/2 at the eight stations (measured incoming: 2.9, 3.5, 4.4, 5.0, 4.9, 5.1, 4.9, 5.0 cm) | 3.4, 4.6, 5.6, 6.5, 6.1, 6.3, 6.3, 6.4 cm | 3.3, 3.7, 4.6, 5.4, 4.9, 5.1, 5.4, 5.0 cm |
| the same, rms error | 1.2 cm | 0.3 cm |
| T_m02 (0–2 Hz) above that of the measured spectra | 4–5% to x = 16 m, 9–21% after | 1–3% to x = 16 m, 1–13% after |

The long waves are now the measured ones within 0.5 cm at every station,
the periods follow, and H_m0 at the four stations behind the bar, which
was 0.6–1.1 cm too high, is within 0.3 cm. SWASH's published run has
0.96 cm rms for H_m0.

**The Petten foreshore** (6.15, test 1.04 with the dike) does not gain.
The bound waves of the imposed spectrum have H_m0 = 0.51 m at the
wavemaker, but the long waves at `deep` stay at 0.69 m (0.68 m with
linear generation, measured 1.20 m), and from `mp3` to the toe they are
0.13–0.28 m lower than with linear generation, which was within 0.08 m of
the measurements at the four inner stations and is now 0.12–0.35 m below
them (rms 0.34 m against 0.21 m; short waves 0.33 m against 0.29 m). The
free long waves of the linear wavemaker had stood in for long waves that
the test has for another reason. A candidate is the wave board of the
laboratory, which reflects the long waves that come back from the dike,
where the model's boundary absorbs them. This has not been tested.

`make_figures.sh` has the commands of the two figures, and the regression
suite has a case with the option (`second`).

---

### 5.11 Discharge through sections and pressure forces on walls

Two outputs for structures (section 3): `discharge` gives the flux
through a vertical section and its time integral, and `forces` the
pressure force on patches and its moment. `validation/structures.py`
tests them against exact results, and `validation/unstructured.py force`
against the diffraction theory of a cylinder.

![structures](doc/figures/structures.png)

*(a) Force of solitary waves on a wall, above the still-water force F₀ =
ρgh²/2. (b) Run-up and largest force against H/h. (c) Discharge at the dam
after a dam break, over Ritter's value.*

**Standing wave between two walls** (a/h = 10⁻³, five periods). Force and
moment about the bed on a wall, per unit width, against linear theory,
F = ρga tanh(kh)/k and M = ρga (kh sinh kh − cosh kh + 1)/(k² cosh kh):

| kh, layers | mean force / (ρgh²/2) | force amplitude / theory | mean moment / (ρgh³/6) | moment amplitude / theory |
|---|---|---|---|---|
| 1, 2 | 1.000008 | 1.012 | 1.000014 | 0.996 |
| 1, 5 | 1.000001 | 1.000 | 1.000002 | 0.998 |
| 3, 2 | 1.000001 | 1.003 | 1.000003 | 0.977 |
| 3, 3 | 1.000001 | 1.001 | 1.000002 | 0.990 |
| 3, 5 | 1.000000 | 0.999 | 1.000001 | 0.995 |

The force is the sum of the face pressures. The moment needs more: with
the pressure of a face placed at its centre the still-water moment came
out 12.5% too high with two layers (2% with five), because the pressure
varies over the height of a layer. The hydrostatic part of that variation
is now integrated exactly over every face, which is what the table has.
The integral of the discharge through a section at L/4 equals the change
of the volume beyond it to 5·10⁻¹² m² (the eight digits of the surface
snapshots), because it is advanced with the weights of the free-surface
equation. A run on two processors with a section on the processor
boundary gives the discharge of the serial run to 10⁻¹¹ m³/s and the
force to the last digit written. A dam-break run restarted at 1.5 s
continues the discharge and its volume to 10⁻¹² (ten digits written).

**Solitary wave reflected by a wall** (h = 1 m, five layers, Δx = 5 cm):

| H/h | run-up / h | Su & Mirie (1980) | (F_max − F₀)/F₀ | hydrostatic force at the run-up | impulse / 2ρcm |
|---|---|---|---|---|---|
| 0.1 | 0.2057 | 0.2058 | 0.424 | 0.454 | 0.999 |
| 0.2 | 0.4226 | 0.4260 | 0.863 | 1.024 | 1.006 |
| 0.3 | 0.6527 | 0.6653 | 1.275 | 1.731 | 1.013 |

The run-up is within 0.1, 0.8 and 1.9% of the third-order result of Su &
Mirie. The impulse of the force above F₀ must be twice the momentum of the
wave, ρcm with m the volume of the wave and c its speed, and is so
within 1.3% (m from the first snapshot, c from the crest at a gauge). The
largest force stays below the hydrostatic force of the highest run-up, by
7% at H/h = 0.1 and 26% at 0.3, and comes 0.01–0.04 s before the highest
run-up. The water at the wall accelerates downwards there, so the
pressure is below hydrostatic.

**Dam break on a dry bed** (h₀ = 0.1 m, two layers, Δx = 2 cm, a 1 mm
film). The discharge at the dam is 0.02909 m²/s between 1 and 3 s, 0.991
of Ritter's 8/27 h₀√(gh₀). Its integral differs from the volume beyond the
dam by 2·10⁻⁶ m² of 0.088 m² after 3 s (with wetting and drying the
columns that change state restart from the film, so the two are not equal
to round-off). The force on the wall behind the dam, which the
rarefaction has not reached, is ρgh₀²/2 to all ten digits written.

**Vertical cylinder** (the case of 5.8: ka = 0.92, kh = 1.37, 97 156
prisms). The first harmonic of the in-line force over t = 8–12 s is
7.67 N, 0.949 of MacCamy & Fuchs (1954), and the moment about the bed
0.944 of theirs. The run-up in front of the cylinder was 0.947 of the
theory in 5.8 (1.62 against 1.71 a_I), so the force follows the waves
that arrive, which are 5% lower than asked for. The transverse force on
the half cylinder of the mesh is 176.58 N, the hydrostatic ρgh²/2 · 2a.

### 5.12 Vegetation and porous structures

Drag and inertia terms for stems and for rubble (section 3). The two
tests here are against theory (`validation/resistance.py`). Section 6.20
has the laboratory cases of the NHWAVE papers (Ma et al. 2013 for
vegetation, Ma et al. 2014 for porous structures).

![resistance](doc/figures/resistance.png)

*(a) Wave height over a canopy between 10 and 18 m against Dalrymple et
al. (1984). (b) Reflection and transmission of long waves at a porous
block against the long-wave solution.*

**Waves over rigid stems.** Regular waves (H = 5 cm, T = 1.5 s, h =
0.45 m, kh = 1.06) cross 8 m of stems 0.25 m high (1110 per m², 5.2 cm
wide, the canopy of Asano et al. 1988), five layers, Δx = 4 cm. With
linear wave kinematics the height falls as H/H₀ = 1/(1 + βx) (Dalrymple
et al. 1984):

| C_D | β fitted over the canopy [1/m] | β of the theory | H/H₀ at the end | theory |
|---|---|---|---|---|
| 0.1 | 0.0263 | 0.0263 | 0.822 | 0.826 |
| 0.3 | 0.0784 | 0.0791 | 0.614 | 0.613 |
| 1.0 | 0.2506 | 0.2649 | 0.331 | 0.321 |

The damping coefficient is within 1% for the two lower drag
coefficients and 5% low for the highest, where two thirds of the height
are lost in three wavelengths and the kinematics are no longer those of
an undamped wave. With the drag on the vertical velocity as well
(`vertical yes`, as NHWAVE applies it) β is 10% above the theory at
C_D = 0.3, because the theory has the drag of the horizontal velocity
only. A drag coefficient calibrated with one form does not carry over
to the other.

**Long waves through a porous block.** Waves of T = 5 s and 2 mm on
0.4 m of water (kh = 0.26) meet a block 1 m long with n = 0.5,
γ = 0.34 and a linear resistance a, two layers. In the block
n ∂η/∂t + h ∂u/∂x = 0 and S ∂u/∂t = −g ∂η/∂x − a u with
S = (1 + γ(1−n)/n)/n, and the surface elevation and the flux are
continuous at its faces (Sollitt & Cross 1972; Madsen 1974):

| a [1/s] | K_R | theory | K_T | theory |
|---|---|---|---|---|
| 0 | 0.534 | 0.534 | 0.845 | 0.846 |
| 0.5 | 0.502 | 0.502 | 0.781 | 0.783 |
| 2 | 0.490 | 0.494 | 0.629 | 0.632 |
| 8 | 0.649 | 0.662 | 0.330 | 0.336 |

Reflection and transmission are within 2% of the theory. The case
without resistance tests the storage n ∂η/∂t and the inertia alone: with
neither, the block would not reflect.

**Dam break through a porous dam** (25 cm of water behind a gate, a dam
of crushed rock 0.29 m long, n = 0.49, D50 = 1.59 cm, a dry bed beyond).
The run is stable with four layers and Δx = 5 mm, and the water volume,
pores counted with their porosity, stays at 0.07046 m² to the five
digits printed. Section 6.20 compares the test of Liu et al. (1999) with
the measured surface profiles.

The regression suite has a short case of each kind (`veg`, `por`), and
one of each with k–ε and the turbulence of stems and pores (`canopy`,
`porke`; 6.35).

### 5.13 Density stratification

The transported scalar and its buoyancy (section 3), tested on two flows
with known answers (`validation/stratified.py`).

![stratified](doc/figures/stratified.png)

*(a) Interface at the wall in an internal seiche. (b) Front of a lock
exchange along the bed.*

**Internal seiche.** Two layers of 0.5 m with a density difference of 2%
in a closed basin of 4 m, the interface tilted by 2 cm (half a cosine)
and 4 cm thick, 80 columns, central convection for the velocity. Two
sharp layers under a rigid lid have a period of 37.03 s. An interface of
finite thickness has a longer one, which follows from the vertical mode
of its density profile.

| layers | period | period of the profile, interface as at the start and at the end |
|---|---|---|
| 20 | 39.17 s | 38.68 s (4.1 cm), 39.31 s (5.5 cm) |
| 40 | 38.48 s | 37.97 s (2.4 cm), 38.64 s (4.0 cm) |

The period lies between the two values of the profile in both runs, 1.5%
apart. The interface thickens by 1.5 cm in three periods through the
bounded convection scheme of the scalar, and the amplitude after three
periods is 1.05 of the first.

**Lock exchange.** Salt water (1% denser) fills the left half of a tank
of 3 × 0.3 m, slip walls, 300 × 60 cells. The fronts travel at 0.488
(bed) and 0.482 (surface) of √(g′H), against the 0.5 of Benjamin (1968)
for a current without losses. With the Smagorinsky model (C_s = 0.2) the
front along the bed has 0.484, and in a 3D tank (2 × 0.2 × 0.2 m,
200 × 20 × 40 cells, a gate that is uneven across the tank) 0.473. The
scalar stays between 0 and 1 in all runs. The 3D run remains nearly
two-dimensional over its 12 s: the cross-tank velocity reaches 1 cm/s
beside 11 cm/s along the tank.

### 5.14 Waves on a current

Regular waves (T = 1.2 s, H = 2 cm) travel from a depth of 0.5 m over a
1:24 slope onto a shelf of 0.25 m, on a current with the discharge q per
unit width, so the current doubles on the shelf (`validation/wave_current.py`;
Δx = 2 cm, 10 layers, Δt = 0.01 s, 90 s). The boundary at the deep end makes
the waves on the current and lets the current in or out. A sponge with the
current as its target and a boundary with `waveHeight 0` close the shelf.
Linear theory gives the wavelength from the Doppler-shifted dispersion
relation and the amplitude from the conservation of wave action,
a² (c_g + U)/σ = constant, with the depths and currents of the run.

![waves on a current](doc/figures/wave_current.png)

*(a) Amplitude of the first harmonic along the flume (grey: the slope).
(b) Wavelength and (c) amplitude ratio on the shelf against the current
there. Lines: linear theory.*

| current on the shelf | wavelength, deep | wavelength, shelf | a₂/a₁ | set-down of the shelf |
|---|---|---|---|---|
| −0.30 m/s (opposing) | 1.748 m (1.753) | 1.125 m (1.139) | 1.315 (1.336) | −3.9 mm (−3.5) |
| −0.20 m/s | 1.852 m (1.855) | 1.326 m (1.333) | 1.153 (1.159) | −1.8 mm (−1.5) |
| none | 2.046 m (2.048) | 1.659 m (1.659) | 0.997 (1.001) | 0.0 mm |
| +0.20 m/s (following) | 2.231 m (2.230) | 1.956 m (1.951) | 0.917 (0.922) | −1.5 mm (−1.5) |
| +0.30 m/s | 2.321 m (2.317) | 2.099 m (2.090) | 0.888 (0.893) | −3.5 mm (−3.4) |

In brackets: theory. The wavelengths are within 0.5% of theory (1.2% for
the strongest opposing current) and the amplitude ratios within 0.6%
(1.6%). The amplitude made at the boundary is within 0.7% of the 10 mm
asked for, and the reflection from the slope and the shelf end is below
1%. Without the Doppler shift in the wave number the wavelength on the
shelf would be off by 20 to 47%.

### 5.15 Sediment: settling, pick-up and mixing, bedload and bed change

Three tests with known answers (`validation/sediment.py`).

![sediment tests](doc/figures/sediment_tests.png)

*(a) Bed rise under a settling suspension. (b) Concentration over a loose
bed that starts at x₀, 40 layers; lines: fine-grid march, dashed: the
equilibrium profile. (c) A hump moved by bedload; lines: the simple-wave
solution.*

**Settling.** A suspension (C₀ = 0.01, w_s = 1 cm/s) settles in still
water of 0.5 m, 50 layers. The bed rises at w_s C₀/(1 − p − C₀), the speed
of the kinematic shock between suspension and bed, and ends
C₀ H/(1 − p) = 8.333 mm higher. The run has 5.92 mm after 35 s (theory
5.93) and 8.328 mm at the end. With no mixing the exponential fitting of
the settling flux (6.24) is upwind, and the front of the suspension
reaches the bed spread over a few layers (7.43 mm at 45 s, theory 7.63).
Suspended plus deposited solids stay within 0.1% of the initial volume.

**Pick-up and mixing.** Clear water (0.5 m/s, 0.4 m deep, uniform over the
depth, constant diffusivity 4·10⁻³ m²/s) flows onto a loose bed of 200 μm
sand with van Rijn's pick-up function and w_s = 2 cm/s. The reference is a
march of U ∂C/∂x = ∂/∂z(ε ∂C/∂z + w_s C) on 400 cells with the same
pick-up; far downstream it tends to (E/w_s) exp(−w_s z/ε).

| layers | suspended load at 1, 3, 7, 15, 23 m against the march | rms of the profiles |
|---|---|---|
| 20 | +5.1, +4.7, +4.6, +4.6, +4.6% | 1.7–2.4% of the largest value |
| 40 | +2.7, +2.3, +2.1, +2.1, +2.1% | 0.8–1.1% |

The load develops over the right length, and the error halves with the
layer height: the deposition takes the concentration of the bottom cell,
half a cell above the bed.

**Bedload and bed change.** A Gaussian hump (5 cm high, σ = 0.8 m) lies in
a channel of 0.5 m with 0.5 m/s. With q_b = A u³ (Grass) and a steady flow
the bed is a simple wave: each level travels at (dq_b/dz_b)/(1 − p), so
the crest moves 1.5 times faster than the foot and the front steepens.
Δx = 5 cm, 5 layers, `morFac 20`, no slope term.

| bed time | crest at (simple wave) | crest height | rms difference |
|---|---|---|---|
| 400 s | 5.83 m (5.85) | 49.9 mm | 0.13 mm |
| 800 s | 6.68 m (6.69) | 50.0 mm | 0.30 mm |
| 1200 s | 7.53 m (7.53) | 50.4 mm | 0.75 mm |

The hump keeps its height and its volume (within 0.15%) and the profile
stays within 1.5% of the height. After 1600 s the front of the simple wave
breaks. The model has no flow separation, the slope term was off, and the
crest then grows (59.6 mm at 2400 s), so a real case needs the slope term
or the avalanching.

*Two points of the method came out of this test.* (1) With the cell-centre
velocity of the momentum equation the crest lost 12% of its height in
600 s of bed time. On the sloping σ-cells that velocity deviates from the
discharge of the column by 0.2 times the bed slope (0.8% here), and
through u³ this acts as a down-slope transport of about 0.8 |q_b| ∇z_b. The
transport formulas now take the velocity from the face fluxes,
u = Σ φ_f (x_f − x_c)/V, which carries the discharge exactly: the rms
difference fell from 2.3 mm to 0.1 mm. (2) A bed that changes in the
column next to an outflow with a prescribed velocity deepens without
bound, because the flux through the deeper face grows with it. The bed is
therefore fixed in the columns at such boundaries.

On two processors the bed change of the hump equals that of the serial
run to 2·10⁻⁹ m (26 mm of change).

### 5.16 Two stratifying scalars: salinity and temperature

`stratification` takes any number of scalars (section 3). Each has its
own transport equation, molecular diffusivity and turbulent Prandtl
number, and the density is the sum of their contributions, linear or with
a quadratic term. A scalar with `beta 0` is a passive tracer. The
schemes need a `div(phi,<name>)` and the solvers an entry for every
scalar. Four tests with known answers (`validation/two_scalars.py`):

![two scalars](doc/figures/two_scalars.png)

*Left: salinity and temperature in a tank at rest after 40 s (dotted: at
the start). Right: the fronts of a lock exchange with the density
difference from salinity alone and from salinity and temperature in equal
parts.*

| test | result |
|---|---|
| A tank at rest, 0.2 m deep, 80 layers: warm fresh water over cold salt water, κ = 10⁻⁵ m²/s for T and 10⁻⁶ m²/s for S, 40 s | rms difference from the exact profiles 8·10⁻⁵ (T) and 3·10⁻⁴ (S) of the difference between the layers; the interfaces grow from 14 mm to 72.1 mm (exact 72.2) and 26.4 mm (exact 26.5) |
| the density that the solver writes, with a quadratic term for T | equal to β_S S + β_T (T − T₀) + β₂ (T − T₀)² to 2·10⁻¹² |
| lock exchange where salinity (+1) and temperature (+5 K) of the left half cancel in the density | largest velocity 10⁻¹³ m/s in 8 s (√(g′H) of the salinity alone: 0.17 m/s) |
| lock exchange with half the density difference from salinity and half from temperature, against the run with salinity alone | density fields equal to 3·10⁻⁹ of the difference, fronts identical; front speeds 0.507 (bed) and 0.494 (surface) √(g′H), Benjamin (1968) 0.5 |
| temperature against the mixing line with salinity in that run | within 1.2·10⁻⁶ K of 2.5 K |

Two scalars with the same diffusivities and boundary conditions of the
same kind stay on one mixing line, since the bounded convection scheme
limits both in the same way. The run with one scalar in the earlier
notation gives the same numbers as before (the regression case `lock`).
A river that is warmer than the sea is in 6.28.

## 6. Validation against NHWAVE: the tests of Ma et al. (2012)

Ma, Shi & Kirby (2012) introduced NHWAVE with seven tests. They were run here
with NHWAVE and NHFOAM on the same set-ups, from the simplest upwards, and
each was used to look for weaknesses of NHFOAM before moving on.
`validation/ma2012.py` writes the cases for both models.

| test (Ma et al. 2012) | reference | status |
|---|---|---|
| 4.1 standing wave in a closed basin, kD = π, 2π, 3π | linear theory | 6.1 |
| 4.2 solitary wave, H/h = 0.5 | exact solution | 6.2 |
| 4.3 periodic waves over a submerged bar | Luth et al. (1994) | 6.3 |
| 4.4 elliptic shoal on a 1:50 slope | Berkhoff et al. (1982) | 6.4 |
| 4.5 breaking solitary wave run-up | Synolakis (1987) | 6.6 |
| 4.6 3D rigid landslide, d = 61 mm | Enet & Grilli (2007) | 6.5 (and 5.5) |
| 4.7 longshore current on a plane beach | Visser (1991) | 6.8 |
| (NHWAVE example) surf zone | Ting & Kirby (1994) | 6.6, 6.7 |
| (NHWAVE example, NTHMP 6) solitary waves on a conical island | Briggs et al. (1995) | 6.9 |
| (NTHMP 5, in NHWAVE's benchmark report) solitary waves on a composite beach with a wall | Yeh et al. (1996) | 6.10 |
| (NHWAVE example, NTHMP 7) tsunami run-up in the Monai valley | Matsuyama & Tanaka (2001) | 6.11 |
| the same on meshes refined around the valley (NHFOAM only) | Matsuyama & Tanaka (2001) | 6.12 |
| the tutorials of SWASH, and its laboratory cases with one and two layers (NHFOAM only) | Zijlema et al. (2011), Smit et al. (2013) | 6.13 |
| irregular breaking waves on barred beaches, with the measurements read from the figures of SWASH's paper (NHFOAM only) | Battjes & Janssen (1978), Boers (1996) | 6.14 |
| irregular waves over a shallow foreshore at prototype scale, with the wave heights from the spectra in the figures of SWASH's paper (NHFOAM only) | Van Gent & Doorn (2000) | 6.15 |
| wave-driven circulation on a barred beach with rip channels, with the measurements and the bed from the figures of SWASH's paper (NHFOAM only) | Haller et al. (2002) | 6.16 |
| the whole-wave breaking set as the default: undertow, longshore current, SWASH's tutorial 4 and the flumes again (NHFOAM only) | Ting & Kirby (1994), Visser (1991), Battjes & Janssen (1978), Boers (1996) | 6.17 |
| the loss of irregular waves on the way: TVD limiter, time scheme and a blended convection scheme (NHFOAM only) | SWASH's tutorial 3 scaled to a flume, Ting & Kirby (1994), Battjes & Janssen (1978) | 6.18 |
| run-up and overtopping of a dike against the design formulas (NHFOAM only) | the Petten foreshore of Van Gent & Doorn (2000), Van Gent (2001), EurOtop (2018) | 6.19 |
| vegetation and porous structures against measurements and the NHWAVE curves of the papers | Dubi & Tørum (1997), Løvås & Tørum (2001), Liu et al. (1999), Hieu & Tanimoto (2006); Ma et al. (2013, 2014) | 6.20 |
| turbulence of stems and stones: channel flow through stems, a solitary wave at a 3D porous block, breaking over a submerged breakwater | Shimizu & Tsujimoto (1994), Lara et al. (2012), Hieu & Tanimoto (2006); Ma et al. (2013, 2014) | 6.35 |
| large-eddy simulation of a stratified shear flow in a vertical plane, against the numbers of the paper | Zhou et al. (2017) | 6.21 |
| a steady current past a submerged island, and one-way nesting in FUNWAVE-TVD on a laboratory beach and in Hilo Harbor | Lloyd & Stansby (1997), Mase & Kirby (1992), Zhang et al. (2017) | 6.22, 6.23 |
| suspended load and concentrations over a loose bed and the migration of three trenches, with the closures van Rijn used | van Rijn (1986, 1987), points digitized for ANUGA, concentrations read from the paper | 6.24 |
| monochromatic waves on an opposing current in a narrowing channel, up to blocking | Chawla & Kirby (2002), Fig. 8 read from the vector graphics | 6.25 |
| the same channel with a second scalar, a river 10 K warmer than the sea (no measurements) | Zhou et al. (2017) for the set-up | 6.28 |
| the trailing waves of a sliding body against linear theory, and the landslide benchmark with 3 to 10 layers, two depths and a stopped slide | linear potential theory; Enet & Grilli (2007), the files of the NTHMP benchmark | 6.29 |
| a tsunami bore over a dune on a sand bed, six cases: elevation and velocity over the fixed bed, bed change over the sand bed | Yoshii et al. (2017, 2018), NTHMP sediment benchmark 3; FUNWAVE-TVD (Malone, Kirby & Shi) | 6.30 |
| Ting & Kirby's beach on the measured bed: the surf zone, one onset for two beaches with 1 to 10 layers, and the undertow with vertical mixing | Ting & Kirby (1994), Hansen & Svendsen (1979) | 6.31 |
| the undertow with an eddy viscosity that grows after breaking and the roller stress, on two beaches with 2 to 10 layers | Ting & Kirby (1994), Hansen & Svendsen (1979) | 6.32 |
| the surf zone with five and ten layers on a finer grid, the crests and troughs before breaking, a hydrostatic front that grows after the onset and a roller carried at the wave speed (tests, not kept) | Ting & Kirby (1994), Hansen & Svendsen (1979) | 6.33 |
| the mass flux of the roller and the undertow, on two beaches with 2 to 10 layers | Ting & Kirby (1994), Hansen & Svendsen (1979), Svendsen (1984a, b) | 6.34 |
| the mass and momentum fluxes of the roller with regular and random waves on a 1/20 slope | Okayasu & Katayama (1992) | 6.37 |
| why five and ten layers broke early: where the onset fires, the fronts without an onset, the shoaling of steady waves, and an onset that grows with the layers | Ting & Kirby (1994), Hansen & Svendsen (1979) | 6.38 |
| the crest at the start of breaking with a front that stays non-hydrostatic, and why it does not change the undertow of the transition region | Ting & Kirby (1994), Hansen & Svendsen (1979) | 6.39 |
| a Crank–Nicolson time scheme without damping: regular and irregular waves in a flume, the directional seas behind a shoal, breaking and run-up; the blended convection scheme on triangles | the expression for the backward scheme, linear shoaling, Vincent & Briggs (1989), Synolakis (1987) | 6.40 |
| the Petten foreshore, the longshore current and the basin with rip channels again with the present default breaking set | Van Gent & Doorn (2000) through Zijlema et al. (2011), Visser (1991), Haller et al. (2002) | 6.41 |
| turbulence through the surface of the breaking fronts and a surface without tangential stress, with the k–ω closure: the turbulent kinetic energy and the undertow with five and ten layers | Ting & Kirby (1994); Derakhti et al. (2016a, b), Feddersen & Trowbridge (2005) | 6.42 |
| the flux of k with the roller on beaches that did not set it: the undertow of regular and random waves, and wave heights on a beach and over a submerged breakwater | Okayasu & Katayama (1992), Hansen & Svendsen (1979), Hieu & Tanimoto (2006) | 6.43 |
| a length scale of the turbulence at the surface of the fronts, and the k–ω closure on a slip bed with quadratic friction in place of the no-slip bed | Ting & Kirby (1994), Hansen & Svendsen (1979), Okayasu & Katayama (1992); Feddersen & Trowbridge (2005) | 6.44 |
| the bed shear stress of the slip bed and of the wall functions next to the laminar boundary layer, the breaking point against the bed friction, and the skin friction of the sediment module under waves | Ting & Kirby (1994), Hansen & Svendsen (1979); Jensen et al. (1989), Soulsby (1997), Soulsby & Clarke (2005) | 6.45 |
| a skin friction of the sediment for waves, the log law at the edge of the wave boundary layer: its limits, a steady current, and sand on a beach with five and ten layers | Ting & Kirby (1994); Soulsby (1997), Soulsby & Clarke (2005), van der A et al. (2013) | 6.46 |
| the near-bed mixing of the waves and a bottom cell with the load of its profile: the suspended load in a flat flume with five to 40 layers against a resolved column, a steady current, and a beach with five and ten layers (no measured concentrations) | van Rijn (2007), van Rijn (1986) for the steady flume, Ting & Kirby (1994) for the beach | 6.47 |
| suspended sand under irregular waves that do not break against measured concentrations: the flume that Lesser et al. used for DELFT3D and eight Delta Flume tests of van Rijn's table, with the inputs of a flat bed and those of van Rijn for ripples | Lesser et al. (2004), van Rijn (2007), van Rijn et al. (1993), Chung et al. (2001) | 6.48 |
| the reference concentration of van Rijn's time-averaged effective stress, with A_w the peak orbital excursion: a steady current and the benchmarks of 6.48 | van Rijn (2007; n.d.; 2023), van Rijn (1986), Lesser et al. (2004) | 6.49 |
| gauges interpolated between the columns; the landslide of Enet & Grilli read at its gauges, and against NHWAVE on grids of 2 and 1 cm | Enet & Grilli (2007), Ma et al. (2012) | 6.50 |
| a bed motion read from files: a rigid and a spreading body over a flat bed against the solver's body and linear theory, and the slide of sedInterFoam turned into the files | Enet & Grilli (2007), Grilli et al. (2017) | 6.51 |
| where the breaking region starts with the whole-wave set, and the onset thresholds that follow | Ting & Kirby (1994), Battjes & Janssen (1978), Boers (1996), Hansen & Svendsen (1979) | 6.27 |
| short-crested waves in a basin: directional spreading and the bound long waves of crossing waves against exact answers, a regular wave and two directional seas behind a shoal against measurements | Vincent & Briggs (1989), nine points from the FUNWAVE-TVD benchmark, 36 points read from Nwogu & Demirbilek (2001); Sharma & Dean (1981) | 6.26 |

Three of the tests changed the code and its defaults: the standing waves
showed that the TVD scheme damps steep short waves, the solitary wave that
the time integration was only first order for nonlinear waves, and the surf
zone of Ting & Kirby that the bores need a breaking eddy viscosity (6.7).

### 6.1 Standing wave in a closed basin

![basin](doc/figures/ma2012_basin.png)

L = 20 m (one wavelength), a = 0.1 m, D = 10, 20, 30 m, Δx = 0.2 m, 30 s;
normalised rms error at x = 17.5 m against linear theory, as in the paper.
Our NHWAVE runs reproduce the published errors to within 0.1 percentage
points. NHFOAM's error is 2.5–4 times smaller with `limitedLinearV` and
3–20 times smaller with `filteredLinear2V 0.2 0`:

| kD | layers | Ma et al. | NHWAVE | NHFOAM, limitedLinearV | NHFOAM, filteredLinear2V |
|---|---|---|---|---|---|
| π | 3 / 5 / 10 | 1.63 / 0.90 / 0.53% | 1.69 / 0.87 / 0.60% | 0.65 / 0.18 / 0.11% | 0.56 / 0.12 / 0.11% |
| 2π | 3 / 5 / 10 | 3.07 / 1.50 / 0.64% | 3.05 / 1.43 / 0.66% | 1.08 / 0.67 / 0.24% | 0.16 / 0.16 / 0.17% |
| 3π | 3 / 5 / 10 | 4.90 / 2.50 / 1.00% | 4.81 / 2.40 / 0.94% | 1.28 / 1.17 / 0.48% | 0.25 / 0.17 / 0.17% |

The difference between the two schemes is damping: at kD = 3π with 3
layers, `limitedLinearV` loses 8.5% of the amplitude in 30 s,
`filteredLinear2V` 1.7%. The damping is nonlinear (a wave ten times smaller
loses 0.09%) and does not depend on Δt.

### 6.2 Solitary wave

![solitary](doc/figures/ma2012_solitary.png)

H/h = 0.5, h = 1 m, Δx = 0.1 m, 3 layers, 40 s (150 m). Both models start
from the exact solution of Babenko's equation (`validation/solitary_exact.py`,
Petviashvili iteration to a residual of 1e-13). Peaks of η, and of u and w at
mid-depth, after 40 s:

| run | η | u | w | crest | CPU |
|---|---|---|---|---|---|
| NHWAVE (CFL 0.5) | −2.3% | −0.7% | +0.4% | −0.08 m | 570 s |
| NHFOAM before the fix (Δt = 5 ms) | −6.4% | −4.3% | −4.6% | −0.77 m | 240 s |
| … with Δt = 10 ms / 2.5 ms | −10.3% / −4.4% | −7.6% / −2.6% | −9.4% / −2.2% | −1.37 / −0.47 m | |
| … with 2 (or 3) outer correctors | −2.3% | −0.9% | +0.2% | −0.17 m | 390 s |
| NHFOAM, flux extrapolation | −2.3% | −0.9% | +0.3% | −0.17 m | 210 s |
| NHFOAM, flux extrapolation, `filteredLinear2V` | **−1.0%** | **−0.2%** | **+1.6%** | **−0.07 m** | 210 s |

Before the fix the error grew linearly with Δt: the convection term was
linearised with the flux of the previous time level, a first-order error.
Neither the convection scheme, 5 layers nor a non-orthogonal corrector
changed it, and a second outer corrector gave the same result whether the
mesh was moved again or not. Extrapolating the convecting flux removes the
error at no cost. With `filteredLinear2V` the wave then keeps its height
after an initial adjustment of about 1%.

### 6.3 Submerged bar with 3 layers

![bar3](doc/figures/ma2012_bar.png)

NHWAVE's own example (`examples/submerged_bar`: boundary wavemaker, 10 m
sponge, Δx = 2 cm, 3 layers, CFL 0.5, bottom friction Cd = 0.006 as
distributed) with all ten gauges, against NHFOAM on the same domain with an
8 m wave zone upstream of NHWAVE's wavemaker, Δt = 5 ms. 40 s runs, compared
with Luth et al. case A over the last 4 s, one time shift per run:

| | NHFOAM | NHWAVE | NHFOAM before the fix |
|---|---|---|---|
| rms error over the 10 gauges | 0.31 cm | 0.24 cm | 0.16 cm |
| mean \|ΔH\|/H | 4.9% | 3.8% | 4.6% |
| phase at x = 35.7–41 m relative to x = 22 m | 0.05–0.08 s early | 0.03–0.08 s early | 0.01–0.035 s early |

After the fix NHFOAM's waves over and behind the bar are as early as
NHWAVE's, by up to 0.08 s. Before it they were closer to the measured phase,
because the first-order lag slowed them by about 0.5%, the same lag that
delayed the solitary wave; with the fix, halving Δt moves the phase by less
than 0.005 s. Most of the rms error is this phase error, which both models
share. A second outer corrector, filtered convection or the TVD
scheme change the rms error by less than 0.02 cm.

### 6.4 Elliptic shoal (Berkhoff et al. 1982)

![berkhoff](doc/figures/ma2012_berkhoff.png)

The bathymetry of Ma et al. (2012) (their eqs. 49–51) matches NHWAVE's
`examples/berkhoff` to 2 mm. To keep both runs to a few hours on one core,
the grid is twice as coarse as in the paper in x and y (Δx = 5 cm,
Δy = 10 cm, 600 × 200 columns, 29 cells per wavelength offshore) with 3
layers. NHWAVE: boundary wavemaker, 3 m sponge, CFL 0.5, bottom drag 0.006
as distributed; NHFOAM: 3 m wave zone upstream of NHWAVE's wavemaker, the
same sponge, Δt = 10 ms, flux extrapolation, `filteredLinear2V`. NHFOAM's
wave train arrives 2.25 s later (zone and ramp), so its wave heights are
taken over the five periods ending at 32.25 s, NHWAVE's over those ending at
30 s. Normalised rms error of H per section (Ma et al.'s definition):

| section | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | mean |
|---|---|---|---|---|---|---|---|---|---|
| NHFOAM, Δx = 5 cm | 0.06 | 0.12 | 0.13 | 0.18 | 0.21 | 0.24 | 0.14 | 0.14 | 0.15 |
| NHWAVE, Δx = 5 cm | 0.41 | 0.45 | 0.54 | 0.62 | 0.67 | 0.56 | 0.52 | 0.46 | 0.53 |
| NHWAVE, Δx = 2.5 cm, 5 layers (Ma et al. 2012) | 0.07 | – | 0.11 | – | 0.11 | – | – | – | – |

NHFOAM reproduces the focusing (2.1–2.2 H₀ at sections 3–4) on the coarse
grid, with errors at sections 1 and 3 close to those of NHWAVE on the
paper's grid. On the coarse grid NHWAVE has the right pattern but only about
60% of the heights: its incident waves lose 30% of their height in the first
10 m, NHFOAM's 5%. Sections 4–8 are not fully established by the end of the
window (their errors move by up to 0.08 with a ±1 s shift).

The NHFOAM run with `filteredLinear2V` failed at t ≈ 35 s, after the
window and outside the measured area: in the shallow corner at the south
wall (h = 0.07 m from x ≈ 22.7 m) the shoaled waves reach H/h ≈ 1 and break.
Restarted from 30 s with `limitedLinearV` and the HFA, it ran to 37 s (up to
171 breaking columns there) with the same mean error over the sections
(0.17 at the window ending at 34.5 s, 0.14 at 37 s). A domain in which waves
break anywhere needs the TVD scheme and the breaking model.

### 6.5 3D rigid landslide (rerun of 5.5 with the fixes)

![landslide2](doc/figures/ma2012_landslide.png)

The leading trough and crest change by less than 2%. The trailing waves,
already too large in 5.5, grew by 10–25% with the smaller numerical damping.
Largest crest and the two after it [mm]:

| | g2 | g3 | g4 |
|---|---|---|---|
| lab | 15.0, 9.1, 3.3 | 22.2, 11.3, 3.5 | 11.3, 6.4 |
| NHFOAM | 16.7, 14.9, 10.3 | 24.1, 17.4, 11.7 | 12.8, 10.3, 11.1 |
| NHFOAM before the fixes | 16.7, 13.2, 7.4 | 23.9, 15.9, 9.2 | 13.0, 9.7, 9.2 |
| NHWAVE | 16.3, 8.3, 1.1 | 20.5, 12.9, 2.5 | 12.3, 8.5, 3.4 |

The excess is therefore not missing numerical damping. Its likely cause is
the wall that replaces the beach 0.2 m from the shoreline: the waves the
slide sends shoreward are reflected there and reach the gauges at about
1.5 t₀, when the excess starts, while on NHWAVE's beach they run up. The
test needs the beach to be conclusive; with wetting and drying (6.6) it can
now be rerun with it.

**With the beach.** Rerun with the slope continued 0.25 m inland of the
shoreline (bed 6.7 cm above the still water) and wetting and drying (5 mm
film; `make_case.enet_grilli_case(xWall=-0.25)`), the leading waves change
by less than 4% and the trailing waves are no smaller: largest crest and
the two after it 17.3, 15.7, 10.7 mm at g2; 23.4, 18.2, 11.3 at g3; 12.7,
11.6, 10.7 at g4. The wall is not the cause. The trailing waves (kh = 3–5)
follow the convection scheme instead (smaller with the TVD scheme before
the fixes, smallest with NHWAVE's shock-capturing scheme, which on a grid
of 1 cm gives trailing waves close to NHFOAM's, 6.50); whether the
measured decay is physical damping that an inviscid model lacks, or comes
from details of the slide motion, remains open.

![landslide with the beach](doc/figures/landslide_beach.png)

### 6.6 Wetting and drying (test 4.5, and the surf zone)

The method is summarised in section 1; `validation/wetdry.py` builds the
cases, `plot_wetdry.py`, `plot_runup.py` and `plot_tingkirby.py` make the
figures. Compared with NHWAVE (read from `nhwave.F`):

| | NHWAVE | NHFOAM |
|---|---|---|
| mask | from η at each step: flood if a wet neighbour is higher and has more than the film; dry at the film | same |
| faces of dry cells | no mass flux; the wet side's hydrostatic pressure (a wall) | closed: no flux, a wall for the pressure gradient |
| positivity | D = max(D, MinDep) after each stage (adds water) | limiter on the outflows (conservative) |
| depth at wet faces | MUSCL (van Leer) η, HLL flux | TVD (van Leer) η, upwind next to near-dry columns |
| supercritical faces | HLL takes the upwind flux | predicted flux of the upwind cell |
| newly wet faces, puddles | HLL depth diffusion | flux only into the new column, dam-break velocity downhill; puddles held at rest |
| breaking | shock capturing (+ k–ε in the surf-zone example) | hydrostatic front approximation |

**Verification.** Still water against a dry 1:20 beach stays at rest
(|u| < 10⁻⁸ m/s after 10 s). In Thacker's (1981) parabolic basin (a = 100 m,
h₀ = 0.5 m, Δx = 1 m, 3 layers, two periods) the rms error of the planar
surface is 0.9 mm (largest 7.4 mm, for a surface that moves by ±0.16 m), and
the shorelines are within 1.7 m (0.8 m on average). In a dam break on a dry
bed (h₀ = 0.1 m), both models treat the 1 mm film as a wet bed and follow
Stoker's solution for it, not Ritter's: the fronts are at 8.95 m (NHFOAM),
8.77 m (NHWAVE) and 8.70 m (Stoker) after 3 s, against 10.94 m for a truly
dry bed. With the centred face depth NHFOAM's front was at 7.69 m.

![Thacker](doc/figures/wd_thacker.png)

![dam break](doc/figures/wd_dambreak.png)

**Breaking solitary wave on a 1:20 beach** (Synolakis 1987; NTHMP benchmark
4), H/d = 0.28, d = 0.21 m, on NHWAVE's example set-up (Δx = 2 cm, 3
layers, 5 mm film, no bottom friction, as the example). Both models start
from the exact solitary wave. The profiles follow the measurements and
NHWAVE. The maximum run-up is R/d = 0.531 at t√(g/d) = 42.5, against 0.512
for NHWAVE and 0.49–0.55 measured for H/d = 0.26–0.30 (first-order upwind
depth 0.531, centred depth 0.412, C_d = 0.006: 0.464). In the backwash, thin
puddles left on the upper beach slow the receding of the highest wet column.
A parallel run with a processor boundary in the swash gives R/d = 0.540.

![run-up](doc/figures/wd_runup.png)

![run-up in time](doc/figures/wd_runup_shoreline.png)

**Spilling breakers on a 1:35 beach** (Ting & Kirby 1994), T = 2 s,
H = 0.125 m, h = 0.4 m, x from the toe. NHFOAM: stream-function waves in a
relaxation zone, beach onto dry land, 10 layers, Δx = 2.5 cm, C_d = 0.006,
HFA. NHWAVE: its example `tingkirby` (20 layers, k–ε, cnoidal wavemaker).
Statistics over the last 10 of 30 periods (cm):

| | lab | NHFOAM | NHFOAM, β = 0.1 | NHWAVE |
|---|---|---|---|---|
| H at x = −0.5 m | 12.3 | 12.3 | 12.3 | 13.1 |
| largest H, at x | 16.5, 6.0 m | 17.3, 6.5 m | 17.1, 6.1 m | 18.0, 6.9 m |
| H at x = 8 m | 9.3 | 15.4 | 13.3 | 16.1 |
| H at x = 11 m | 3.9 | 10.0 | 8.3 | 6.4 |
| mean error of H, x > 7 m | | +6.1 | +4.2 | +4.8 |
| mean level at x = 11 m | 1.4 | 0.5 | 0.7 | 0.0 |

Shoaling and the breaking point agree with the measurements (rms error of H
0.5 cm before x = 6 m; NHWAVE 1.4 cm), but in the surf zone both models lose
too little energy and the setup is too small. In NHFOAM only the front
columns of the sawtooth bores are flagged as breaking: keeping columns
breaking down to β = 0.1 cuts the error by a third, and q = 0 in all columns
shallower than 0.23 m leaves +2.8 cm. Hydrostatic bores themselves are right
(a dam break onto a 2 cm bed matches Stoker's bore within about 1%). The
dissipation behind the hydrostatic front is addressed in 6.7.

![Ting and Kirby](doc/figures/tk_spilling.png)

### 6.7 Breaking with a breaking age and an eddy viscosity

The breaking model of section 1 adds two ingredients of Kennedy et al.
(2000) to the HFA: a persistence threshold that falls with the age of the
breaking event (β = 0.3 → β_F = 0.15 over T* = 5√(D/g)), so that the
breaking region grows over the face of a mature bore, and the breaking eddy
viscosity ν_b = B δ_b² D ∂η/∂t (δ_b = 1.2). Ting & Kirby's beach as in 6.6,
now with the time averages of the last 10 periods for the undertow (cm;
undertow: strongest offshore velocity below the trough relative to the
measured one, stations x > 6.5 m):

| | largest H, at x | H at 8 m | H at 11 m | mean error of H, x > 7 m | mean level at 11 m | undertow |
|---|---|---|---|---|---|---|
| lab | 16.5, 6.0 m | 9.3 | 3.9 | | 1.4 | 1 |
| HFA | 17.3, 6.4 m | 15.3 | 10.0 | +6.1 | 0.5 | 1.03 |
| HFA, breaking age | 17.2, 6.5 m | 14.9 | 9.8 | +5.8 | 0.6 | 0.91 |
| **HFA + eddy viscosity** (`hybrid`, default) | 17.6, 6.2 m | 12.9 | 6.6 | **+3.5** | 0.8 | 1.32 |
| … with vertical mixing | 17.7, 6.3 m | 13.4 | 8.1 | +4.4 | 1.1 | 0.65 |
| eddy viscosity alone (vertical mixing) | 18.0, 6.5 m | 13.2 | 8.0 | +4.1 | 1.2 | 0.62 |
| kinematic onset, B_k = 0.85, C = √(gD) (see below) | 21.1, 7.1 m | 13.0 | 5.3 | +3.1 | 0.9 | 1.38 |
| NHWAVE (k–ε, 20 layers) | 18.0, 6.9 m | 16.1 | 6.4 | +4.8 | 0.0 | 1.63 |

The eddy viscosity nearly halves the surf-zone error of the HFA and brings it
below NHWAVE's. With horizontal mixing (the default) the undertow keeps the
measured S-shape, 30% too strong (NHWAVE 60%); mixing through the layer
faces as well makes it nearly uniform over the depth and dissipates less.
The breaking age alone (a larger hydrostatic region) changes little, and the
eddy viscosity without the HFA is close to the hybrid with vertical mixing:
the dissipation comes from ν_b. The kinematic onset with B_k = 0.85 breaks
1.1 m late at 21 cm (√(gD) overestimates the crest speed), which its mean
error inside the surf zone hides. All variants still lose too little height
just after the breaking point (x = 6.4–8 m: lab −6.9 cm, with the eddy
viscosity −4.2 to −4.6 cm, HFA −2.0 cm, NHWAVE −1.3 cm); further in, the
decay rates are close to the measured one. Columns join a breaker above
β√(gD), the threshold of a new breaker. Joining at the lower threshold of an
old breaker cut the error of the run with vertical mixing from +4.4 to
+3.5 cm here, but on the beach of 6.8 the breaking region then crept along
the crests of the oblique waves into deep water.

![breaking](doc/figures/tk_breaking.png)

![undertow](doc/figures/tk_undertow.png)

On the spilling breakers of Hansen & Svendsen (5.6, test 061071), the default
nearly halves the rms error of H in the surf zone (x > 8.3 m: 2.98 → 1.54 cm; −19%
to +49% of the measured heights instead of +3% to +99%) and of the mean
water level (4.6 → 2.2 mm), with the same error before breaking (0.56 cm);
it breaks 0.6 m early, with the largest height 0.3 cm low.

![Hansen and Svendsen](doc/figures/hs_breaking.png)

**Sensitivity.** One parameter at a time around the default (α = 0.6,
β = 0.3, β_F = 0.15, T* = 5, δ_b = 1.2, horizontal mixing), on both beaches
(Ting & Kirby: largest H and where, mean error of H for x > 7 m, strongest
undertow relative to the measured one; Hansen & Svendsen: largest H and
where, rms error of H for x > 8.3 m):

| | T&K: largest H, cm (at x, m) | T&K: mean error of H, x > 7 m (cm) | T&K: undertow | H&S: largest H (at x) | H&S: rms of H, x > 8.3 m (cm) |
|---|---|---|---|---|---|
| lab | 16.5 (6.0) |  | 1 | 10.4 (8.2) |  |
| **default** | 17.6 (6.2) | +3.5 | 1.32 | 10.1 (7.6) | 1.54 |
| α = 0.5 | 17.1 (6.1) | +3.5 | 1.36 | 10.1 (7.3) | 1.59 |
| α = 0.7 | 18.3 (6.4) | +3.5 | 1.31 | 9.9 (7.6) | 1.53 |
| β_F = 0.10 | 17.5 (6.2) | +3.3 | 1.33 | 10.3 (7.6) | 1.42 |
| β_F = 0.20 | 17.5 (6.2) | +3.7 | 1.34 | 9.9 (7.7) | 1.62 |
| δ_b = 0.9 | 17.6 (6.2) | +3.8 | 1.39 | 10.0 (7.7) | 1.83 |
| δ_b = 1.5 | 17.8 (6.2) | +3.3 | 1.29 | 10.2 (7.6) | 1.44 |
| vertical mixing 0.1 | 17.6 (6.1) | +4.4 | 0.78 |  |  |
| vertical mixing 0.3 | 17.5 (6.5) | +4.3 | 0.64 | 10.8 (7.9) | 2.08 |
| vertical mixing 1 | 17.7 (6.3) | +4.4 | 0.65 |  |  |
| kinematic onset, B_k = 0.85 | 20.2 (6.9) | +3.1 | 1.35 | 11.5 (7.8) | 1.37 |
| kinematic onset, B_k = 0.70 | 17.3 (5.9) | +2.4 | 1.46 | 9.8 (7.5) | 1.42 |

The breaking point and the surf-zone errors hardly depend on α. A longer
breaking event (β_F = 0.10) or a stronger eddy viscosity (δ_b = 1.5) lowers
the surf-zone errors on both beaches by 4–8%, the opposite changes raise
them by 5–19%: the default sits near a shallow optimum, and no parameter
removes the slow loss of height just after the breaking point (H at 8 m
stays at 12.8–13.4 cm, measured 9.3 cm). A tenth of ν_b through the layer
faces already flattens the undertow (0.78 of the measured strongest
offshore velocity, the closest profiles) but raises the surf-zone errors by
a quarter to a third. The kinematic onset now estimates the crest speed C
from the front face around each column (∂η/∂t = C|∇η| for a wave of
permanent form) instead of √(gD). With B_k = 0.85 it still breaks late
on Ting & Kirby's beach (20.2 cm at 6.9 m): the surface cell of a 10-layer column is half a
layer below the crest, where the velocity is smaller. With B_k = 0.70 the
waves break at the measured place (17.3 cm at 5.9 m, measured 16.5 cm at
6.0 m) and the surf-zone error is the smallest of all runs (+2.4 cm), while
on Hansen & Svendsen's beach the same threshold breaks 0.7 m early (rms
1.42 cm). The kinematic onset with B_k ≈ 0.7–0.8 is a promising
alternative to the default, to be tested on more cases first.

**Stabilised k–ω.** `kOmegaLF` (Wilcox 2006 with the limiter of Larsen &
Fuhrman 2018) on Ting & Kirby's beach, 20 layers, no-slip bottom with wall
functions:

| | largest H (at x) | H at 8 m | H at 11 m | mean error of H, x > 7 m | undertow | (k/gh)^½, x = 7.28 / 9.72 m |
|---|---|---|---|---|---|---|
| lab | 16.5 (6.0 m) | 9.3 | 3.9 | | 1 | 0.038 / 0.065 |
| default (`hybrid`, 10 layers) | 17.6 (6.2 m) | 12.9 | 6.6 | +3.5 | 1.32 | |
| k–ω, 20 layers, no breaking model | 23.9 (7.8 m) | 22.6 | 12.0 | +10.1 | 0.85 | 0.031 / 0.144 |
| … λ₂ = 0 (unstabilised) | 23.4 (7.8 m) | 22.5 | 7.9 | +8.3 | 0.78 | 0.051 / 0.185 |
| HFA + k–ω, 10 layers | 17.2 (6.2 m) | 15.5 | 9.8 | +6.1 | 1.21 | 0.023 / 0.042 |
| NHWAVE, k–ε, 20 layers | 18.0 (6.9 m) | 16.1 | 6.4 | +4.8 | 1.63 | |

Without a breaking model the waves keep steepening 1.8 m past the measured
breaking point (23.9 cm): the non-hydrostatic pressure keeps the front from
steepening, and the closure's eddy viscosity grows only once it is steep.
The turbulent kinetic energy is right at the first two stations, then
grows under the too-high waves; without the stabilisation it is 30–60%
higher everywhere, the over-production Larsen & Fuhrman describe. With the
HFA the waves break at the right place, but the closure adds little
dissipation behind the hydrostatic front (+6.1 cm, as the HFA alone) and
gives half the measured turbulent kinetic energy. The breaking eddy
viscosity therefore stays the dissipation mechanism; the closure helps the
vertical structure (the undertow has the measured strength).

![k-omega](doc/figures/tk_komega.png)

![k-omega TKE](doc/figures/tk_komega_tke.png)

### 6.8 Longshore current on a plane beach (test 4.7)

Visser (1991), experiment 4, is the last test of Ma et al. (2012): regular
waves (H = 7.8 cm, T = 1.02 s, 15.4° from the shore normal at h = 0.35 m)
break on a smooth 1:20 beach and drive a longshore current. Measurements:
Visser's case 4 as tabulated by Kraus & Larson (1991, NMLONG, Table B3).
`validation/longshore.py` writes both models' cases, `plot_longshore.py`
makes the figures; the tutorial `longshoreCurrent` is the NHFOAM run.

Both models are periodic alongshore over one alongshore wavelength,
L_y = 2π/(k sin θ), with 5 uniform layers, log-law friction with k_s = 0.8 mm
(Ma et al.'s tuned value), the Smagorinsky model with Δ = (Δx Δy Δσ D)^(1/3)
and C_s = 0.168 (OpenFOAM's LES library; NHWAVE `IVTURB = 20`), a 5 mm film,
100 s, statistics over the last 5 periods. Ma et al. used 280 × 128 cells;
here both run on the same coarser grid, Δx = 4 cm with 40 (NHFOAM) or 32
(NHWAVE, a power of two for its periodic boundaries) cells alongshore,
about 70 min on one core each. NHFOAM makes stream-function waves in a 1.5 m
relaxation zone; NHWAVE uses its linear wavemaker at the boundary.

| | H at 2.41 m (cm) | H at 1.21 m (cm) | mean level at the shoreline (cm) | largest V (m/s), at (m) | rms error H (cm) | rms error V (m/s) |
|---|---|---|---|---|---|---|
| lab | 8.7 | 2.6 | 1.6 | 0.39, 1.21 | | |
| **NHFOAM, HFA + eddy viscosity** | 7.1 | 5.0 | 1.2 | 0.265, 1.08 | 1.3 | 0.074 |
| … with vertical mixing | 7.1 | 4.8 | 1.2 | 0.258, 1.48 | 1.2 | 0.071 |
| NHFOAM, HFA | 7.7 | 6.4 | 1.1 | 0.186, 0.68 | 1.9 | 0.123 |
| NHWAVE | 6.2 | 4.2 | 0.7 | 0.250, 1.26 | 1.3 | 0.082 |

NHFOAM's waves start breaking 2.85 m from the shoreline, 0.35 m seaward of
Visser's breaker line, at 7.9 cm instead of 8.7 cm, and stay too high inside
the surf zone (as in 6.7); NHWAVE's lose height before breaking on this
grid. Both models put the current at about the measured position but give
two thirds of its strength. With the HFA alone the current is weaker and its
peak sits near the shoreline, as Ma et al. found without turbulent diffusion;
the eddy viscosity mixes the current across the surf zone. The current is
uniform alongshore and still grows by about 2% per 10 s at 100 s. Ma et al.
report the current well predicted on their finer grid, so the resolution is
the likely main cause of the deficit both models share here.

![longshore snapshot](doc/figures/longshore_snapshot.png)

![longshore current](doc/figures/longshore.png)

### 6.9 Solitary waves on a conical island (NTHMP benchmark 6)

![conical island gauges](doc/figures/conical_island_gauges.png)

![conical island run-up](doc/figures/conical_island_runup.png)

Briggs et al. (1995) sent solitary waves of H/d = 0.045, 0.091 and 0.181
(cases A, B, C; d = 0.32 m) against a conical island: toe radius 3.6 m, crest
radius 1.1 m, 1:4 faces. They recorded the water level in front of the island
(gauges 1–4), on its front face (6, 9), on its side (16) and behind it (22),
and the run-up all round. It is benchmark 6 of the NTHMP and one of NHWAVE's
examples (`inundation_benchmarks/Solitary_wave_on_a_conical_island`), and the
first test of wetting and drying in 3D here. `validation/conical_island.py`
writes both models' cases, `plot_conical_island.py` makes the figures.

Both models use the settings of NHWAVE's example: 3 layers, Cd = 0.01, a
5 mm film, NHWAVE with its k–ε model and NHFOAM with the hybrid breaking
model. To keep the cost down they cover half the basin, cut along the line
through the island's centre (a slip wall, so gauges 1 and 2 are the mirror
images of 4 and 3), and start from the exact solitary wave with
η = H/20 at the incident gauges instead of NHWAVE's boundary wavemaker; the
basin ends in a 2 m sponge. Each run is shifted in time so that its crest
meets the measured one at the incident gauges, and each lab record starts
from its mean before the wave. The run-up is the highest water level of the
cells on the edge of the flooded area, in 5° sectors (NHFOAM's new `etaMax`
field, NHWAVE's `hmax`), as NHWAVE's own script for this benchmark does.
NHWAVE's runs are on the 10 cm grid only: on its own 5 cm grid one case
would take about 5 h here, because its time step follows the vertical
Courant number of its thinnest layers and falls to about 0.01 s in the thin
water on the island.

Errors of the highest crest at the gauges, run-up R/d in front of (270°) and
behind (90°) the island, rms error of the run-up over the measured points,
and run time on 2 cores:

| case | run | gauge 6 | gauge 9 | gauge 16 | gauge 22 | R/d front | R/d back | rms R/d | time |
|---|---|---|---|---|---|---|---|---|---|
| A | lab | | | | | 0.100 | 0.070 | | |
| A | NHFOAM, 5 cm | +15% | +19% | +1% | +25% | 0.112 | 0.081 | 0.018 | 76 min |
| A | NHFOAM, 10 cm | +15% | +21% | +3% | +13% | 0.104 | 0.087 | 0.014 | 7 min |
| A | NHWAVE, 10 cm | +12% | +20% | +3% | +18% | 0.107 | 0.089 | 0.016 | 22 min |
| B | lab | | | | | 0.230 | 0.269 | | |
| B | NHFOAM, 5 cm | +8% | +14% | +7% | +15% | 0.238 | 0.215 | 0.024 | 58 min |
| B | NHFOAM, 10 cm | +8% | +16% | +9% | +7% | 0.220 | 0.188 | 0.039 | 5 min |
| B | NHWAVE, 10 cm | +6% | +11% | +8% | +19% | 0.229 | 0.205 | 0.032 | 21 min |
| C | lab | | | | | 0.547 | 0.341 | | |
| C | NHFOAM, 5 cm | +4% | +22% | +8% | +28% | 0.473 | 0.301 | 0.052 | 42 min |
| C | NHFOAM, 10 cm | +3% | +18% | +12% | +13% | 0.422 | 0.285 | 0.070 | 4 min |
| C | NHWAVE, 10 cm | +1% | +14% | +12% | −2% | 0.454 | 0.291 | 0.067 | 27 min |

- **NHFOAM and NHWAVE on the same grid** agree closely: the crests at the
  incident gauges and gauges 6, 9 and 16 within 4% of each other, the
  run-up within 0.01 d in case A and within 0.02 d on average in cases B and
  C. They differ most behind the island, where the two fronts that wrapped
  round it collide: at gauge 22 NHWAVE's crest is 5% and 11% higher than
  NHFOAM's in cases A and B, and 13% lower in case C, where the waves break
  and NHWAVE's crest is the closer to the measured one (NHFOAM's also comes
  0.3 s late); on the flanks of the run-up peak behind the island
  (75°–105°) the run-up differs by up to 0.08 d. Without its breaking model
  NHFOAM gives the same crest at gauge 22 (10.4 cm against 10.3 cm) and the
  same run-up: its breaking model hardly acts in the collision.
- **Against the measurements** both models overshoot on the island's face
  (gauge 9, 11–22%) and behind it in the smaller waves (gauge 22, 7–25% in
  cases A and B), as do the FUNWAVE results that come with NHWAVE's example
  (gauge 9: 17–25%, gauge 22: 47% in case A, 31% in B). The run-up has the
  measured shape: highest in front, lowest at the sides, a peak behind the
  island where the fronts meet. In cases A and C the measured minima at
  45°–135° are deeper than both models give; in case B the models follow
  them but stay below the measured peak behind the island (0.28 d against
  0.19–0.22 d). In case C both stay below the measured front run-up of
  0.55 d (0.42–0.45 d on the 10 cm grid, 0.47 d on 5 cm). After the crests
  the measured troughs are deeper than both models give (case A: −0.9 cm
  against −0.4 cm at the incident gauges, −1.1 cm against −0.6 to −0.7 cm
  at gauge 6). The measured records also sit about 1 mm below the
  still-water level after the incident crest, so part of this probably
  comes from the paddle's wave, which was not an exact solitary wave.
- **The 5 cm grid** brings NHFOAM's run-up closer to the measurements in
  cases B and C (rms 0.039 → 0.024 and 0.070 → 0.052) and changes the gauges
  by a few per cent, except gauge 22, whose crests rise further above the
  measured ones (case A: +13% → +25%, case C: +13% → +28%).
- **Cost:** on the same grid NHFOAM was 3–6 times faster than NHWAVE
  (4–7 min against 21–27 min).

### 6.10 Solitary waves on a composite beach with a vertical wall (NTHMP benchmark 5)

![composite beach gauges](doc/figures/composite_beach_gauges.png)

The Coastal and Hydraulics Laboratory of the US Army Corps of Engineers
built a model of Revere Beach in a flume: 0.218 m of water from the
wavemaker to 15.04 m, then slopes of 1:53, 1:150 and 1:13 up to a vertical
wall at 23.23 m that stands in 4.7 cm of water (benchmark problem 3 of the
1995 long-wave run-up workshop, Yeh et al. 1996; NTHMP benchmark 5; one of
the tests of NHWAVE's tsunami benchmark report, Tehranirad et al. 2012).
Solitary waves of target H/d = 0.05, 0.30 and 0.70 (cases A, B and C;
0.038, 0.26 and 0.68 at gauge 4) shoal over the slopes, reflect from the
wall (B and C break first) and run back; gauges 4–10 recorded them, and the
highest run-up on the wall was measured. The benchmark gives the paddle
trajectories and recommends driving the models with the record of the
incident gauge 4, which is what the time-series input is for.
`validation/composite_beach.py` writes the cases from the files of the
NTHMP benchmark collection (`rjleveque/nthmp-benchmark-problems`),
`plot_composite_beach.py` makes the figure.

Both models use 3 layers, log-law friction with ks = 0.1 mm (NHWAVE's Zob
in its examples of the inundation benchmarks) and a 5 mm film; NHFOAM runs
its hybrid breaking model. NHFOAM makes the wave in three ways on a 1 cm
grid (the grid of NHWAVE's report):

- **gauge 4 record**: the domain starts at gauge 4, where the direct pulse
  (to 275 s) drives `nhWaveVelocity` with the benchmark's velocity relation
  and the active absorption;
- **paddle record**: the whole flume from the middle of the paddle stroke,
  driven by the paddle trajectory, without absorption;
- **solitary wave**: the whole flume, starting from the exact solitary wave
  of the height measured at gauge 4, with its crest timed to the measured
  one there.

The last is also NHWAVE's input. On the 1 cm grid NHWAVE grows short-wave
noise in this flume (wiggles of ±1.5 mm on the 8 mm crest of case A, crests
3–8% high, with or without its k–ε model, in a flat tank as well), so the
two models are compared on a 2 cm grid, where NHWAVE carries the solitary
wave cleanly. NHWAVE's k–ε model, which is on in its inundation examples,
damps the steep waves of cases B and C already on the flat bed (in a flat
tank a wave of H/d = 0.26 keeps 0.87 H after 3.5 m with it and 1.02 H
without it), so NHWAVE runs without it and, for reference, with it. The lab
records start from their mean over the first 2 s, and no run is shifted in
time.

Crests against the measured ones (model/lab − 1): the incident crest at
gauges 4, 5, 7 and 8 (at gauge 4 of the record run, the boundary column
against the record), the highest crest at gauges 9 and 10, where incident
and reflected waves overlap, the reflected crest at gauge 5; the rms
difference over gauges 5–10 from the arrival of the wave; the highest water
level at the wall:

| case | run | g4 | g5 | g7 | g8 | g9 | g10 | g5 refl. | rms | wall R |
|---|---|---|---|---|---|---|---|---|---|---|
| A | lab | | | | | | | | | 2.74 cm |
| A | NHFOAM, gauge 4 record | 0% | −5% | −5% | +3% | −4% | −10% | +10% | 0.08 cm | 2.30 cm |
| A | NHFOAM, paddle record | +27% | +16% | +15% | +25% | +25% | +19% | +40% | 0.19 cm | 2.76 cm |
| A | NHFOAM, solitary wave, 2 cm | 0% | −9% | −9% | −2% | −1% | −2% | +8% | 0.11 cm | 2.13 cm |
| A | NHWAVE, solitary wave, 2 cm | +1% | −8% | −9% | −1% | +1% | −1% | +14% | 0.11 cm | 2.16 cm |
| A | NHWAVE with k–ε, 2 cm | +1% | −8% | −9% | −1% | +3% | −1% | +13% | 0.11 cm | 2.19 cm |
| B | lab | | | | | | (clipped) | | | 45.7 cm |
| B | NHFOAM, gauge 4 record | −1% | +10% | −7% | −1% | +7% | | +16% | 0.63 cm | 17.4 cm |
| B | NHFOAM, paddle record | +15% | +22% | +7% | +15% | +26% | | +27% | 1.12 cm | 18.6 cm |
| B | NHFOAM, solitary wave, 2 cm | −1% | +5% | −9% | −3% | +5% | | +19% | 0.75 cm | 18.8 cm |
| B | NHWAVE, solitary wave, 2 cm | +5% | +11% | −8% | −5% | +5% | | +25% | 0.90 cm | 19.6 cm |
| B | NHWAVE with k–ε, 2 cm | −21% | −15% | −26% | −23% | −2% | | −7% | 0.27 cm | 17.5 cm |
| C | lab | | | | | | | | | 27.4 cm |
| C | NHFOAM, gauge 4 record | −14% | +12% | −18% | +46% | +30% | −12% | +27% | 1.34 cm | 23.8 cm |
| C | NHFOAM, paddle record | +7% | +15% | −18% | +46% | +28% | −12% | +29% | 1.90 cm | 23.5 cm |
| C | NHFOAM, solitary wave, 2 cm | −7% | 0% | −17% | +39% | +29% | −16% | +20% | 1.08 cm | 23.6 cm |
| C | NHWAVE, solitary wave, 2 cm | −20% | +1% | −14% | +75% | +34% | −11% | +13% | 1.17 cm | 28.4 cm |
| C | NHWAVE with k–ε, 2 cm | −21% | −15% | −15% | +71% | +21% | −17% | −5% | 0.92 cm | 24.7 cm |

- **The record of gauge 4** carries the measured pulse, which is not a
  solitary wave: in case A it is 20% narrower at half height than the
  solitary wave of its height (1.25 s against 1.55 s). With it the
  incident crests at gauges 5–8 are within 5% of the measured ones in case
  A and within 10% in case B, they arrive within 0.13 s, and the rms
  difference is the smallest of NHFOAM's three inputs (0.08 and 0.63 cm).
  The
  benchmark's velocity and the celerity √(g(d + H)) give the same crests
  within 2% in these two cases.
- **Case C** (H/d = 0.68) is at the limit of the input: the boundary column
  falls 14% short of the recorded crest (22% with √(g(d + H))), as in the
  flat tank at H/h = 0.6 (5.7), and the absorption makes up the volume, so
  the crest at gauge 5 is 12% above the measured one. Further on the run is
  governed by breaking, in both models: the measured wave peaks at gauge 7
  (19.4 m) and plunges before gauge 8, while the models' waves are 14–18%
  lower at gauge 7 (NHFOAM breaks at 16.8–18.4 m) and 39–75% higher at
  gauge 8: the broken waves keep too much height, as on the spilling-breaker
  beaches (6.7).
- **The paddle record** makes waves 27%, 15% and 7% higher than measured at
  gauge 4 (cases A, B, C), which arrive 0.2–0.6 s early. In the flat tank
  the paddle input reproduces the wave of a piston that follows its record
  to 0.4% up to H/h = 0.3 (5.7), so the laboratory paddle displaced less
  water than its record implies (leakage
  past the paddle or the calibration of its feedback signal; the measured
  heights fell short of the target ones). This is why the benchmark
  recommends the record of gauge 4.
- **NHFOAM and NHWAVE** with the same input on the same grid: in case A the
  crests agree within 2% at every gauge, the reflected crest at gauge 5 is
  14% high in NHWAVE and 8% in NHFOAM, and the run-up on the wall differs
  by 0.03 cm. In case B NHWAVE's crests are within 6% of NHFOAM's. In case
  C the near-limit wave loses height on the flat bed before gauge 4 in both
  models, 20% in NHWAVE and 7% in NHFOAM (which does not break there);
  after that both follow the same pattern, and NHWAVE's run-up on the wall
  is the closer one (28.4 cm against 23.6 cm, lab 27.4 cm). With its k–ε
  model NHWAVE's incident crests are already 21% low at gauge 4 in cases B
  and C, and 15–26% low at gauges 5 and 7; its small rms in case B comes
  from its slower wave, which meets the measured arrival times, not from
  the crests.
- **The run-up on the wall** is 16% low in case A (2.30 against 2.74 cm)
  and 13% low in case C (23.8 against 27.4 cm). In case B the measured
  45.7 cm (2.1 d) is a jet thrown up the wall by the wave breaking against
  it, which a σ-mesh, with one free surface per column, cannot represent;
  both models give 17–20 cm.
- **Timing of the reflection.** Both models send the reflected crest back
  to gauges 4–7 early: by up to 0.5 s in case A, 0.2–0.5 s in B and
  0.4–0.8 s in C. As the two models agree, the difference probably lies in the lab
  (the position of the wall, or the time the water takes to climb it and
  fall back).
- **The measurements.** The crest changes by +11%, −6% and −7% from gauge 4
  to gauge 5 on the flat bed (cases A, B, C), which a wave of permanent
  form does not do: the gauges agree to about 10%, and their records come
  in steps of 0.3 mm (0.001 ft), 4% of the crest in case A. Gauge 10
  saturated at 5.3 cm in case B (its record is flat for 0.2 s on both
  crests), so its crest is left out.
- **The grids and the cost.** NHFOAM's solitary runs on 1 and 2 cm agree
  within 3% at every gauge. On one core NHFOAM took 2–3 min on the 2 cm
  grid and NHWAVE 7–21 min (each run sharing the machine with another), and
  NHFOAM 4 min (record runs) to 15 min (whole flume) on the 1 cm grid.

### 6.11 Tsunami run-up onto a complex 3D beach: the Monai valley (NTHMP benchmark 7)

![Monai valley gauges](doc/figures/monai_valley_gauges.png)

![Monai valley run-up](doc/figures/monai_valley_runup.png)

![Monai valley shorelines](doc/figures/monai_valley_frames.png)

The 1993 Hokkaido Nansei-Oki tsunami ran up 31.7 m at the head of a narrow
valley near Monai, on Okushiri Island. The Central Research Institute for
Electric Power Industry (CRIEPI) rebuilt the coast at 1:400 in a 205 m long,
3.5 m wide tank (Matsuyama & Tanaka 2001). The experiment was benchmark 2 of
the 2004 workshop on long-wave run-up models (Liu et al. 2008); it is
benchmark 7 of the NTHMP and one of NHWAVE's examples
(`inundation_benchmarks/Runup_onto_a_complex_3-D_beach_Monai_Valley`). The
benchmark covers 5.488 × 3.402 m with the bed on a 1.4 cm grid: 13.5 cm of
water at x = 0, a small island in front of the valley, land up to 12.5 cm
above the still water, and walls on the other three sides. The incident
wave is given at x = 0 for 22.5 s, a depression of 2.9 mm followed by a
crest of 16.1 mm (H/d = 0.12). Gauges 5, 7 and 9 recorded the water level
at x = 4.521 m, where the bed file has only 1.2, 0.3 and 0.6 cm of water.
In six repeats the wave ran up 8.0–10.0 cm (mean 9.0 cm) at the head of the
valley, which narrows to 4–6 cm there, and 5.25–6.75 and 5.25–5.75 cm at two
points on its north side. `validation/monai_valley.py` writes both models'
cases from the NTHMP files, `plot_monai_valley.py` makes the figures.

**Set-up.** NHFOAM covers the benchmark domain and takes the incident wave
at x = 0 as a time series (`theory timeSeries`, 5.7) with the active
absorption, so the boundary lets the reflected waves out, also after
22.5 s, when the record (tapered to zero over its last 0.5 s) ends; the
velocity is depth-uniform, u = cη/(d + η) with c = √(g(d + η)). NHWAVE runs
its example: the domain extended 1.4 m offshore, its internal wavemaker
between x = −0.14 and 0 m driven by a Fourier fit of the record (399
components), a 1 m sponge behind it and its k–ε model. Both use 4 layers,
log-law friction with ks = 0.1 mm (NHWAVE's Zob) and NHWAVE's 2 mm film;
NHFOAM runs its hybrid breaking model. NHFOAM runs on the benchmark grid
(1.4 cm, 392 × 243 columns) and on the grid coarsened twice (2.8 × 2.79 cm,
196 × 122 columns). On the benchmark grid NHWAVE takes about 10 s per time
step on 2 cores, about 16 h for the 25 s, so it runs on the coarse grid,
with the bed interpolated from the benchmark nodes and the cell depths the
means of the four corners, as NHWAVE's own depth file has them on the fine
grid. On the coarse grid each model also runs without its breaking
treatment (NHFOAM without the breaking model, NHWAVE without k–ε). No run
is shifted in time, and the lab gauges are shown as given (they read +2 to
+5 mm before the wave arrives). The run-up is the highest ground that a
model floods (the highest bed of the columns ever wet), which is how it was
measured: the ground at the three lab points is 8.9, 6.2 and 5.5 cm high,
their mean run-ups. The shorelines at the times of the video frames of the
experiment come from NHFOAM's new `surfaceSnapshots` (the free surface of
every column at listed times, without writing the full fields) and
NHWAVE's surface output every 0.1 s; the photographs themselves were not
compared.

Gauges over 13–23 s: highest crest against the measured one, arrival of the
bore (η rising through 0.5 cm) against the measured arrival, and the rms
difference:

| run | crest g5 | crest g7 | crest g9 | bore g5 | bore g7 | bore g9 | rms g5 / g7 / g9 |
|---|---|---|---|---|---|---|---|
| lab | 3.70 cm | 3.92 cm | 4.54 cm | 14.59 s | 14.81 s | 14.95 s | |
| NHFOAM, 1.4 cm | +21% | +24% | +29% | +0.39 s | +0.11 s | +0.03 s | 0.58 / 0.52 / 0.58 cm |
| NHFOAM, 2.8 cm | +16% | +13% | +18% | +0.36 s | +0.12 s | +0.03 s | 0.57 / 0.53 / 0.59 cm |
| NHWAVE, 2.8 cm | −3% | −1% | −5% | +0.34 s | +0.40 s | +0.30 s | 0.62 / 0.53 / 0.58 cm |
| NHFOAM, 2.8 cm, no breaking model | +27% | +14% | +20% | +0.36 s | +0.11 s | +0.03 s | 0.58 / 0.53 / 0.60 cm |
| NHWAVE, 2.8 cm, no k–ε | −1% | +2% | −3% | +0.32 s | +0.38 s | +0.28 s | 0.62 / 0.52 / 0.60 cm |

Run-up (cm; lab: the six repeats), the highest flooded
ground in the valley (1.75 < y < 2.05 m), the flooded land and the run time
on 2 cores:

| run | head of the valley (5.158, 1.880) | (5.030, 2.206) | (4.998, 2.320) | highest in the valley | flooded land | time |
|---|---|---|---|---|---|---|
| lab, range | 8.0–10.0 | 5.25–6.75 | 5.25–5.75 | | | |
| lab, mean | 9.0 | 6.0 | 5.6 | | | |
| NHFOAM, 1.4 cm | 7.4 | 5.4 | 4.4 | 7.5 | 0.65 m² | 6.2 h |
| NHFOAM, 2.8 cm | 6.6 | 4.3 | 4.3 | 6.9 | 0.64 m² | 35 min |
| NHWAVE, 2.8 cm | 6.6 | 4.3 | 4.3 | 6.6 | 0.63 m² | 2.0 h |
| NHFOAM, 2.8 cm, no breaking model | 6.6 | 4.3 | 4.3 | 6.9 | 0.64 m² | 35 min |
| NHWAVE, 2.8 cm, no k–ε | 6.6 | 4.3 | 4.3 | 6.6 | 0.64 m² | 1.7 h |

- **The incident wave.** NHFOAM's first column follows the record to
  0.2 mm rms over the first 12 s, before the waves reflected from the island
  and the coast come back, on both grids. NHWAVE's wavemaker keeps time
  with the record too (lag 0.001 s), with a deeper depression (3.5 against
  2.9 mm) and a 2% lower crest (0.6 mm rms). After 12 s both boundaries let
  the same reflected waves out.
- **Gauges.** The depression dries all three gauge columns in both models
  (the flat parts at 12–15 s), while the lab gauges stay wet: gauge 7 reads
  0.6 cm below the still water at 14 s, where the bed file has the bed at
  −0.27 cm, so the gauges stood in deeper water than the file has at their
  positions. The bore then floods the dried bed. NHFOAM's arrives 0.03–0.39 s
  after the measured one on both grids, NHWAVE's 0.30–0.40 s, about the
  0.4 s by which NHWAVE's example shifts its results. Behind the bore both
  models follow the measured records, with rms differences of 0.5–0.6 cm.
  NHFOAM's short crests at 17–17.6 s are 13–18% higher than the measured
  ones on the coarse grid and 21–29% on the benchmark grid; NHWAVE's
  smoother crests are 1–5% lower.
- **Run-up.** On the coarse grid the two models flood almost the same
  columns (0.64 and 0.63 m² of land; NHFOAM floods every column that NHWAVE
  floods) and run up 6.6 cm at the head of the valley (27% below the
  measured mean) and 4.3 cm at the two points to the north (23–29% low):
  the head of the valley is only one or two coarse cells wide. On the
  benchmark grid NHFOAM runs up 7.4 cm at the head (17% low, below the
  lowest of the six repeats), 5.4 cm at the first point to the north
  (within the measured 5.25–6.75 cm) and 4.4 cm at the second (21% low).
  The shorelines of the two grids agree at the frame times; NHWAVE's lags
  behind NHFOAM's while the water climbs the valley (by 0.27 m at 15.3 s
  and 0.17 m at 15.8 s) and has caught up by 16.8 s.
- **The breaking closures.** Without its breaking model NHFOAM's crest at
  gauge 5 is 9% higher (4.70 against 4.31 cm), and the bore, the rms
  differences and the run-up do not change. Without k–ε NHWAVE's crests
  are 1–3% higher and its bore arrives 0.02 s earlier, with the same
  run-up. Neither closure explains the differences between the models:
  with or without them NHWAVE's bore reaches gauges 7 and 9 0.3 s after
  NHFOAM's, and NHFOAM's short crests stay 11–29% above NHWAVE's. The
  difference lies in how the bore runs over the dried bed: NHWAVE's
  shoreline also lags behind NHFOAM's while the water climbs the valley.
- **Cost.** On the coarse grid NHFOAM took 35 min and NHWAVE 2.0 h on 2
  cores (1.7 h without k–ε); NHFOAM took 6.2 h on the benchmark grid.

### 6.12 The Monai valley on a mesh refined around the valley

![Monai valley, refined mesh](doc/figures/monai_valley_refined.png)

On the uniform grids of 6.11 the run-up at the head of the valley stays 17%
(1.4 cm) to 27% (2.8 cm) below the measured mean: the valley narrows to
4–6 cm there, and a uniform grid pays for the resolution of the valley over
the whole basin. NHWAVE has no other choice, NHFOAM takes any mesh that is
made of columns. `validation/monai_refined.py` meshes the basin with gmsh
quadrilaterals whose size follows the depth, lc = 5.6 cm √(h/d) down to
2.8 cm in the shallow water and on the land that the wave can reach, with
smaller cells in a box of 0.45 × 0.7 m around the valley and the three lab
points (and, as an option, on the shelf in front of it, 1.3 × 1.5 m, which
holds the gauges), and extrudes them into 4 layers.
`plot_monai_refined.py` makes the figure. Everything else is the set-up of
6.11. The time step follows the Courant number (`adjustTimeStep`,
maxCo = 1) below 8 ms, the step of the uniform 2.8 cm grid, so the small
cells cost time steps only while water moves through them (smallest step
2–4 ms, 3150–3530 steps in all). The bed is still the bilinear
interpolation of the 1.4 cm benchmark data: cells below 1.4 cm add numerical
resolution and no detail of the bed. Run-up as in 6.11 (the highest flooded
ground in a 1.4 cm wide strip through each lab point), in cm:

| mesh | columns | time steps | head of the valley | N1 (5.030, 2.206) | N2 (4.998, 2.320) | highest in the valley | time, 2 cores |
|---|---|---|---|---|---|---|---|
| lab, range | | | 8.0–10.0 | 5.25–6.75 | 5.25–5.75 | | |
| lab, mean | | | 9.0 | 6.0 | 5.6 | | |
| uniform 2.8 cm (6.11) | 23 912 | 3125 | 6.6 | 4.3 | 4.3 | 6.9 | 35 min |
| uniform 1.4 cm (6.11) | 95 256 | 6250 | 7.4 | 5.4 | 4.4 | 7.5 | 6.2 h |
| refined: valley 1.4 cm | 16 883 | 3150 | 7.0 | 4.7 | 4.3 | 7.4 | 16 min |
| refined: shelf and valley 1.4 cm | 22 962 | 3163 | 7.1 | 5.8 | 4.7 | 7.8 | 22 min |
| refined: valley 0.7 cm | 22 455 | 3264 | 8.1 | 5.7 | 4.9 | 8.3 | 22 min |
| refined: shelf 1.4 cm, valley 0.7 cm | 28 279 | 3282 | 8.1 | 5.6 | 5.1 | 8.2 | 28 min |
| refined: valley 0.7 cm, head 0.35 cm | 24 897 | 3528 | 8.5 | 5.8 | 5.1 | 8.5 | 27 min |
| refined: valley 0.7 cm, triangles | 52 929 | 3891 | 8.3 | 5.6 | 5.3 | 8.3 | 64 min |

- **Resolution of the valley decides the run-up.** With 0.7 cm cells in the
  valley the run-up at the head is 8.1 cm, inside the measured 8.0–10.0 cm,
  and 5.7 cm at N1 (measured 5.25–6.75 cm); N2 stays 12% below the measured
  mean (4.9 cm; lowest repeat 5.25 cm). That mesh has fewer columns than the
  uniform 2.8 cm grid and ran in 22 min, against 6.2 h for the uniform
  1.4 cm grid, which gives 7.4 cm: a quarter of the columns and, with the
  adaptive step that the uniform runs did not use, half the time steps.
- **Same resolution, same answer.** With 1.4 cm on the shelf and in the
  valley the refined mesh gives the run-up of the uniform 1.4 cm grid
  within 0.3 cm at the three points (7.1 / 5.8 / 4.7 against 7.4 / 5.4 /
  4.4 cm) and its crests at the gauges (+21 / +17 / +25% against +21 / +24 /
  +29%), with a quarter of the columns. Meshes of the same nominal
  resolution differ by 0.1–0.3 cm at a point: the run-up is read from the
  bed height of single columns.
- **The shelf matters for the gauges, not for the head of the valley.**
  With 0.7 cm in the valley, the shelf at 1.4 cm instead of 2.8 cm leaves
  the run-up at the head at 8.1 cm. The gauges follow the resolution of the
  shelf: on every refined mesh the bore arrives within 0.04 s of the uniform
  grid of the same shelf resolution, and the rms differences (0.50–0.60 cm)
  do not change.
- **Not yet converged at the head.** With 0.35 cm cells at the head of the
  valley (0.32 × 0.22 m) the run-up there rises again, to 8.5 cm (lab mean
  9.0 cm); from 2.8 to 0.35 cm it goes 6.6, 7.0–7.4, 8.1, 8.5 cm.
- **Triangles give the same run-up at three times the cost.** The 0.7 cm
  mesh in triangles (edges of the same length, so 2.4 times the columns)
  runs up 8.3 / 5.6 / 5.3 cm, within 0.4 cm of the quadrilaterals'
  8.1 / 5.7 / 4.9 cm, with the same gauges, in 64 min. The
  8% lower run-up of the triangulated strip of 5.8 does not show here.
- **The film is not the limit.** On the uniform 2.8 cm grid, films of 2, 1
  and 0.5 mm give the same run-up at all three points and crests within 5%
  of each other; with the thinner films the bore
  reaches gauge 5 0.15 s earlier (0.21 s after the measured one instead of
  0.36 s) and gauge 9 0.07–0.11 s later.

### 6.13 The cases of SWASH: its tutorials and its laboratory comparisons

SWASH (Zijlema et al. 2011) is the other open non-hydrostatic model with
the pressure on the layer interfaces. Its documentation has four tutorials
(irregular waves on a plane beach; no measurements), and its papers compare
it with laboratory experiments, most of which NHFOAM has already run with
the set-ups of NHWAVE. This section runs NHFOAM the way SWASH is run (one or
two layers, its friction and breaking settings) against the same
measurements. SWASH itself was not run: everything said about it comes from
its papers, its manual and its source.

| SWASH case | experiment | SWASH's set-up | NHFOAM |
|---|---|---|---|
| run-up on a conical island (Zijlema et al. 2011, 5.6) | Briggs et al. (1995) | 5 cm, depth-averaged, no friction | 6.9 (3 layers, C_d = 0.01); here cases A, B and C with 1 layer, no friction |
| N-wave run-up on a complex beach (5.7) | Matsuyama & Tanaka (2001) | 1.25 cm, depth-averaged, Manning n = 0.012 | 6.11, 6.12 (4 layers, k_s = 0.1 mm); here 1 layer, n = 0.012 |
| regular breaking waves (Smit et al. 2013) | Ting & Kirby (1994) | 2.5 cm; 2–5 layers with the hydrostatic front approximation (α = 0.6, β = 0.3), 20 layers without | 6.6, 6.7 (10 layers); here 2, 3 and 5 layers |
| waves over a submerged bar (examples) | Beji & Battjes (1993), Luth et al. (1994) | | 6.3, 5.7 (3 and 10 layers); here 1 and 2 layers |
| Berkhoff shoal (examples) | Berkhoff et al. (1982) | | 6.4 (3 layers), no new run |
| parabolic basin (5.4) | Thacker (1981), exact | | 6.6, no new run |
| irregular waves on a bar-trough beach (5.8) | Battjes & Janssen (1978), runs 13 and 15 | 5 cm, depth-averaged, no friction, mixing length 0.15 and 0.20 m | 6.14, with the measurements read from the figures of the paper |
| irregular waves on a barred beach (5.9) | Boers (1996), case 1B | 2 cm, depth-averaged, mixing length 0.13 m | 6.14 |
| rip channels (5.11) | Haller et al. (2002), test B | 5 cm, 1 layer, 1638 s, Manning 0.017, mixing length 3 cm | 6.16, on columns of 5 × 20 cm for 1000 s; measurements and bed read from the figures |
| a shallow foreshore (5.10) | Van Gent & Doorn (2000), tests 1.04 and 2.51 | 1 m, 2 layers, 60 min, mixing length 4 and 3 m | 6.15, with the wave heights from the spectra in the figures of the paper |
| tutorials 1–3: JONSWAP waves on a 1:83 beach | none | 1 m, 1 or 2 layers, Manning n = 0.02 | here, against linear shoaling |
| tutorial 4: oblique short-crested waves, longshore current | none | 1 × 4 m, 1 layer, Manning n = 0.02, Smagorinsky | here, against linear refraction and the return of the wave mass flux |

`validation/swash_tutorials.py` writes the tutorial cases (and SWASH's input
files next to them), `plot_swash_tutorials.py` and `plot_swash_oblique.py`
their figures; the other runs use the scripts of the sections named in the
table with fewer layers.

![SWASH tutorials](doc/figures/swash_tutorials.png)

**Tutorials 1–3.** JONSWAP waves (H_s = 0.5 m) on a beach that rises from
10 m below to 2 m above the still water over 1 km, Δx = 1 m, Δt = 0.05 s,
Manning n = 0.02, the hydrostatic front approximation with SWASH's α and β,
a 1 cm film; the boundary wavemaker with active absorption makes the
spectrum from 300 components (linear: without the bound waves that SWASH
adds). The runs take 3–4 min on one core.

- **T_p = 10 s, one layer (tutorials 1–2, kd = 0.68 offshore).** H_s stays
  2.0–2.6% below linear shoaling from the wavemaker to 4 m depth (2.9% at
  2.8 m), rises to 0.65 m at 1.4 m depth and falls from there; the mean
  level drops by 0.5 cm before the surf zone and stands 10 cm above the
  still water at the still-water shoreline.
- **The 2% of tutorial 1 and the 3.7% at the wavemaker of tutorial 3 come
  from the wavemaker.** It takes the velocity of each component at the
  face centre, and with one layer that is the velocity at mid-depth,
  cosh(kh/2)/sinh(kh) instead of the depth average 1/(kh): 1.9% less at
  kh = 0.68, and 3% less for two layers at kh = 1.7. With the profile
  integrated over each face (`layerAverage yes`, added for these runs)
  H_s is 0.6–1.2% below linear shoaling in tutorial 1 (largest H_s 0.66 m)
  and 0.9% below it at the wavemaker of tutorial 3. The figure and the
  other numbers of this section are without it.
- **T_p = 5 s, two layers (tutorial 3, kd = 1.7).** H_s is 3.7% below
  linear shoaling at the wavemaker, 9.7% after 100 m and 13% after 300 m
  (eight peak wavelengths); after that it follows the shoaling curve,
  13–14% below it (with `layerAverage`: 0.9%, 7.9% and 11.6%, so the loss
  on the way is the same). The loss is the one of 5.7 (irregular waves, 3–5% of H_m0 over
  eight wavelengths in the flume), now with three things known about it.
  It is not the grid: with Δx and Δt halved H_s changes by about 1%
  between the wavemaker and 500 m. It is not the short components: the
  peak band (0.5–1.5 f_p) loses 9% in 300 m (0.455 to 0.416 m), and 8%
  with the spectrum cut at 1.5 f_p (0.489 to 0.451 m). It depends on
  the layers: with five layers the peak band loses 6% (0.465 to 0.439 m)
  and H_s ends 7–9% below linear shoaling. Linear shoaling itself takes 2%
  off in those 300 m. The cause is the TVD limiter with two layers, and to a
  smaller part the time scheme (6.18). With the blended convection scheme
  the peak band loses 5.4% in those 300 m (0.455 to 0.431 m) and 4.5% with
  half the time step, and H_s ends 9.5% and 8% below linear shoaling
  instead of 14%.
- **Breaking.** The front criterion ∂η/∂t > 0.6 √(gD) is never met in
  these runs (Δx = 1 m for waves of 0.5 m): the waves lose their
  height in the last 120 m through the TVD convection scheme and the
  friction, not through the breaking model. Whether SWASH's criterion acts
  on this grid would take a SWASH run to tell.

**Tutorial 4: short-crested waves at an angle, undertow and longshore
current.** A beach 1000 m long and 200 m wide, periodic alongshore, with
the bed rising from 23 m below to 2 m above the still water (1:40,
shoreline at x = 920 m); Δx = 1 m, Δy = 4 m, one layer, Δt = 0.05 s for
30 min, Manning n = 0.02, the Smagorinsky model, and the front
approximation with SWASH's α, β and persistence (`persistence crest`).
The waves are JONSWAP with H_s = 2 m and T_p = 10 s, coming in at 15° with
a directional spreading of 12°. `swash_tutorials.nhfoam_oblique` writes
the case, with the 300 wave components made the way SWASH's source makes
them: one frequency every 1/1200 Hz from 0.5 to 3 f_p, each with one
direction drawn from cos^m (m = 21 for 12°), and each direction then
moved so that the alongshore wave number fits the periodic width.
That last step changes the sea state of this tutorial more than its
input suggests: at the peak period the waves are 135 m long, so only 0°
and ±42° fit into 200 m. After the fit 48% of the energy travels
shore-normal, the mean direction is 16.2° (14.9° before), the spreading
19° and the radiation stress S_xy/ρ 0.347 m³/s² (0.388 before). The run
takes 4.0 h on two cores (50 000 columns, 36 000 steps); statistics are
over the last 20 min, one cycle of the wave components.

![SWASH tutorial 4](doc/figures/swash_oblique.png)

- **Wave height.** H_s is the same on the two gauge lines (within 0.3%
  down to 1.5 m depth), as it should be with one direction per frequency.
  It is 4.9% below the target at the wavemaker and 7.8% below linear
  refraction and shoaling of the components from 200 to 600 m; about four
  of these points are the wavemaker's midpoint rule (in a 2DV run of this
  profile `layerAverage` raises H_s at the wavemaker from −9.5% to −5.2%),
  the rest is the loss of irregular waves of tutorial 3. H_s reaches
  2.05 m at 4 m depth and falls from there; the band below 0.5 f_p grows
  from 0.07 m offshore to 0.45–0.5 m at the shoreline.
- **Mean level.** The set-down is 2.0 cm at x = 791 m (3.2 m depth), the
  set-up 18 cm at the still-water shoreline; the gauges and the alongshore
  mean of `etaMean` agree.
- **Undertow.** Seaward of the surf zone the mean cross-shore velocity is
  the return of the mass flux of the waves, −Σ a² c cos θ /(2h²) for linear
  waves with the model's wave heights, within 6% (−0.006 m/s at 20 m depth,
  −0.055 m/s at 5.5 m). In the surf zone it is −0.13 to −0.19 m/s, and
  −0.26 m/s in the last 10 m before the shoreline.
- **Longshore current.** 0.43 m/s at x = 855 m (1.6 m depth), above half
  that value from x = 804 to 897 m, and uniform alongshore (standard
  deviation 0.004 m/s at the maximum). Seaward of 8 m depth the mean
  alongshore velocity is 1–2 mm/s. The current is not yet steady on its
  seaward side: over the last 200 s it is 0.46 m/s at x = 846 m, and
  0.28 m/s instead of 0.19 m/s at x = 800 m.
- **What limits these numbers.** There are no measurements, and SWASH was
  not run. The waves in the surf zone are too high: H_s/(h + set-up) is
  0.87, 0.96 and 1.06 at 2, 1.5 and 1 m depth (0.84, 0.91 and 0.96 for
  the band above 0.5 f_p), where measured surf zones saturate near 0.6
  (H_rms/h = 0.42, Thornton & Guza 1982). This is the surf zone of Ting &
  Kirby's test below again, so the waves give their momentum to the
  current closer to the shore than they should. 2DV runs of the same
  profile and waves (10 min; band above 0.5 f_p at 2, 1.5 and 1 m depth)
  give 0.91, 1.02 and 1.12 with NHFOAM's default persistence, 0.89, 0.99
  and 1.07 with SWASH's, 0.70, 0.78 and 0.85 with α = 0.3 and β = 0.15,
  and 0.34, 0.40 and 0.50 with every column hydrostatic (where the waves
  already break in deep water and H_s is 1.3 m at 8 m depth). On average
  202 of the 50 000 columns are breaking. The alongshore momentum balance
  (bottom friction against S_xy) was not checked: the run stores the means
  of U and η only.

**Ting & Kirby's spilling breakers with 2–5 layers** (the set-up of 6.6;
Smit et al. 2013 use Δx = 2.5 cm and 2–5 layers with the hydrostatic front
approximation, α = 0.6 and β = 0.3, and report the edge of the surf zone,
the largest wave height and the decay in the surf zone well reproduced):

![Ting and Kirby with few layers](doc/figures/swash_tk_layers.png)

| layers | largest H at | H, rms error before x = 6 m | H, mean error after x = 7 m | mean level, rms error |
|---|---|---|---|---|
| lab | 16.5 cm at 5.99 m (breaking at 6.4 m) | | | |
| 2 | 16.9 cm at 7.80 m | 0.61 cm | +6.7 cm | 0.73 cm |
| 3 | 17.0 cm at 7.30 m | 0.55 cm | +6.3 cm | 0.70 cm |
| 3, `persistence crest` | 16.8 cm at 7.30 m | 0.53 cm | +5.7 cm | 0.68 cm |
| 3, hydrostatic after the first front | 17.0 cm at 7.30 m | 0.62 cm | +4.8 cm | 0.65 cm |
| 5 | 17.0 cm at 7.10 m | 0.52 cm | +5.9 cm | 0.70 cm |
| 10 (6.7) | 17.3 cm at 6.40 m | 0.54 cm | +6.1 cm | 0.71 cm |

Up to breaking two layers are enough (0.6 cm rms). The breaking point moves
shoreward as the layers get fewer (1.4 m late with two), and in the surf
zone the waves are 6–7 cm too high with any number of layers: with the
front approximation alone NHFOAM does not reproduce what Smit et al. report
for SWASH at the same resolution. One difference in the criterion came out
of SWASH's source: there a breaking point stays hydrostatic until the
crest has passed (∂η/∂t > 0), and β only lets neighbours join, while
NHFOAM by default releases a column as soon as ∂η/∂t falls below β√(gD).
With SWASH's rule (`persistence crest`, added for this comparison) there is
one more hydrostatic column in seven and the surf-zone heights come down
by 0.7 cm, a tenth of the error. How much of the wave is hydrostatic is
not the whole answer either: with a threshold that falls below zero
(`betaFinal -0.3`), so that the columns stay hydrostatic after the first
front has passed (73 columns on average instead of 7), the heights are
still 4.8 cm too high. The breaking eddy viscosity of 6.7 nearly halves
the error. Section 6.14 takes this up with the flume tests of SWASH's
paper and ends with a breaking set that brings the error down to
0.4–0.9 cm.

**The submerged bar with one and two layers** (the set-ups of 6.3 and 5.7;
rms difference of the surface over the last periods and mean error of the
wave height at the ten gauges):

| layers | case A (T = 2.02 s): rms, height | case C (T = 1.01 s): rms, height |
|---|---|---|
| 1 | 0.80 cm, 17% | 2.0 cm, 12% |
| 2 | 0.38 cm, 5.0% | 1.3 cm, 8.2% |
| 3 | 0.31 cm, 4.9% | |
| 10 | 0.17 cm, 5.1% | 1.4 cm, 7.5% |

Two layers give the wave heights of ten (5% in case A, 8% in case C) and
twice the rms difference in case A, where the phases of the harmonics
behind the bar count; one layer loses the harmonics behind the bar (+77% at
37.3 m). SWASH's manual gives kd ≤ 2.9 for one layer (3% error) and
kd ≤ 7.7 for two (1%), and NHFOAM's own dispersion table (5.2) says the
same of it: +3.9% at kh = 3 with one layer, −0.2% with two. In case C the
rms difference is the phase drift of the long run in all three (5.7).

**The Monai valley, depth-averaged with Manning friction** (SWASH's set-up
of Zijlema et al. 2011, on the mesh of 6.12 with 1.4 cm on the shelf and
0.7 cm in the valley, 28 279 columns):

| run | run-up: head / N1 / N2 | crest g5 / g7 / g9 | bore, after the measured one | time, 2 cores |
|---|---|---|---|---|
| lab | 8.0–10.0 / 5.25–6.75 / 5.25–5.75 cm | | | |
| 4 layers, k_s = 0.1 mm (6.12) | 8.1 / 5.6 / 5.1 cm | +23 / +18 / +26% | 0.35 / 0.13 / 0.02 s | 28 min |
| 1 layer, Manning n = 0.012 | 7.9 / 5.1 / 4.9 cm | +18 / +8 / +16% | 0.34 / 0.15 / 0.03 s | 12 min |
| 1 layer, k_s = 0.1 mm | 8.1 / 5.6 / 5.3 cm | +22 / +21 / +17% | 0.34 / 0.12 / 0.00 s | 9 min |

One layer gives the run-up of four (8.1 cm at the head in both), the same
bore and the same rms differences at the gauges (0.52–0.60 cm), in a third
of the time: the flow in the valley is a long-wave flow, as SWASH's
depth-averaged run assumes. Manning's n = 0.012 instead of the log law
takes 0.2–0.5 cm off the run-up and lowers the crests at the gauges (from
+17–22% to +8–18%). Zijlema et al. report the first wave at the gauges in
very good agreement and give no run-up; their grid of 1.25 cm lies between
the 1.4 and 0.7 cm of the meshes here.

**The conical island, depth-averaged and without friction** (SWASH's
set-up, on the 5 cm grid of 6.9; crest at the gauges against the lab, and
run-up around the island):

| case | run | crest at gauges 3 / 6 / 9 / 16 / 22 | run-up, rms difference | highest run-up (lab) |
|---|---|---|---|---|
| A, H/d = 0.045 | 3 layers, C_d = 0.01 (6.9) | 0 / +15 / +19 / +1 / +25% | 0.56 cm | 3.6 cm (3.2) |
| | 1 layer, no friction | 0 / +15 / +20 / +3 / +30% | 0.66 cm | 3.7 cm |
| B, H/d = 0.096 | 3 layers, C_d = 0.01 | +4 / +8 / +14 / +7 / +15% | 0.78 cm | 7.6 cm (8.8) |
| | 1 layer, no friction | +4 / +6 / +14 / +8 / +23% | 0.86 cm | 7.8 cm |
| C, H/d = 0.181 | 3 layers, C_d = 0.01 | 0 / +4 / +22 / +8 / +28% | 1.66 cm | 15.1 cm (17.5) |
| | 1 layer, no friction | −1 / −1 / +21 / +8 / +37% | 1.51 cm | 15.7 cm |

One layer without friction gives the crests in front of the island and at
its sides within 5% of the run with three layers and friction, in all
three cases, and a crest behind the island (gauge 22), where the two
waves that went around the island meet, that is higher by 5 to 9% of the
measured one. The rms difference of the run-up changes by 0.1–0.2 cm and
its highest value rises by 0.1–0.5 cm. Case C takes 22 min on two cores against 42 min. Zijlema et
al. report the run-up reasonably well reproduced, with a small
underprediction at the front in case C; here the highest run-up of cases B
and C is also below the measured one.

### 6.14 Irregular breaking waves on barred beaches, and what a breaking wave needs with one or two layers

Zijlema et al. (2011) compare SWASH with two flume tests of irregular waves
breaking over bars: the bar-trough beach of Battjes & Janssen (1978), runs
13 (few waves break on the bar) and 15 (most do), and the barred beach of
Boers (1996), case 1B. The measurements were not at hand as files, so they
are read from the figures of the paper.

**Reading the figures.** The figures of the paper are vector graphics: the
markers and curves are in the PDF at the coordinates at which they were
drawn. `validation/figdig.py` finds the plot frames, fits each axis to its
tick marks and tick labels (the largest misfit is 0.06% of an axis) and
returns the centres of the markers and the vertices of the curves;
`digitize_zijlema2011.py <paper.pdf> <dir>` writes the bed profiles, the
gauge positions, the measured H_m0 (and T_m02, and the spectra at Boers's
eight stations) and SWASH's own results, which are in the same figures.
Two figures check each other: H_m0 from the area under the measured
spectra of Boers agrees with the plotted H_m0 at the eight stations within
2.5%. The values are as good as the plotting of the paper, not as the
original records. Neither the paper nor the data files are in the
repository; the script regenerates them from a copy of the paper. The
still-water depths of Battjes & Janssen's runs are not in Zijlema et al.:
their sketch is drawn for 0.70 m at the wavemaker, and Battjes & Janssen's
Table 1 has 0.762 m for run 13 and 0.616 m for run 15, which with the
sketched bed gives the depths over the bar crest that they list (0.27 and
0.12 m).

**Set-up.** `validation/swash_flumes.py`: Δx = 5 cm (Battjes & Janssen,
as SWASH) and 4 cm (Boers; SWASH 2 cm), Δt = 0.01 and 0.008 s, one or two
layers, no bottom friction, a 5 mm film, the boundary wavemaker with
`layerAverage`. Battjes & Janssen: JONSWAP waves with the H_m0 and T_p of
the paper (0.147 m, 2.01 s; 0.202 m, 1.89 s) from 1500 components, 1260 s,
statistics over the last 1200 s (one repeat of the components). Boers: the
spectrum measured at station 1 (x = 5 m), taken back to the depth at the
wavemaker with linear shoaling and scaled to the H_m0 measured at x = 0
(0.206 m), as 2107 components from 0.2 to 1.5 Hz; 1680 s as in SWASH,
statistics over the last 1620 s. A run takes 11–14 min (Battjes & Janssen)
or 26–28 min (Boers) on one core with one layer and 1.6 times that with
two. SWASH's runs in the paper are depth-averaged with a mixing length
that was chosen for each case (0.15, 0.20 and 0.13 m) and acts everywhere;
its front approximation came later (Smit et al. 2013).

**With the front approximation the waves are far too high.** With one
layer and SWASH's rule for the front (`persistence crest`), H_m0 behind
the bar of run 15 is 12–14 cm where 8–9 cm were measured, and in Boers's
flume the waves do not lose height before the bar at x = 20 m, where the
measured ones lose a quarter (first row of the table below). On average
4 to 9 columns are breaking. Kennedy et al.'s eddy viscosity with two
layers (the set of 6.7) gives 3.4 cm rms in run 15. This is the surf zone
of 6.13 again, now with irregular waves.

**What was tried, on Ting & Kirby's spilling breakers with three layers**
(H in the surf zone, mean error after x = 7 m; lab breaking at 6.4 m):

| breaking set | largest H at | H after 7 m | mean level, rms | breaking columns |
|---|---|---|---|---|
| front, released below β√(gD) (default) | 7.30 m | +6.3 cm | 0.70 cm | 7 |
| front, until the crest (SWASH's rule) | 7.30 m | +5.7 cm | 0.68 cm | 7 |
| the same with SWASH's mixing length in the breaking columns | 7.10 m | +4.0 cm | 0.53 cm | 19 |
| every column hydrostatic | (1.40 m) | −1.1 cm | 0.45 cm | all |
| whole wave | 6.70 m | +3.5 cm | 0.56 cm | 225 |
| whole wave with the mixing length | 5.60 m | +0.6 cm | 0.37 cm | 245 |

1. *The bore of the scheme dissipates the right amount.* With every column
   hydrostatic the waves break long before the beach, as they must without
   dispersion, but in the inner surf zone they have the measured heights
   (5.0 and 4.2 cm at x = 9.98 and 10.98 m; lab 5.6 and 3.9 cm). So the
   momentum-conserving scheme is not what is missing.
2. *SWASH's `BREAK` does more than switch the pressure off.* Its source
   (`SwashReadInput`, `SwashHorzVisc`) turns on a horizontal eddy viscosity
   in the breaking points when no other is chosen: a mixing length equal to
   the depth, ν = n_f h² |∂u/∂x| with n_f = 1 by default (a third,
   undocumented argument of the command). This is now `viscosity depth`.
   In the two or three columns of a front it takes 1.7 cm off.
3. *The crest has to be hydrostatic as well.* With the front alone, a
   wave over the bar of run 15 stays a peaked crest: two or three hydrostatic columns
   on its face, and behind them a non-hydrostatic pressure of −0.14 m of
   water under the crest that holds it up. With `persistence wave` a
   column that has started breaking stays hydrostatic through the whole
   wave, until a crest passes whose front never reached β√(gD); new
   columns join only ahead of a steep front, so the region does not grow
   seawards. The broken waves then are saw-toothed bores.
4. *Both together.* The whole wave hydrostatic and the mixing length of
   the depth in it, with SWASH's default α = 0.6, β = 0.3 and n_f = 1:

```c++
breaking
{
    model       hybrid;
    alpha       0.6;
    beta        0.3;
    persistence wave;
    viscosity   depth;
    nufac       1;
}
```

**Ting & Kirby with this set** (the table of 6.13 has the front alone):

![Ting and Kirby with the whole-wave set](doc/figures/swash_tk_wave.png)

| layers | largest H at | H, rms error before x = 6 m | H, mean error after x = 7 m | mean level, rms error |
|---|---|---|---|---|
| lab | 16.5 cm at 5.99 m (breaking at 6.4 m) | | | |
| 2 | 15.8 cm at 6.50 m | 0.84 cm | +0.9 cm (front alone +6.7) | 0.39 cm (0.73) |
| 3 | 15.8 cm at 5.60 m | 0.64 cm | +0.6 cm (+6.3) | 0.37 cm (0.70) |
| 5 | 16.1 cm at 5.80 m | 0.53 cm | +0.4 cm (+5.9) | 0.37 cm (0.70) |

The set-up at x = 9.98 and 10.98 m is 1.0–1.1 and 1.3–1.4 cm (lab 1.33 and
1.38 cm; front alone 0.3 and 0.7 cm). With three and five layers the waves
now lose height before the measured breaking point (14.5 and 12.7 cm at
6.40 m, lab 16.2 cm).

**The flume tests** (H_m0 at the gauges: rms error and mean error):

![Battjes and Janssen](doc/figures/swash_bj78.png)

![Boers 1B](doc/figures/swash_boers.png)

| | Battjes & Janssen 13 (12 gauges) | Battjes & Janssen 15 (13 gauges) | Boers 1B (35 points) |
|---|---|---|---|
| SWASH as published (calibrated mixing length) | 0.83 cm, −0.54 cm | 1.28 cm, −0.32 cm | 0.96 cm, +0.41 cm |
| NHFOAM, 1 layer, front only | 1.64 cm, +1.03 cm | 3.96 cm, +3.27 cm | 4.06 cm, +3.69 cm |
| NHFOAM, 2 layers, Kennedy et al. (6.7) | | 3.37 cm, +2.68 cm | |
| NHFOAM, 1 layer, whole wave + mixing length | 1.13 cm, +0.67 cm | 1.86 cm, +1.47 cm | 2.37 cm, +2.10 cm |
| NHFOAM, 2 layers, whole wave + mixing length | 0.58 cm, +0.10 cm | 1.15 cm, +0.67 cm | 0.93 cm, +0.76 cm |

- **With two layers the new set is as close to the measurements as
  SWASH's published runs**, without a length chosen for each case: 0.6,
  1.2 and 0.9 cm rms against 0.8, 1.3 and 1.0 cm. In run 15 SWASH's waves
  lose 8–11% of their height before they break (its mixing length acts
  everywhere); NHFOAM's are 0.5–2 cm high behind the bars.
- **With one layer breaking starts too late.** In run 15 the waves keep
  their height about 2 m further than measured, and in Boers's flume, where
  spilling breakers were seen from the start, they lose nothing over the
  first 16 m (H_m0 0.199 m at x = 16.5 m, measured 0.162 m; two layers
  0.178 m). The fronts of a one-layer wave reach α = 0.6 late. The error
  is still about half that of the front alone.
- **The wavemaker gives 96–98% of the target height** at the first gauge
  of Battjes & Janssen (0.143 and 0.194–0.197 m for 0.147 and 0.202 m) and
  0.203 m for 0.206 m in Boers's flume.
- **Periods and long waves in Boers's flume.** T_m02 over 0–2 Hz is 4–5%
  longer than that of the measured spectra up to x = 16 m and 9–21% longer
  from the bar on (two layers: 1.50 s against 1.26 s at station 5), and the
  wave height below f_p/2 is 3.4–6.5 cm where the measured incoming part is
  2.9–5.0 cm. The model's value includes the long waves that travel back,
  and its wavemaker is linear here, so it sends free long waves in place
  of the bound ones: with second-order generation the long waves are
  within 0.5 cm of the measured ones (5.10).
- On average 83, 97 and 156 columns are breaking (of about 620, 550 and
  740 wet ones), against 4, 7 and 9 with the front alone.

**At field scale** (the 2DV runs of tutorial 4's beach in 6.13, one layer,
Δx = 1 m): the wave height above 0.5 f_p over the depth is 0.67, 0.73 and
0.74 at 2, 1.5 and 1 m depth with this set, against 0.89, 0.99 and 1.07
with the front alone.

**What this does not settle.** The set is not the default: the tests of
6.6–6.8 (undertow, longshore current) and tutorial 4 have not been rerun
with it, the regression references of the other breaking cases stay as
they are, and a new case (`tkw`, with its restart and parallel checks)
guards the new one. The viscosity acts through the whole broken wave here
but only in the breaking points of SWASH, so n_f = 1 is SWASH's number in
a different place. The trough behind a bar is the place to watch: a wave
that has reformed is released only at its next crest. SWASH itself was
not run with `BREAK` on these tests, so whether the difference between
the two models is in the rule or elsewhere is still open.

**The rip-channel test of Haller et al. (2002)** is in 6.16. For it
`digitize_zijlema2011.py` reads the measured wave heights, set-up and
mean currents on the sections of the paper, SWASH's curves, and the bed of
the basin, which the paper shows as a mesh plot. All faces of that mesh
are in the PDF, so the script orders its 10 736 vertices on their lattice,
inverts the projection of the plot from its axes box and returns the bed
on 88 × 122 points 0.15 m apart (still-water depth 0.375 m at the seaward
edge, the bar with its two channels at y = 4.5 and 13.7 m).

`make_figures.sh` has the commands of the three figures.

### 6.15 A shallow foreshore at prototype scale: the Petten sea defence

The last flume case of Zijlema et al. (2011) with irregular waves is the
foreshore of the Petten sea defence, tested at scale 1:40 by Van Gent &
Doorn (2000) and computed by SWASH at prototype scale: 1300 m of foreshore
with a bar (crest at −4 m), a trough (−8 m) and a shallow part before the
dike. Two tests are in the paper: 1.04, a storm with long waves (H_m0 =
4.4 m, T_p = 16.2 s, level 1.66 m), and 2.51, steep waves on a high water
level (6 m, 9 s, 4.70 m). SWASH: Δx = 1 m, two layers, 60 min, the
spectrum measured at the first station as input, a mixing length of 4 and
3 m, and at the end "full wave reflection near the toe" for 1.04, because
reflected long waves had been observed, and a radiation condition for 2.51.

**The data.** The figures of the paper give spectra only, measured and of
SWASH, at six stations. `digitize_zijlema2011.py` now reads them and the
bed, and the wave heights follow from the spectra: H_m0 over 0.04–0.3 Hz,
the band of Van Gent & Doorn's wave heights, and the long waves below
0.04 Hz (from 0.0038 Hz, the first point of the curves). Two values check
the reading: at the first station the spectra give 4.40 and 6.01 m (the
paper: 4.4 and 6 m), and at the toe 1.68 and 3.33 m, where Van Gent &
Doorn's tables have 1.7 and 1.6 m for test 1.04 and 3.5 and 3.3 m for
2.51. The water levels are from their report. The stations have no
coordinates in the paper: MP3, MP5 and MP6 are 635, 300 and 130 m from the
crest of the dike (De Rouck et al. 2001); the labels of the figure stand
8 m to the right of these three, which puts `deep`, `bar` and `toe` at
1250, 480 and 80 m.

**Set-up** (`swash_flumes.py`, cases `p104_*` and `p251_*`): Δx = 1 m,
Δt = 0.03 s, two layers (or one), a 0.1 m film, no friction; the spectrum
measured at `deep` between 0.03 and 0.3 Hz with its own H_m0, as 973
components that repeat after 3600 s; 3900 s, statistics over the last
3600 s. The waves end either on the dike of the paper's sketch (a 1:4.7
slope, with wetting and drying), or, as "no structure", on a flat shelf
from 60 m before the crest with a 300 m sponge for the velocity. A run
takes 41–44 min with two layers on one core (50–52 min with the shelf)
and 26–28 min with one.

![Petten foreshore: wave heights](doc/figures/swash_petten.png)

Error of H_m0 at the five stations after the first (rms, mean; m):

| | 1.04, 0.04–0.3 Hz | 1.04, long waves | 2.51, 0.04–0.3 Hz | 2.51, long waves |
|---|---|---|---|---|
| SWASH as published (2 layers, mixing length 4 and 3 m) | 0.29, +0.04 | 0.33, +0.32 | 0.35, +0.25 | 0.10, −0.08 |
| NHFOAM, 2 layers, front only, dike | 0.76, +0.66 | 0.18, −0.04 | 0.80, +0.74 | 0.61, +0.60 |
| NHFOAM, 2 layers, whole wave + mixing length (6.14), dike | 0.29, +0.23 | 0.21, −0.11 | 0.37, +0.32 | 0.57, +0.56 |
| the same with 1 layer | 0.52, +0.45 | 0.14, +0.03 | 0.84, +0.80 | 0.80, +0.79 |
| 2 layers, whole wave + mixing length, no structure | 0.20, +0.10 | 0.49, −0.47 | 0.23, +0.18 (with `nuLimit 1`) | 0.11, +0.10 |

- **The breaking set of 6.14 carries over to prototype scale** with the
  same numbers (α = 0.6, β = 0.3, n_f = 1): with two layers the short
  waves are within 0.2–0.4 m rms of the measured ones, as close as SWASH's
  published runs with their mixing lengths of 4 and 3 m, where the front
  alone leaves them 0.6–1.0 m too high from the bar on. On average 97 and
  48 columns are breaking, against 5 and 4.
- **Which end fits which test is what SWASH's set-up says.** In test 1.04
  the long waves at the four inner stations are within 0.08 m with the
  dike and 0.24–0.49 m too low without a structure: they are reflected.
  In test 2.51 they are 0.5–0.7 m too high with the dike and within 0.17 m
  without it. The dike also reflects the swell of test 1.04: the spectra
  at `mp6` and `toe` show the nodes and antinodes of standing waves at
  0.03–0.08 Hz, which the measured spectra do not have, and H_m0 at the
  toe is 0.36 m too high with the dike and 0.11 m without. So the best
  runs are the dike for the long waves of 1.04 and no structure for the
  rest, and no single end reproduces test 1.04 fully.
- **One layer is not enough here**: the short waves are 0.5–0.8 m too
  high. At `deep` its spectrum stops at 0.19 Hz in test 1.04 (kd = 3.7),
  where one layer no longer carries the waves.
- **The wavemaker gives 95–97% of the target height** at `deep` with two
  layers (4.18–4.22 m for 4.40 m, 5.72–5.84 m for 6.01 m), and no long
  waves: at `deep` and `mp3` of test 1.04 the measured long waves (1.2
  and 1.5 m) are about 0.5 m higher than the model's with the dike. The
  model's boundary absorbs the long waves that come back; a laboratory
  wave board may reflect part of them. Second-order generation does not
  close this gap (5.10).

![Petten foreshore: spectra](doc/figures/swash_petten_spectra.png)

**One run failed.** Test 2.51 without a structure stopped at t = 441 s
with the set of 6.14 as it was then, without a cap on the breaking
viscosity. With SWASH's cap (`nuLimit 1`: ν_b ≤ Δx²/(2Δt) = 16.7 m²/s
here) it ran to the end, and that is the run of the table. Section 6.17
has what happens there. (An earlier version of this paragraph placed the
failure on the lee side of the bar. That came from reading the cells of
the mesh in the wrong order. The first run of test 2.51 with the dike
was cut at 3605 s by a restart of the machine and repeated; test 1.04
with the dike was cut at 3850 s and its statistics are over 3550 s.)

`make_figures.sh` has the command of the two figures.

### 6.16 Wave-driven circulation on a barred beach with rip channels

Test B of Haller et al. (2002) is the 3D case of Zijlema et al. (2011)
with breaking: regular waves (H = 4.75 cm, T = 1 s) normally incident on
a 1:30 beach with a bar that two channels cut through. The waves break on
the bar and less in the channels, the set-up behind the bar is higher than
behind the channels, and the difference drives feeder currents along the
shore into rip currents that leave through the channels. SWASH: Δx = Δy =
5 cm on 13.05 × 18.2 m from the most offshore gauge, one layer, 0.01 s,
1638 s (the duration of the test), Manning n = 0.017 and a mixing length
of 3 cm, both calibrated, and a radiation condition at the shoreline.

**The grid has to be 5 cm in the direction of the waves.** A 2DV slice
over the bar (y = 11.23 m, 80 s) shows what the onset d(η)/dt > 0.6 √(gD)
needs for 1 s waves over 6 cm of water:

| Δx, Δt | breaking columns | H behind the bar (lab 2.2–2.4 cm) | rms of H |
|---|---|---|---|
| 10 cm; 0.02, 0.01, 0.005 s | 0 | 2.9–3.1 cm | 0.47–0.51 cm |
| 5 cm, 0.02 s | 0 | 3.8–4.0 cm | 1.07 cm |
| 5 cm, 0.01 s | 6.6 | 2.8 cm | 0.38 cm |
| 5 cm, 0.005 s | 7.5 | 2.7 cm | 0.32 cm |

With 10 cm, seven columns to the wave on the bar, no front is ever steep
enough; what height the waves lose there is lost to the grid. With 5 cm
the fronts are found if the time step is 0.01 s or less. A first 3D run
on 10 cm columns had no breaking column in 40 s and was stopped. The
basin is therefore run on columns of 5 cm across the crests by 20 cm
along them, 233 × 91 of them from x = 3.95 to 15.6 m (`haller.py`): one
layer, Δt = 0.01 s, a 2 mm film, the boundary wavemaker with the linear
wave and active absorption, a beach with wetting and drying in place of
the radiation condition, Manning 0.017 as in SWASH, the breaking set of
6.14 with `nuLimit 1`, and no other horizontal mixing. 1000 s take 2.9 h
on two cores; the means are over 200–1000 s. On average 1200 of the
21 203 columns are breaking, and the cap of the viscosity is never
reached (0.25 m²/s on these columns, whose area stands for Δx²; with
both sides it would be 0.12 m²/s).

![Haller test B: waves and circulation](doc/figures/swash_haller.png)

| | NHFOAM (rms, mean) | SWASH as published |
|---|---|---|
| H over the bar, y = 11.23 m (23 points) | 0.21, +0.07 cm | 0.53, −0.19 cm |
| H in the channel, y = 13.68 m (13 points) | 0.56, +0.46 cm | 0.26, +0.09 cm |
| set-up over the bar | 0.04, +0.02 cm | 0.04, +0.01 cm |
| set-up in the channel | 0.03, +0.01 cm | 0.03, 0.00 cm |
| cross-shore current U, five sections (57 points) | 3.3 cm/s, correlation 0.74 | 3.1 cm/s, 0.76 |
| alongshore current V, five sections (57 points) | 2.8 cm/s, correlation 0.82 | 3.6 cm/s, 0.69 |

The circulation is there with the measured size: the waves over the bar
fall from 4.7 to 2.5 cm (measured 4.8 to 2.3 cm) and the set-up behind it
is 0.25 cm, the feeder currents at x = 12.2 m run towards the channel from
both sides at 9–11 cm/s at the gauges (measured 8 cm/s), and the rip at
x = 11.2 m reaches 15 cm/s (measured 13 cm/s). In the neck of the channel
(x = 12.2 m) the rip is too weak, 10 cm/s against 17 cm/s, and it reaches
further offshore than measured: 7 cm/s at x = 10 m, where the gauges have
less than 2 cm/s. SWASH's curves have both of these too. In the channel
the waves are 0.5 cm too high on average, and already at the first gauge
(4.5 cm against 4.1 cm at x = 7.9 m, on both lines).

![Haller test B: mean currents](doc/figures/swash_haller_currents.png)

What the comparison does not show: the run is 1000 s and not the 1638 s
of the test, and on 20 cm along the crests, not 5 cm; the 5 × 5 cm grid
(16 h or more on two cores) has not been run. The measured velocities are
at a point 3 cm above the bed, the model's are depth averages. The
friction is SWASH's calibrated value and was not varied; SWASH's mixing
length of 3 cm has no counterpart here. The front-only breaking set was
not run on this basin.

`make_figures.sh` has the command of the two figures.

### 6.17 The whole-wave set as the default: two fixes and the reruns

The set of 6.14 (`persistence wave`, `viscosity depth`) is now what
`breaking { model hybrid; }` gives. Two things were settled first.

**The run that stopped (6.15).** Test 2.51 of the Petten foreshore on the
shelf was repeated six times without a cap, with small changes (another
build, the viscous term without its non-orthogonal correction, vertical
mixing of 0.02, 0.1, 0.3 and 1 times ν_b). All six stopped, between 228
and 443 s. With fields written every 0.3 s the last second before a stop
looks the same each time. A bore 7 m high, its crest 5.2–5.8 m above
still water over 5.5 m of depth, arrives at the shelf. At its front, which
has just started to break, breaking and non-breaking columns alternate,
and ν_b = D²|S_h| alternates with them between zero and several hundred
m²/s (600 m²/s in one column, where the cap is 16.7 m²/s). Within ten
time steps the surface and the velocity alternate from column to column
too, and the run stops. SWASH always keeps this viscosity below the cap.
With the cap the same case ran its 3900 s, so `nuLimit 1` is part of the
default with `viscosity depth`. On the laboratory flumes the cap changes
nothing that can be measured (Battjes & Janssen run 15, two layers:
1.15 cm rms with and without; Ting & Kirby below). Why a few alternating
columns grow into a failure is still not explained, only removed.

**The late onset with one layer.** With one layer the fronts steepen
later, so the criterion ∂η/∂t > 0.6√(gD) is met about 2 m further in. A
lower α moves the onset back:

| one layer, H_m0 rms (mean) [cm] | α = 0.6 | α = 0.5 | α = 0.4 | two layers, α = 0.6 |
|---|---|---|---|---|
| Battjes & Janssen, run 15 | 1.84 (+1.46) | 1.50 (+1.11) | 1.09 (+0.56) | 1.15 (+0.67) |
| Battjes & Janssen, run 13 | 1.13 (+0.67) | | 0.49 (−0.15) | 0.55 (+0.06) |
| Boers 1B | 2.33 (+2.03) | | 0.59 (+0.36) | 0.55 (+0.25), second-order generation |

With α = 0.4 one layer is as close as two layers with 0.6 on all three
tests (SWASH as published: 1.28, 0.83 and 0.96 cm), and in Boers's flume
the waves now lose height from the start, as observed (16.7 cm at
x = 16 m, measured 16.2 cm; 19.9 cm with α = 0.6). The default of `alpha`
is therefore 0.4 when the mesh has a single layer and 0.6 otherwise. It
is a calibration on these three tests.

![Flumes with the default set](doc/figures/default_bj78.png)

![Boers with the default set](doc/figures/default_boers.png)

**Ting & Kirby's spilling breakers with the default** (H after x = 7 m:
mean error in the surf zone):

| layers | largest H at | H at 6.40 m (lab 16.2 cm) | H after 7 m | mean level, rms |
|---|---|---|---|---|
| 2 | 15.8 cm, 6.50 m | 15.6 cm | +1.0 cm | 0.40 cm |
| 3 | 15.8 cm, 5.50 m | 13.3 cm | +0.7 cm | 0.37 cm |
| 5 | 16.1 cm, 5.30 m | 12.9 cm | +0.5 cm | 0.37 cm |
| 10 | 16.5 cm, 5.80 m | 12.8 cm | +0.4 cm | 0.39 cm |
| 10, the earlier set (6.7) | 17.6 cm, 6.20 m | 17.5 cm | +3.5 cm | 0.57 cm |

The surf zone is right with any number of layers. With three or more the
waves start to lose height about half a metre before the measured
breaking point (16.5 cm at 5.99 m in the laboratory).

![Ting & Kirby with the default set](doc/figures/default_tk.png)

**The undertow (6.7)**, ten layers, the means of the last ten periods:

| | strongest undertow, model/lab | rms of ū/√(gh) below the trough, x > 6.5 m |
|---|---|---|
| front only | 1.03 | 0.031 |
| front + Kennedy et al. (the earlier set) | 1.32 | 0.036 |
| default | 1.53 | 0.041 |
| default with `verticalMixing 0.1` | 0.46 | 0.042 |
| NHWAVE (k–ε, 20 layers) | 1.63 | 0.048 |

The undertow is the one result that the default makes worse: it is 50%
too strong where the earlier set was 30% too strong. The excess is at
the three stations around the breaking point (5.95–7.28 m), where the
waves of the default already break, and from 7.9 m on the two sets
agree. A tenth of ν_b between the layers flattens the profile too much.

![Undertow with the default set](doc/figures/default_undertow.png)

**The longshore current (6.8)**, Visser's case 4 on the grid of 6.8:

| | H, rms | V, rms | largest V, distance from the shoreline | mean level, rms |
|---|---|---|---|---|
| front only | 1.93 cm | 12.3 cm/s | 18.6 cm/s, 0.68 m | 0.43 cm |
| front + Kennedy et al. (the earlier set) | 1.31 cm | 7.4 cm/s | 26.5 cm/s, 1.08 m | 0.31 cm |
| default | 0.79 cm | 6.8 cm/s | 26.7 cm/s, 1.24 m | 0.31 cm |
| NHWAVE | 1.32 cm | 8.2 cm/s | 25.0 cm/s, 1.26 m | 0.47 cm |

The wave heights improve by 40% and the current slightly. The current
is still too weak on this coarse grid, as in 6.8.

![Longshore current with the default set](doc/figures/default_longshore.png)

**SWASH's tutorial 4 in 3D (6.13)**, one layer, so α = 0.4, for 1500 s
(the earlier run 1800 s), statistics from 600 s:

| | H_s/(h + set-up) at h = 3, 2, 1.5, 1 m | largest H_s | largest longshore current | set-up at the shoreline |
|---|---|---|---|---|
| front only (`persistence crest`, 6.13) | 0.68, 0.87, 0.96, 1.06 | 2.05 m at h = 4.0 m | 0.43 m/s at h = 1.6 m | 18.4 cm |
| default | 0.58, 0.65, 0.69, 0.77 | 2.04 m at h = 4.9 m | 0.54 m/s at h = 2.5 m | 17.0 cm |

The inner surf zone is no longer above saturation. The waves break one
metre of depth earlier, and the longshore current is 25% stronger and
further out, since the same alongshore momentum is given up over a wider
zone and in deeper water. Nothing measures this case. The cap is reached
in 0.002 columns per step on average. The shorter record shows: the
wave height along one line differs from the alongshore mean by up to 5%
(0.1% in the longer run).

![Tutorial 4 with the default set](doc/figures/default_oblique.png)

**What changed in the code and the cases.** The defaults of `persistence`
(`wave`), `viscosity` (`depth`), `nuLimit` (1 with `depth`) and `alpha`
(0.4 with one layer). The scripts of the earlier sections write
`persistence threshold; viscosity kennedy;` so that they still build the
cases of those sections, and the regression suite keeps one case of each
set. The tutorials `breakingSlope` and `longshoreCurrent` use the default.

**Not rerun with the default:** the Petten tests with the dike (they ran
without the cap), Petten and Haller's basin with one layer and α = 0.4
(Haller ran with 0.6), the conical island, the Monai valley and the
composite beach, which keep the earlier set. The early loss of height
with three or more layers is explained and removed in 6.27.

### 6.18 The loss of irregular waves on the way: the TVD limiter and the time scheme

Irregular waves lost height between the wavemaker and the surf zone
(5.7, 6.13), and regular waves of the peak period did not. Two things
cause it, and neither is the wavemaker or the grid spacing.

**Test.** SWASH's tutorial 3 scaled by 25 to a flat flume
(`validation/irregular_loss.py`): JONSWAP waves of H_s = 2 cm and
T_p = 1 s on 0.4 m of water (kd = 1.7 at the peak), components every
1/80 Hz from 0.5 to 3 f_p, Δx = 4 cm, Δt = 0.01 s, a 70 m flume with a
sponge behind it. The amplitude of every frequency is taken over 80 s at
gauges every 0.5 m, so the bands can be followed along the flume.

![loss](doc/figures/irregular_loss.png)

*(a) H_m0 of the peak band (0.5–1.5 f_p) along the scaled flume, over its
value at 2 m. (b) Amplitude at 12 m over the amplitude at 2 m against
frequency, and the damping of the time scheme. (c) H_s of SWASH's
tutorial 3 over linear shoaling.*

| scheme, layers | peak band at 12 m | at 24 m | at 40 m | band above 1.5 f_p at 12 m |
|---|---|---|---|---|
| `limitedLinearV 1`, 2 | −5.1% | −9.3% | −13.6% | −39% |
| the same, waves ten times smaller | −1.4% | −2.9% | −4.8% | −17% |
| `limitedLinearV 1`, 5 | −2.1% | −4.3% | −6.8% | −28% |
| `filteredLinear2V 0.2 0`, 2 | −1.1% | −2.2% | −3.7% | −14% |
| `localBlended` of the two, 2 | −1.1% | −2.2% | −3.7% | −14% |

**The limiter.** With `limitedLinearV 1` and two layers the peak band
loses 5.1% of its height in 12 m, which is eight peak wavelengths. Waves
ten times smaller lose 1.4%, so most of the loss grows with the amplitude,
and the filtered central scheme does not have it (1.1%). A TVD limiter
falls back to upwind differencing at the extrema of the velocity, so it
acts on every crest and trough, breaking or not, and the convection term
it acts on grows with the square of the amplitude. With five layers the
loss is 2.1%. The irregular waves of 5.7 ran on ten layers at kd = 0.9,
where the two schemes gave the same heights, which is why the convection
scheme was ruled out there.

**The time scheme.** What is left with the filtered scheme is linear. The
backward scheme multiplies the amplitude of a wave of angular frequency ω
by 1 − (ωΔt)⁴/4 in every step, so over a distance x

    a(x)/a(0) = exp[−(ωΔt)⁴ x/(4 c_g Δt)],

or 390 (Δt/T)³ c/c_g of the height per wavelength. Short waves take many
periods to cover a distance, and the loss grows with the sixth power of
the frequency in deep water. Between 2 and 12 m the filtered run keeps
0.993 of the amplitude at 1 Hz, 0.957 at 1.5 Hz and 0.839 at 2 Hz, and the
expression gives 0.996, 0.963 and 0.852 (panel b). The peak band reaches
to 1.5 Hz, so its 1.1% is this damping as well. The tail of a spectrum
therefore needs a time step chosen for the tail. T/Δt = 100 costs 0.08%
per wavelength in deep water, T/Δt = 50 costs 0.6%.

**The blended scheme.** `Gauss localBlended filteredLinear2V 0.2 0
limitedLinearV 1` (section 3) keeps the TVD scheme for the fronts that
need it. In the flat flume it never switches (|∂η/∂t| stays below
0.1 √(gD)) and gives the numbers of the filtered scheme. On the beaches
the surf zone does not change:

| case | `limitedLinearV 1` | blended |
|---|---|---|
| Ting & Kirby, default set, 2 layers: rms error of H, mean error in the surf zone | 0.87 cm, +0.76 cm | 0.88 cm, +0.79 cm |
| the same with 5 layers | 1.14 cm, +0.01 cm | 1.12 cm, +0.07 cm |
| Battjes & Janssen run 15, 2 layers: rms error of H_m0 | 1.15 cm | 1.10 cm |
| the same, H_m0 at the three seaward stations (lab 20.2, 20.5, 20.3 cm) | 19.4, 19.5, 19.5 cm | 19.7, 19.8, 19.8 cm |
| SWASH's tutorial 3, 2 layers: peak band at 2.5 and 300 m | 0.455, 0.416 m (−8.6%) | 0.455, 0.431 m (−5.4%) |
| the same, H_s over linear shoaling at 500 m | 0.86 | 0.905 (0.92 with Δt/2) |

The Battjes & Janssen run takes 10% longer with the blended scheme (1059
against 959 s). The restart and the parallel run of the regression case
`tkb` match the continuous and the serial run to 3·10⁻¹¹ and 4·10⁻⁷ m.

**The flume of 5.7.** The 3–5% over 12 m stated there earlier do not
hold. The variance of the same records gives 28.9 mm at all gauges from
the relaxation zone, and from the boundary wavemaker a fall of 2% in the
first 6 m with nothing after it. Only the band above 1.8 Hz decays on the
way, by 11–17% in 10 m, where the expression gives 12% at 1.9 Hz.

**What is left.** In tutorial 3 with the blended scheme H_s is 3.6% below
linear shoaling 2.5 m from the wavemaker (no `layerAverage`), 6.2% below it
20 m further and 9.5% below it at 500 m, or 7.9% with half the time step.
The 2.6% within 20 m of the wavemaker are not explained. The blended scheme
was run in 2DV here and later in 3D (6.26, 6.41) and on triangles (6.40),
the validation cases and all tutorials but `irregularWaves` (6.40) keep
the TVD scheme, and the two thresholds of the switch (0.1 and 0.2 √(gD))
have not been varied.

### 6.19 Run-up and overtopping of a dike: the Petten sea defence

The foreshore of 6.15 ends on a dike, which makes it a test for the
run-up record and for the `discharge` output of 5.11. No run-up or
overtopping of tests 1.04 and 2.51 is in the papers at hand, so the runs
are set against the design formulas, which were fitted to flume tests of
this kind, some of them on this foreshore: the 2% run-up of Van Gent
(2001) and of EurOtop (2018), and the mean overtopping discharge of
EurOtop (2018, Eq. 5.10 and 5.11). This is a check of the order of
magnitude and of the trend with the crest level, not a comparison with
measurements.

**Set-up** (`validation/petten_dike.py`, on `swash_flumes.petten`): the
runs of 6.15 with the default breaking set, Δx = 1 m, two layers, 3900 s
with statistics over the last 3600 s, no friction. For the run-up of test
1.04 the 1:4.7 slope is carried up to +22 m. For test 2.51 the slope is
cut at a crest of 3 m width, at +12 m as in the sketch of Zijlema et al.
(2011), at +10 m and at +8 m, with a 1:3 rear slope and a basin of 300 m
behind it, and the discharge is taken over the middle of the crest. The
run-up is the highest wet bed of each step, a peak is the highest value
between two upcrossings of its mean, and the 2% value is counted against
the duration over T_m02 at the toe. The formulas take H_m0 and T_m−1,0
from the measured spectrum at the toe between 0.04 and 0.3 Hz, the band
of Van Gent & Doorn's wave heights: 1.68 m and 11.6 s for test 1.04
(ξ = 2.4), 3.33 m and 8.5 s for test 2.51 (ξ = 1.2). Each run takes
47–60 min, two at a time on two cores.

![Petten dike](doc/figures/petten_dike.png)

*(a) Run-up peaks against the share of the waves that exceed them, and the
2% values of the formulas; the dotted line is the crest at +12 m in test
2.51. (b) Mean overtopping discharge of test 2.51 against the freeboard.
(c) Volume over the crest.*

| 2% run-up above the still water [m] | NHFOAM | Van Gent (2001) | EurOtop (2018) |
|---|---|---|---|
| test 1.04, film 0.1 m | 3.84 (highest 5.12) | 4.99 | 5.08 |
| test 1.04, film 0.02 m | 4.12 (highest 5.60) | | |
| test 2.51, crest +12 m (7.3 m above the still water) | 5.93 (highest 7.19) | 5.58 | 6.82 |

| test 2.51, crest | R_c/H_m0 | q, NHFOAM [l/s per m] | events | EurOtop, mean and 90% band |
|---|---|---|---|---|
| +12 m | 2.19 | 0 | 0 | 0.58 (0.13–2.3) |
| +10 m | 1.59 | 5.47 | 28 | 7.8 (2.7–20.5) |
| +10 m, film 0.02 m | 1.59 | 5.72 | 36 | |
| +8 m | 0.99 | 111.6 | 191 | 78 (40–145) |

- **Overtopping is inside the band of the formula** at the two crests that
  are overtopped, 0.70 and 1.43 times its mean, and follows it over a
  factor of 20 in discharge. At +12 m the formula gives 2 m³/m in the hour
  and the model none: its highest run-up stops 0.1 m below the crest.
- **The run-up of test 2.51 is between the two formulas**, 6% above Van
  Gent and 13% below EurOtop. In test 1.04, with long waves on little
  water, it is 23–24% below both, and 17–19% with the thinner film.
- **The film matters for the run-up, not for the discharge.** A film of
  0.02 m instead of 0.1 m raises the 2% run-up of test 1.04 by 0.28 m and
  the discharge over the +10 m crest by 5%. A run-up tongue thinner than
  the film does not flood the next column, and on this grid a column is
  0.21 m higher than the one before it.
- **The comparison depends on the band of the toe spectrum.** With the
  long waves in it (from 0.0038 Hz) T_m−1,0 at the toe is 40 s in test
  1.04 and 13.9 s in test 2.51, and the formulas give 8–9.5 m and
  9.3–10.4 m of run-up, far above the model. The model's own toe values
  without a structure are 1.79 m and 11.6 s, and 3.53 m and 8.9 s.
- **Open:** measured run-up and overtopping of these tests (Van Gent's
  report has them), a finer grid on the slope, friction on the slope, and
  why the run-up of test 1.04 is low.

`make_figures.sh` has the command of the figure.

### 6.20 Vegetation and porous structures: the laboratory tests of the NHWAVE papers

The terms of 5.12 against the laboratory tests that Ma et al. (2013) and
Ma et al. (2014) used for NHWAVE. The measurements and the NHWAVE curves
are read from the vector figures of the two papers
(`validation/digitize_ma2013_2014.py`), and NHWAVE is not run again. The
cases are in `validation/ma_lab.py`. The canopies take the drag
coefficients of the paper and its form of the drag (`vertical yes`), the
rubble α = 200 and β = 1.1 as in the paper.

**Canopies** (Ma et al. 2013).

![vegetation](doc/figures/ma_vegetation.png)

*Upper two rows: H_rms over 9.3 m of artificial kelp on a flat bed (Dubi &
Tørum 1997). Lower row: H_m0 on a 1:30 slope with kelp (red) and without
(blue) (Løvås & Tørum 2001). Circles and crosses: measured. Dashed: NHWAVE.
Solid: NHFOAM.*

*Dubi & Tørum.* JONSWAP waves with the H_rms, T_p, depth and C_D of the
paper's Table 1 over kelp 0.2 m high (1200 plants per m², 2.5 cm wide), six
layers, Δx = 4 cm, 180 T_p with statistics over the last 150, blended
convection scheme (6.18), about 10 min a case.

| case (h, T_p, C_D) | rms difference to the measured H_rms: NHFOAM | NHWAVE | H_rms at the last gauge over the first: NHFOAM | measured | NHWAVE |
|---|---|---|---|---|---|
| IR5WD63 (0.6 m, 1.58 s, 0.30) | 2.1 mm | 6.6 mm | 0.780 | 0.782 | 0.721 |
| IR8WD57 (0.5 m, 2.53 s, 0.12) | 18.0 mm | 6.2 mm | 0.829 | 0.828 | 0.765 |
| IR12WD44 (0.4 m, 3.79 s, 0.18) | 7.3 mm | 8.6 mm | 0.765 | 0.541 | 0.790 |
| IR7WD68 (0.6 m, 2.21 s, 0.18) | 4.1 mm | 4.5 mm | 0.822 | 0.802 | 0.800 |
| IR6WD75 (0.7 m, 1.89 s, 0.17) | 9.3 mm | 13.6 mm | 0.907 | 0.865 | 0.799 |
| IR8WD104 (1.0 m, 2.53 s, 0.10) | 4.4 mm | 7.2 mm | 0.961 | 0.932 | 0.938 |

The decay over the canopy is within 0.03 of the measured ratio in four
cases and 0.04 in a fifth, and NHFOAM is closer to the measurements than
the NHWAVE curve in five of six. In IR12WD44 the last two gauges drop to
half, which neither model follows. In IR8WD57 the measured height at the
first gauge is 10% above the H_rms of Table 1 that NHFOAM is given, and
NHWAVE starts higher as well, so the NHFOAM curve lies low by that much
with the right slope. In IR6WD75 the waves of NHFOAM arrive 4% below the
target. IR8WD57 (H_rms/h = 0.3) ran without the breaking
model. With it the waves lost a fifth of their height before the canopy
(0.120 instead of 0.150 m), and with central convection and no breaking
model three of the six cases stopped.

*Løvås & Tørum.* The bed and the canopy of the paper's Fig. 10 (0.77 m of
water, kelp from 6.8 to 14.1 m), four layers, Δx = 5 cm, the default
breaking set, 180 T_p, 7–10 min a run.

| run (H_m0, T_p, C_D) | rms difference to the measured H_m0, kelp: NHFOAM | NHWAVE | no kelp: NHFOAM | NHWAVE |
|---|---|---|---|---|
| 1 (0.125 m, 3.5 s, 0.15) | 6.5 mm | 7.0 mm | 12.5 mm | 12.3 mm |
| 2 (0.22 m, 2.5 s, 0.20) | 11.0 mm | 11.7 mm | 14.5 mm | 9.2 mm |
| 3 (0.20 m, 3.5 s, 0.12) | 15.0 mm | 12.2 mm | | |

With kelp the two models are within 3 mm of each other against the data.
Without kelp NHFOAM breaks earlier than measured in run 2 (mean
difference −11 mm), the early loss of 6.14.

**Porous structures** (Ma et al. 2014).

![porous](doc/figures/ma_porous.png)

*Upper two rows: surface in the dam break through crushed rock (grey) of
Liu et al. (1999). Middle rows: surface elevation at six gauges for waves
breaking over a submerged rubble breakwater (Hieu & Tanimoto 2006). Bottom:
wave height along that flume. Circles: measured. Dashed: NHWAVE. Solid:
NHFOAM.*

*Liu et al.* A tank of 0.892 m with a dam of crushed rock from 0.30 to
0.59 m (n = 0.49, D50 = 1.59 cm), water behind a gate at 0.28 m and
2.5 cm of water beyond it, KC from a time scale of 1 s as in the paper,
Δx = 5 mm, non-hydrostatic, no turbulence model.

| reservoir | frames | mean rms difference to the measured surface: NHFOAM | NHWAVE |
|---|---|---|---|
| 0.25 m, 10 layers | 11 (0.2–2.2 s) | 8.3 mm (6–14) | 12.5 mm (9–20) |
| 0.35 m, 5 layers | 5 (0.35–1.95 s) | 13.7 mm (10–18) | 15.9 mm (9–25) |

NHFOAM is closer to the measurements in 14 of the 16 frames. The 0.35 m
case fails in its first steps with ten layers on 5 mm columns (a step of
0.35 m beside 2.2 cm of water) and runs with five layers or with 1 cm
columns.

*Hieu & Tanimoto.* Regular waves (H = 9.2 cm, T = 1.6 s, h = 0.376 m)
break over a breakwater 0.33 m high (n = 0.45, D50 = 2.5 cm), ten layers,
Δx = 2 cm, the default breaking set. The time origin of the paper is not
known, so one time shift is fitted at the first gauge and used for all.

| gauge x [m] | −1.90 | −0.60 | −0.10 | 0.75 | 1.44 | 2.04 |
|---|---|---|---|---|---|---|
| rms difference to the measured elevation, NHFOAM [mm] | 4.2 | 28.1 | 4.5 | 7.8 | 10.5 | 28.5 |
| NHWAVE [mm] | 6.2 | 5.9 | 9.2 | 8.2 | 8.3 | 8.7 |
| NHFOAM with the gauge's own shift [mm] | 4.2 | 3.3 | 4.5 | 7.7 | 10.4 | 9.3 |

Four gauges agree within 4–11 mm. At −0.60 and 2.04 m the NHFOAM signal
is 0.29 s out of phase with the measurement and fits within 3 and 9 mm
when it is shifted by that. The first of the two is at a node of the
partial standing wave, where the phase turns fast with x. The NHWAVE
curves of the paper do not have the offset, and it is not explained. The
wave height along the flume has an rms difference of 0.069 H_i (NHWAVE
0.060). Behind the breakwater the height is 0.61 H_i against a measured
0.75 and 0.68 for NHWAVE: the breaking model takes too much over the
crest. Without it (TVD convection alone) the height behind is 0.68 H_i
with ten layers and 0.80 with twenty.

**Run later (6.35).** The open-channel flow through stems and the 3D
solitary wave at a porous block (Lara et al. 2012) are in 6.35, with the
turbulence of the stems and of the pores. Not run: the solitary wave over
a block of spheres (Wu & Hsiao 2013), which is compared through the
velocities and the turbulence of a vortex shed from the block and needs
columns of 2 mm.

### 6.21 Large-eddy simulation of a stratified shear flow: Zhou et al. (2017)

Zhou et al. (2017) use NHWAVE with salinity, baroclinic forcing and the
Smagorinsky model (C_s = 0.2, Pr_t = 1) for the shear instabilities of a
river plume: fresh water enters a channel of 500 × 10 m of salt water
(26 psu) at 0.6 m/s, lifts off and runs along the surface, and the shear
layer under it rolls up. Their grids have 12.8 to 80 million cells in 3D.
Here the same flow is run **in a vertical plane** on the grid of their
case 1 (Δx = 0.5 m, 100 layers, 100 000 cells), which two cores can do in
50 min. A plane has the roll-up of the billows and the density current,
but not the three-dimensional breakdown that makes the turbulence of an
LES, so this run tests the stratified solver and the closure on the
paper's flow and is not an LES of it. The figures of the paper are
images, so the comparison is with the numbers in its text.

Set-up (`stratified.channel`): β = 7.5·10⁻⁴ per psu (g′ = 0.19 m/s²),
`limitedLinearV 1` for the velocity and `limitedLinear 1` for the
salinity, Courant number 0.5. Differences from the paper: the inflow is
uniform over the depth and the bed a slip wall (paper: log profile and a
wall), the outflow is the same discharge at the right end (paper: open
boundary), and the inflow rises over 101 s, one period of the surface
seiche of the channel, which does not excite it (paper: 60 s). The same
inflow volume is therefore reached 20.5 s later than in the paper.

![stratified channel](doc/figures/stratified_channel.png)

*(a) Salinity at 350 s. (b) The body of the current. (c, d) Salinity and
velocity at 250 m, averaged over 48 m; dotted: the shear layer.*

| | NHFOAM, 2DV | Zhou et al. (2017), 3D |
|---|---|---|
| front at 350 s of the paper | 412 m | 420 m |
| front speed | 1.22 m/s (0.88 √(g′H)) | |
| shear layer at 250 m: thickness | 3.6 m (3.6–5.6 m along the body) | 3.5 m (k–ε), 4.7 m (finest grid) |
| velocity difference across it | 1.18 m/s | 1.4 m/s |
| g′δ/ΔU² | 0.49 | 0.34 and 0.45 from the two pairs above |
| billows between 100 and 350 m | 15, spacing 16.7 m | about 16 m |
| subgrid viscosity in the shear layer | 6·10⁻⁴ m²/s (largest 3·10⁻³) | |

The front is 2% behind the paper's, the shear layer has its thickness,
and the billows have its spacing. The velocity difference is 16% lower,
with a uniform inflow and no bed friction. The salinity stays between 0
and 26 psu. Not done: the 3D runs of the paper, its turbulence statistics
(energy spectra, dissipation rates) and the surface signatures.

### 6.22 A steady current past a submerged island: Lloyd & Stansby (1997)

NTHMP current benchmark 1, as in the NHWAVE benchmark report (Zhang et al.
2017): a current of 0.115 m/s in a flume of 9.75 × 1.52 m and 5.4 cm depth
passes a conical island (base 0.75 m, height 4.9 cm, side slope 8°), which
leaves 5 mm of water over its top. The wake sheds vortices, and the
surface velocity was measured 1.02 m behind the centre of the island on
the axis (station 1) and 0.27 m to the side (station 2). The measured
records are those of the NHWAVE distribution, digitized from the paper.

Set-up (`wave_current.island`): Δx = Δy = 3 cm, 3 layers (49 000 cells),
Δt = 0.02 s, Manning's n = 0.01 as the paper estimates, the Smagorinsky
model, `limitedLinearV 1`. Both ends are `nhWaveVelocity` patches with the
current and `waveHeight 0`: the inflow with `meanLevelTime 20`, the
outflow with the absorption that holds the level. A weak cross-flow behind
the island at the start breaks the symmetry. The wake stays a steady
bubble for 170 s and sheds from then on. The comparison takes the last
80 s of 330 s (two cores, about an hour). NHWAVE used Δx = 1.5 cm, 15
layers and a k–ε model, and reports that a coarser grid shortens the
period.

![current past a submerged island](doc/figures/current_island.png)

*Surface velocity along (u) and across (v) the flume at stations 1 and 2.*

| | mean, model (lab) | amplitude | period |
|---|---|---|---|
| u, station 1 | 0.083 m/s (0.092) | 0.030 m/s (0.019) | 4.2 s (4.7) |
| v, station 1 | 0.000 m/s (0.003) | 0.074 m/s (0.058) | 8.5 s (9.9) |
| u, station 2 | 0.143 m/s (0.137) | 0.021 m/s (0.027) | 8.4 s (9.9) |
| v, station 2 | −0.007 m/s (−0.005) | 0.035 m/s (0.035) | 8.5 s (10.2) |

The mean velocities are within 0.009 m/s, 8% of the inflow velocity. The
shedding period is 15% short and the cross-flow on the axis 27% strong,
on a grid twice as coarse as the one NHWAVE needed for convergence. The
shape of the records is that of the measurements, including the two
peaks of u per period on the axis and the short positive pulses of v at
station 2.

### 6.23 One-way nesting in FUNWAVE-TVD: a laboratory beach and Hilo Harbor

**Irregular waves on a slope (Mase & Kirby 1992, run 2).** FUNWAVE-TVD
(its benchmark `car_mase_kirby`, compiled here, Δx = 4 cm) runs the whole
flume: 0.47 m deep, a 1:20 slope, waves with a peak at 1 Hz made from the
record of the first gauge. Its station record of η and u at the gauge in
0.35 m (kh = 1.5 at the peak) drives NHFOAM from there to the shore
(`nesting.mk`: `theory timeSeries` with one station, `profilePeriod 1`,
`recordLevel -0.531`; Δx = 2 cm, 4 layers, the default breaking set, 420 s).
A second NHFOAM run takes the measured elevation at that gauge instead.
The laboratory records are those of the FUNWAVE-TVD distribution.

![nesting on a laboratory beach](doc/figures/nesting_mase_kirby.png)

*(a) Wave height, (b) skewness and (c) asymmetry against the still-water
depth, 60 to 400 s. (d, e) Elevation at two gauges.*

| depth | H_m0: lab | FUNWAVE | NHFOAM in FUNWAVE | NHFOAM, measured record | correlation nested–FUNWAVE | measured record–lab |
|---|---|---|---|---|---|---|
| 29.6 cm | 6.34 cm | 4.75 | 4.89 | 6.13 | 0.987 | 0.978 |
| 19.6 cm | 6.14 cm | 4.33 | 4.96 | 6.02 | 0.980 | 0.948 |
| 14.6 cm | 6.13 cm | 4.18 | 5.06 | 6.03 | 0.970 | 0.929 |
| 9.6 cm | 5.97 cm | 3.94 | 4.98 | 5.33 | 0.954 | 0.853 |
| 4.6 cm | 4.25 cm | 3.18 | 3.59 | 3.66 | 0.885 | 0.603 |

The nested run follows its parent wave by wave (correlation 0.99 at the
first gauge inside, 0.95 at the breakpoint) and starts with its height
(+3%). The two then part: FUNWAVE loses 17% of its height on the way to
the breakpoint, the measurements 6%, and the nested NHFOAM keeps it, so
the skewness of the nested run is closer to the measured one than that of
its parent. Both are 20% below the measured height, because this FUNWAVE
run makes too little of the spectrum above 1.2 Hz (kh > 2.7 at its
wavemaker): 57% of the measured amplitude between 1.2 and 1.6 Hz. The
nest hands that deficit on. With the measured record at the boundary
NHFOAM is within 2 to 3% of the measured height up to the breakpoint, 11
to 15% below it in the outer surf zone, and its skewness and asymmetry
follow the measured ones.

**Tsunami currents in Hilo Harbor (NTHMP current benchmark 2).** The
2011 Tohoku-oki tsunami in Hilo Harbor, Hawaii, as in the NHWAVE benchmark
report (Zhang et al. 2017): FUNWAVE-TVD carried the tsunami across the
Pacific through nested grids, and its station records of η, u and v along
the north and east sides of the harbour grid are the boundary data
(NHWAVE distribution, with the bathymetry and the field data). NHFOAM
takes them as `stations` on two `nhWaveVelocity` patches with `localDepth`
(`nesting.hilo`): the 20 m bathymetry averaged to 40 m (168 × 140 columns,
46% of them land), 2 layers, Δt = 1 s, wetting and drying with a film of
0.2 m, C_d = 0.006, the Smagorinsky model, every second station (308
stations, 924 tables). The 12 000 s take 40 min on two cores. NHWAVE ran
20, 10 and 5 m grids with 5 layers.

![nesting in Hilo Harbor](doc/figures/nesting_hilo.png)

*Elevation at the control point at the harbour entrance and at the tide
gauge, and speed of the depth-averaged current at the two ADCPs. Both
models are shifted by 0.12 h, as in the NHWAVE scripts.*

| 7.6 to 10.1 h after the earthquake | largest value: field | FUNWAVE-TVD | NHFOAM | rms NHFOAM–FUNWAVE | NHFOAM–field | FUNWAVE–field |
|---|---|---|---|---|---|---|
| η, control point | 1.02 m | 0.98 | 0.91 | 0.15 m | 0.38 | 0.34 |
| η, tide gauge | 1.65 m | 2.31 | 1.77 | 0.65 m | 0.86 | 0.93 |
| speed, ADCP 1 | 0.66 m/s | 1.39 | 1.26 | 0.31 m/s | 0.31 | 0.32 |
| speed, ADCP 2 | 1.02 m/s | 1.75 | 1.27 | 0.31 m/s | 0.31 | 0.29 |

At the control point, 1.2 km inside the boundary, the nested run follows
its parent (correlation 0.91, rms 0.15 m for waves of ±1 m). Inside the
harbour the two models differ from each other as much as from the field
data: the harbour resonates, and its response depends on the grid (40 m
here, and FUNWAVE's own grid) and on the model. Against the field data the
rms differences of NHFOAM and of FUNWAVE are alike (0.86 and 0.93 m at the
tide gauge, 0.3 m/s at the ADCPs), and the first two waves at the tide
gauge and the first rise of the currents arrive on time. The ADCP records
are 6 min samples, so their largest values are lower bounds. A finer grid
and more layers are for a cluster.

### 6.24 Sediment against van Rijn's flume experiments, with the closures he used

Two Delft Hydraulics experiments are run here (`validation/van_rijn.py`),
clear water flowing onto a loose bed and three trenches across a
sand-laden flow. In
the version before this one the suspended load of the first was three to
five times the measured one and the trenches filled about twice too fast.
Two faults of the numerics near the bed and three parts of the closure were
behind it. The measured points are those digitized for the validation
tests of ANUGA (anuga-community/anuga_core) for the load and the beds, and
the concentrations of Fig. 2 of the pick-up paper, read from the scan
(±5%).

![van Rijn's flume experiments](doc/figures/sediment_van_rijn.png)

*(a) Suspended load above the reference level in clear water flowing onto
a loose bed. (b) Concentrations at four heights, measured (circles) and
with the closure of the tests (lines). (c) Concentration at the cell
centres 40 depths along the loose bed, 10, 20 and 40 layers. (d–f) Bed of
three trenches after 15 hours.*

**The profile near the bed.** In the pick-up flume (0.25 m, 0.67 m/s,
230 μm sand, w_s = 2.2 cm/s) the Rouse number is about 1.1, and the
concentration falls by a factor of three between the centres of the
first two layers. Two faults were found there (runs with β = 1, no
damping and 20 °C, compared at 40 depths with the exact Rouse profile of
the same mixing coefficient).

1. The settling flux through the layer faces took the scheme of
   `div(phiC,C)` (`limitedLinear`). At the first face its limiter made it
   65% upwind, and every cell above the bottom one was 8 to 36% too high,
   with 10 and with 20 layers. The settling and the mixing through
   the layer faces are now fitted exponentially (Allen & Southwell 1955):
   the settling takes the mean of the two cells and the face mixes with
   D_m (P/2) coth(P/2), with D_m the logarithmic mean of the mixing
   coefficient of the two cells and P = w_s δ/D_m. This is the flux of the
   exact steady profile between the two centres. For a mixing coefficient
   that grows linearly from the bed the discrete equilibrium is the Rouse
   profile at every cell centre. `settlingFlux scheme` keeps the old way.
2. The reference concentration reached the bottom cell through a layer of
   constant flux from the level a up to the cell centre z₁. When z₁ lay
   below a (40 layers in the pick-up flume with a = 5 mm, 20 layers over
   the trenches with a = 12.5 mm) the cell was simply given c_a, and the
   concentrations above were 20% too low. The ratio R = c(a)/c(z₁) of the
   Rouse profile, with the mixing coefficient of the bottom cell, now
   holds on both sides of a, and the reference concentration enters as
   the upward flux w_s c_a at a (van Rijn's E_a method, 1986). The net
   flux into the cell is (E − w_s R C₁)/max(R, 1).

| | load above a at 40 depths [kg/s/m] | cells above the bottom one against the Rouse profile |
|---|---|---|
| before, 20 layers | 0.125 | 1.20 to 1.36 |
| before, 40 layers | 0.080 | 0.79 to 0.83 |
| now, 10 / 20 / 40 layers | 0.101 / 0.100 / 0.100 | 0.93 to 1.04 |
| now with `settlingFlux scheme`, 20 layers | 0.124 | |

The load is compared above a, the suspended load of van Rijn, with the
profile between the cell centres taken log-log.

**The closure.** Three things van Rijn did in these tests were not in the
runs before.

- *β = 1.* The factor β = 1 + 2(w_s/u*)² of van Rijn (1984) is 1.4 in the
  pick-up flume. The measured profile at 40 depths has a Rouse number of
  1.19, which is β = 0.97 with u* = 0.0477 m/s, and van Rijn ran the
  pick-up flume with β = 1 (1986, pick-up paper, Table 2) and found β ≈ 1
  by calibration over the trenches (1986, suspended-sediment paper). `beta`
  can now be a number, and these tests set it to 1. The default stays the
  formula of 1984, with which the dune of 6.30 keeps its skill (with
  β = 1 the flat land of case C13 lost it).
- *The damping of the mixing by the suspension*, φ = 1 + (c/c₀)^0.8 −
  2 (c/c₀)^0.4 with c₀ = 0.65 (van Rijn 1984), on the turbulent part of
  the sediment mixing (`mixingDamping vanRijn`). Van Rijn neglected it
  below 10,000 mg/l; near the bed of the pick-up flume the concentration
  is above that.
- *The water temperature*, 9 °C in the pick-up flume and 15 °C over the
  trenches (`nu` 1.35·10⁻⁶ and 1.14·10⁻⁶ m²/s), which sets D* and the
  critical Shields number of his curve. At 9 °C the reference
  concentration is 16% lower than at 20 °C.

**Pick-up flume** (van Rijn 1986, pick-up paper, Figs. 2 and 3; reference
concentration at a = 5 mm, 20 layers; load above a in kg/s/m,
concentrations at 40 depths in mg/l at 1.5, 2.5, 5 and 10 cm):

| | x/d = 4 | 10 | 20 | 40 | concentrations at 40 d | model/measured, 16 points |
|---|---|---|---|---|---|---|
| measured | 0.018 | 0.031 | 0.039 | 0.048 | 2100 / 1100 / 390 / 135 | |
| β = 1 + 2(w_s/u*)², no damping | 0.061 | 0.098 | 0.129 | 0.157 | 5120 / 3300 / 1720 / 760 | 4.6 (2.3–12) |
| β = 1, no damping | 0.043 | 0.062 | 0.075 | 0.085 | 3730 / 2060 / 850 / 290 | 2.5 (1.3–5.9) |
| **β = 1, damping** | 0.035 | 0.047 | 0.055 | 0.061 | 2840 / 1430 / 540 / 170 | 1.7 (0.85–4.1) |
| … 10 layers | 0.039 | 0.050 | 0.058 | 0.064 | 2990 / 1480 / 550 / 170 | 1.8 (0.91–4.0) |
| … 40 layers | 0.034 | 0.048 | 0.056 | 0.063 | 2920 / 1480 / 560 / 180 | 1.7 (0.72–3.8) |
| pick-up function at 2 d₅₀, β = 1, no damping | 0.012 | 0.017 | 0.020 | 0.023 | 1010 / 560 / 230 / 78 | 0.67 (0.34–1.6) |

(the last column: geometric mean of the ratio over the four heights and
four stations, with its range)

With the closure of the tests (bold) the load at 40 depths is 1.27 times
the measured one and the concentrations there 1.27 to 1.37 times, and the
profile has the measured shape. Ten, 20 and 40 layers agree within 5%.
The model adjusts faster than the flume: after 4 depths it has 0.58 of its
load at 40 depths (measured 0.38), and the concentrations at 2.5 and 5 cm
are three and four times the measured ones there (1.3 to 2.0 times at 10
and 20 depths). Van Rijn's own computation adjusted faster
too, which he put down to a scour hole 0.1 d deep at the start of the
loose bed. The level that remains, 1.27 times the measured one with the
measured shape, comes from the reference concentration of 1984 in this
flume. His own set-up of
1986, the pick-up function as an upward flux at 2 d₅₀ with β = 1 and no
damping, gives half the measured load here; his computation of that
set-up gave 0.032 kg/s/m at 40 depths (0.88 of his equilibrium load of
0.036). Solved accurately, the profile falls more than tenfold between
2 d₅₀ and 5 mm, so the result hangs on the level at which the flux is
given.

**Trenches** (van Rijn 1986, suspended-sediment paper, Fig. 16; 1987). A
flow of 0.39 m and 0.51 m/s over 160 μm sand (w_s = 1.3 cm/s), fed with
0.03 kg/s/m of suspended load and 0.01 kg/s/m of bedload, crosses a trench
15 to 17.5 cm deep with side slopes of 1:3, 1:7 and 1:10. `morFac 90`,
a flume of 32 m, reference level 12.5 mm. Van Rijn adjusted the
constants of his reference concentration and bedload so that the approach
flow carried the measured feed, and so do the runs (`pickupFactor`,
`bedloadFactor`; loads of the approach flow 0.030 and 0.010 kg/s/m). Two
more parts of his model were needed here.

- *The fluctuating bed shear stress* (van Rijn 1986, Eq. 24 and 30). The
  mean skin stress over the trench falls to near the critical one, and
  the deterministic transport stage then gives almost no pick-up, while
  the turbulence of the flow still lifts sand. Van Rijn averaged T^1.5
  and T^2.1 over a Gaussian of the skin stress with σ′ = 0.4 times the
  mean stress of the approach flow, the same everywhere
  (`shearStressDeviation`, 0.208 Pa here). In the approach flow it raises
  T^1.5 by 14%; at the mean critical stress it gives 0.62 where the mean
  alone gives 0.
- *A turbulence model.* With the channel mixing the mixing coefficient
  follows the friction velocity of the bottom cell, which falls by two
  thirds over the trench. The k–ω closure (`kOmegaLF`, rough wall
  functions with k_s = 2.5 cm, the k and ω of the parabolic eddy
  viscosity at the inflow) keeps about twice that mixing over the trench.
  Van Rijn's own model let the mixing coefficient relax over the trench
  from its value upstream, with coefficients calibrated on a k–ε model.

| after 15 h | front of the deposit (bed 3 cm deep) | deepest point | mean depth at the measured points | rms difference |
|---|---|---|---|---|
| test 1, measured | 4.46 m | 100 mm | 75 mm | |
| before, loads scaled to the feed | 5.38 m | 73 mm | 41 mm | 37 mm |
| channel mixing, fluctuating stress | 5.72 m | 65 mm | 38 mm | 41 mm |
| k–ω, mean stress alone | 6.24 m | 66 mm | 29 mm | 53 mm |
| **k–ω, fluctuating stress** | 5.37 m | 94 mm | 44 mm | 36 mm |
| … 12 layers (suspended feed 0.028) | 5.11 m | 88 mm | 48 mm | 29 mm |
| test 2, measured | 4.47 m | 82 mm | 63 mm | |
| before | 4.94 m | 53 mm | 36 mm | 27 mm |
| channel mixing, fluctuating stress | 5.42 m | 47 mm | 33 mm | 32 mm |
| **k–ω, fluctuating stress** | 4.81 m | 66 mm | 41 mm | 23 mm |
| test 3, measured | 4.59 m | 79 mm | 57 mm | |
| before | 5.48 m | 56 mm | 34 mm | 24 mm |
| channel mixing, fluctuating stress | 5.91 m | 50 mm | 31 mm | 28 mm |
| **k–ω, fluctuating stress** | 5.52 m | 64 mm | 33 mm | 25 mm |

With both parts the deepest point of the migrated trench is 94, 66 and 64
mm against 100, 82 and 79 mm measured (73, 53 and 56 mm before), and the
front of the deposit is 0.3 to 0.9 m ahead of the measured one, as
before. The rms difference changed little (23 to 36 mm). The fluctuating
stress does most of it (test 1: rms 53 mm with the mean stress alone),
and k–ω deepens the trench by 15 to 30 mm against the channel mixing. The model's
depression is too short: downstream of its deepest point the bed comes
back within 4 to 5 m (test 1: 34 mm deep at 10.7 m), while the measured
one stays 77 mm deep to the end of the measurements at 11 m, so the mean
depth at the measured points is 0.55 to 0.65 of the measured one. The
infill hangs on the suspended feed, which van Rijn gives to ±25%: with
12 layers the k–ω approach flow carried 7% less (0.028 kg/s/m, the
mixing of the coarser cells), and the rms difference fell from 36 to 29
mm. With k–ω the bed of the approach rose by up to 8 mm towards the
trench over the 15 hours, while the turbulence of the inflow adjusted
over the 6 m of approach (−1 mm with the channel mixing). A skin friction from the local bed stress of the flow
(`skinFriction efficiency`, the stress at the bottom cell times
(C/C′)²), which follows the faster flow up the downstream slope, gave
that long depression nearly its measured depth (73 mm at 9.2 m, 54 mm at
10.7 m) in a run with a feed 15% above the measured one, but built a
mound 4 cm high on the upstream side of the trench, where the flow slows
down, and an rms difference of 51 mm; it is not used here.

The near-bed mixing of the Rouse ratio comes from the bed shear stress of
the wall function with k–ω, (ν + ν_t,w) u₁/z₁, since the first cell of a
wall function has less than κ u* z₁ (by a quarter with 20 layers, a third
with 12); with the mixing of the bottom cell itself the approach load of
12 layers was 22% below that of 20 layers.

### 6.25 Waves on a strong opposing current, up to blocking: Chawla & Kirby (2002)

A flume 0.6 m wide and 0.5 m deep narrows to 0.36 m over 2.8 m
(x = −2.8 to 0) and stays narrow for 4.9 m. A discharge of 0.095 m³/s runs
against the waves: 0.32 m/s in the wide part and 0.53 m/s in the narrow
one. Twelve monochromatic tests with breaking, T = 1.2, 1.3 and 1.4 s and
H = 3.3 to 14.1 cm at the first gauge (x = −5.2 m). Linear waves of 1.2 s
are blocked at x = −0.53 m and waves of 1.3 s at −0.16 m; waves of 1.4 s
pass. The measured wave heights are the 29 circles of each panel of Fig. 8
of the paper, read from its vector graphics
(`validation/digitize_chawla2002.py`).

Set-up (`validation/wave_blocking.py`): one cell across, with the false
wall as the side of the mesh, Δx = 2.5 cm, 10 layers, Δt = 0.01 s, 60
periods after a start-up of 20 s (11 min a test). The wavemaker at
x = −9 m makes the wave on the current and lets the current out
(`meanLevelTime`). A sponge with the current as its target closes the
narrow channel at 5 to 9 m and holds the level. The paddle of the
experiment stood at −15.2 m. Wave heights by zero-upcrossings, as in the
paper, over the last 30 periods, relative to the height at x = −5.2 m.

The breaking model of NHFOAM is for depth-limited breaking: its onset
∂η/∂t > α√(gD) is never reached in 0.5 m of water, and without breaking a
wave of 3.3 cm grows to 2.8 times its height and passes 2 m beyond the
blocking point. The kinematic onset did not work either, because the 5 cm
surface layer does not resolve the crest velocity. A third onset was
added for breaking that is limited by steepness: a front steeper than
`slopeOn` (`onset slope`). The runs use it with an eddy viscosity and no
hydrostatic front:

```c++
breaking { model eddyViscosity; onset slope; slopeOn 0.3;
           persistence wave; viscosity depth; nufac 0.03; }
```

`nufac 0.03` is a mixing length of 9 cm. The two numbers were chosen on
tests 3 and 6 and kept for the other ten.

![waves blocked by a current](doc/figures/wave_blocking.png)

*Wave height along the flume. Grey: the narrowing part; dotted: the
blocking point of linear waves.*

| test | T | H₁ | largest H/H₁, model (measured) | H/H₁ at x = 2.6 m | rms difference for x ≤ 0 | all gauges |
|---|---|---|---|---|---|---|
| 3 | 1.2 s | 3.3 cm | 2.23 (2.34) | 0.66 (0.11) | 0.31 | 0.48 |
| 4 | 1.2 s | 6.6 cm | 1.67 (1.71) | 0.18 (0.07) | 0.06 | 0.36 |
| 5 | 1.2 s | 9.5 cm | 1.61 (1.44) | 0.11 (0.62) | 0.10 | 0.31 |
| 6 | 1.2 s | 12.6 cm | 1.61 (1.16) | 0.05 (0.69) | 0.21 | 0.36 |
| 9 | 1.3 s | 5.7 cm | 2.04 (2.12) | 1.12 (1.21) | 0.05 | 0.27 |
| 10 | 1.3 s | 8.4 cm | 1.75 (1.70) | 0.52 (1.03) | 0.06 | 0.19 |
| 11 | 1.3 s | 10.4 cm | 1.74 (1.53) | 1.00 (0.96) | 0.08 | 0.18 |
| 12 | 1.3 s | 13.0 cm | 1.68 (1.33) | 1.19 (0.83) | 0.13 | 0.28 |
| 15 | 1.4 s | 7.1 cm | 1.98 (2.03) | 1.51 (1.59) | 0.08 | 0.13 |
| 16 | 1.4 s | 9.6 cm | 1.75 (1.69) | 1.24 (1.33) | 0.05 | 0.12 |
| 17 | 1.4 s | 11.7 cm | 1.70 (1.59) | 1.32 (1.16) | 0.06 | 0.12 |
| 18 | 1.4 s | 14.1 cm | 1.66 (1.46) | 1.34 (0.97) | 0.08 | 0.26 |

What the model has:

- *The growth on the strengthening current.* Up to the narrow channel the
  rms difference is 0.05 to 0.10 of H₁ in nine of the twelve tests, for
  wave heights that double. The largest height is within 5% of the
  measured one in tests 3, 4, 9, 10, 15 and 16.
- *Blocking.* The small waves of 1.2 s (tests 3 and 4) lose their height
  over half a metre at the blocking point, 0.3 to 0.5 m before the
  measured drop. The 1.4 s waves pass and decay along the channel as
  measured (rms 0.12 to 0.13 in tests 15 to 17).

What it does not have:

- *The steepest waves.* In tests 5, 6, 11, 12, 17 and 18 the peak is 7 to
  40% too high:
  the eddy viscosity takes too little out of waves that already break in
  the wide part of the flume, where 14 to 21% of the height is lost
  before the first gauge in tests 6, 12 and 18.
- *The shift to longer periods.* In tests 5 and 6 the measured waves pass
  the blocking point with 0.6 of H₁, because sideband instability moves
  their energy to 1.4 s on the 12 m between the paddle and the inlet. In
  the model, with 6 m and a wave of one frequency, they are blocked.
- *Beyond the blocking point* the model keeps 0.2 to 0.7 of H₁ in tests 3
  and 4 where 0.1 was measured, with periods near 1.37 s.

### 6.26 Short-crested waves in a basin: directional spreading and the bound long waves of crossing waves

Three tests in a basin (`validation/directional.py`). The first two have
exact answers, the third has the wave heights measured by Vincent & Briggs
(1989) behind their shoal for a regular wave and two directional seas.

**Directional spreading between periodic sides.** A flat basin 0.4572 m
deep, 14 m long with a sponge over the last 4 m, and 15 m wide with
periodic sides. Δx = 7.5 cm, Δy = 15 cm, two layers, Δt = 0.02 s. The
wavemaker at x = 0 sends a JONSWAP spectrum (γ = 2, H_m0 = 2.54 cm,
T_p = 1.3 s, kh = 1.28 at the peak) between 0.4 and 1.39 Hz with the
distribution cos^2s(θ/2) over 11 directions: s = 65 within ±30° (narrow)
and s = 6 within ±60° (broad). `periodicWidth` moves every direction to
the nearest one that fits the width, which changes the directional spread
from 9.9° to 10.3° and from 27.5° to 27.7°. The 198 components have
frequencies that are multiples of 1/200 Hz, each its own. The surface along
six lines across the basin (x = 2 to 7 m, 100 gauges each) over 200 s is
transformed in time and along y, which gives the amplitude of every
component by itself, and a least-squares fit over the six lines separates
the incident part from the reflected one.

![Directional spreading in a periodic basin](doc/figures/directional_spread.png)

*Top: frequency spectrum and directional distribution of the incident
waves against the target. Bottom left: incident over target amplitude of
every component (circles: broad, squares: narrow). Bottom right: H_m0
across the basin with one frequency per component and with all directions
at every frequency.*

| | narrow | broad |
|---|---|---|
| H_m0, target | 25.40 mm | 25.39 mm |
| H_m0 of the incident components | 24.13 mm (−5.0%) | 24.09 mm (−5.1%) |
| H_m0 at x = 2 m and at 7 m | 24.51 and 24.01 mm | 24.56 and 23.99 mm |
| directional spread, target and model | 10.34° and 10.37° | 27.67° and 27.52° |
| mean direction, target and model | 0.19° and 0.19° | 0.17° and 0.02° |
| reflected H_m0 over incident | 4.0% | 6.6% |
| variance at the target components | 99.8–99.9% | 99.9% |
| H_m0 = 4σ over the 100 gauges of a line, standard deviation | below 0.1% | 0.1% or less |
| incident over target amplitude at 0.4–0.6, 0.6–0.8, 0.8–1.0, 1.0–1.2, 1.2–1.4 Hz | 0.99, 0.98, 0.96, 0.91, 0.79 | 0.99, 0.98, 0.96, 0.91, 0.77 |
| at 0–10°, 10–20°, 20–30°, 30–45°, above 45° | 0.95, 0.95, 0.96, 0.98 | 0.95, 0.95, 0.95, 0.94, 0.94 |

The directional spread of the waves in the basin is within 0.2° of the
target and the mean direction within 0.2°. The amplitude does not depend
on the direction up to 60°. The wave height is 3.4% low at 2 m and 5.5%
low at 7 m. The loss is in the short components (those above 1.2 Hz are
11 to 14 columns long), as in the flume of 6.18. No energy appears
outside the target components, so the two layers and the wavemaker add no
spurious directions.

*One frequency per component.* With all 11 directions at each of the 18
frequencies (`summation double`), the components of one frequency keep
their phase differences for ever and make a standing pattern across the
basin. H_m0 at the 600 gauges then lies between 14.0 and 35.0 mm (0.55 to
1.38 of the target, standard deviation 17%). With `summation single` the
directions share the bin of a frequency, every component has its own
frequency (Miles & Funke 1989), and H_m0 is the same everywhere (24.0 to
24.6 mm, 0.9%). `single` is therefore the default. On a periodic width the
double summation has a second flaw: neighbouring directions can be moved
to the same fitted direction, where they add with their random phases.

**The bound long wave of two crossing waves.** The two waves of 5.10
(1.5 cm, 0.55 and 0.45 Hz, depth 0.4 m) at an angle to each other, in a
flume 80 m long with a sponge over the last 40 m and periodic sides at a
width that fits both (32, 16 or 8 m). Δx = 0.1 m, two layers, Δt = 0.02 s.
The amplitude at f₁ − f₂ and at the transverse wave number of the bound
wave comes from lines of gauges every metre over 80 to 160 s. The theory
is the coefficient of Hasselmann (1962) as the wave model has it, and the
difference kernel of Sharma & Dean (1981), written separately. The two
agree to 10⁻¹⁵ m between 0 and 70°.

![Bound long wave of two crossing waves](doc/figures/directional_cross.png)

*Amplitude at f₁ − f₂ along the basin for crossing angles of 6° and 27°,
and its mean over x = 5 to 35 m against the crossing angle (bars: smallest
and largest value).*

| crossing angle (directions) | bound wave, theory | with the amplitudes of the model | second-order generation, mean (range) over 5–35 m | linear generation |
|---|---|---|---|---|
| 0° | 2.12 mm | 1.97 mm | 1.89 mm (1.63–2.09) | 2.51 mm (0.73–3.80) |
| 5.9° (5.9° and 0°) | 1.39 mm | 1.31 mm | 1.24 mm (1.15–1.41) | 2.22 mm (0.88–2.75) |
| 27.0° (11.9° and −15.1°) | 0.309 mm | 0.291 mm | 0.290 mm (0.29–0.30) | 0.291 mm (0.29–0.30) |
| 55.8° (24.4° and −31.3°) | 0.096 mm | 0.091 mm | 0.096 mm (0.09–0.10) | not run |

- The bound wave falls from 2.1 mm for waves along one line to 0.3 mm at
  27° and 0.1 mm at 56°. The model follows: with the amplitudes that its
  two waves have in the basin (14.5 to 14.7 mm), the long wave is within
  5% of the theory at all four angles, and its phase within 6°.
- A free wave of the frequency f₁ − f₂ can only travel if the transverse
  wave number of the pair is smaller than its own wave number, which here
  holds up to a crossing angle of 9 to 10°. Beyond that the wave that a
  linear wavemaker leaves out cannot leave the wavemaker. At 27° linear
  and second-order generation give the same long wave (within 0.3% of the
  bound wave).
- Below that angle the linear wavemaker sends out a free long wave, at
  44° to the basin axis for the pair at 5.9°, and the long wave beats
  between 0.9 and 2.8 mm. With `secondOrder yes` it stays between 1.15 and
  1.41 mm. In a directional sea the correction therefore matters for the
  pairs that are close in direction.
- As in the flume of 5.10, the long wave of collinear waves loses 20% over
  30 m with second-order generation, and the beat with linear generation
  is longer than that of two free-travelling waves (largest at 24 m, not
  18 m, for 5.9°).

**The shoal of Vincent & Briggs (1989).** An elliptical mound, 6.10 m
along the waves and 7.92 m across, rises from a flat bottom at 0.4572 m to
0.1524 m under the surface. Its centre lies 6.1 m from the wavemaker.
Section 4 of the experiment runs across the basin 6.1 m behind the centre.
The nine wave heights measured there for the regular non-breaking wave
(T = 1.3 s) come from the FUNWAVE-TVD benchmark of Choi and Seo. The
two spectral runs below have the height of the regular wave and the
spreading of the first test; the spectral cases of the experiment
follow.

Set-up: 19 m long with a sponge over the last 4 m, two layers,
Δt = 0.02 s. Regular wave: H = 2.54 cm, 20 m wide between walls,
Δx = 7.5 cm, Δy = 10 cm, wave heights over 28 periods from t = 16.9 s
(the window of the benchmark). Spectra: the narrow and the broad
distribution of the first test with JONSWAP (γ = 2, H_m0 = 2.54 cm,
T_p = 1.3 s, 0.415 to 1.295 Hz, 88 components), 16 m wide between periodic
sides, Δx = 10 cm, Δy = 16 cm, 100 s after 30 s.

![Wave height behind the shoal of Vincent & Briggs](doc/figures/directional_shoal.png)

*Wave height along section 4 over the height at the wavemaker.*

| y − y_c [m] | −3.05 | −2.29 | −1.53 | −0.76 | 0 | 0.75 | 1.52 | 2.28 | 3.04 |
|---|---|---|---|---|---|---|---|---|---|
| measured, regular wave | 0.80 | 0.75 | 0.43 | 1.27 | 1.70 | 1.07 | 0.40 | 0.69 | 0.72 |
| NHFOAM, regular wave | 0.93 | 1.05 | 0.43 | 1.38 | 1.83 | 1.39 | 0.44 | 1.04 | 0.94 |

| along section 4 | regular wave | narrow spread (10°) | broad spread (28°) |
|---|---|---|---|
| largest H/H₀ | 1.83 | 1.35 | 1.09 |
| smallest within 3.2 m of the axis | 0.42 | 0.74 | 0.97 |

- *Regular wave.* The focus behind the shoal is 8% higher than measured
  (1.83 against 1.70), and the two minima beside it are at the measured
  place with the measured height (0.43 and 0.44 against 0.43 and 0.40).
  Outside the minima the model is too high, 0.93 to 1.05 against 0.69 to
  0.80. Over the nine points the rms difference is 0.22 H₀ and the
  correlation 0.96. The measured heights are not symmetric about the axis
  (1.27 and 1.07 at ±0.76 m), which sets a scatter of 0.1 to 0.2 for the
  data.
- *Directional spreading* removes the pattern, the main result of the
  experiment. With a spread of 10° the largest height falls from 1.83 to
  1.35 and the minima rise from 0.42 to 0.74. With 28° the height stays
  between 0.97 and 1.09 across the section. These two runs are on a
  coarser grid than the regular wave; the measured spectral cases N1 and
  B1 come next.

**The spectral cases N1 and B1 of the experiment.** The two directional
seas of Vincent & Briggs (1989) that have been compared most often have
a TMA spectrum with H_m0 = 7.75 cm, T_p = 1.3 s and γ = 2, and the
wrapped-normal spreading of the experiment with σ_m = 10° (N1) and 30°
(B1) (case parameters as listed by Demirbilek & Panchang 1998 and Nwogu &
Demirbilek 2001). Their measured H_m0/H_m0,0 along section 3 (3.05 m
behind the centre) and section 4 (6.1 m behind it), nine gauges each,
were read from Figs. 15–18 of Nwogu & Demirbilek (2001), which plot the
data of Vincent & Briggs: frames and ticks from the page images, the dots
as dark blobs, to about ±0.01 (`directional.py shoalvb`, data file
`vb_spectral_transects.txt`, not distributed). The runs have the TMA
spectrum and the wrapped normal as explicit components, one frequency per
component (multiples of 1/100 Hz, 0.415 to 1.30 Hz): 8 frequency bins of
11 directions within ±35° for N1, 6 of 15 within ±85° for B1 (directional
spread 10.0° and 29.2°). Basin 20 m wide between periodic sides,
Δx = 10 cm, Δy = 16 cm, two layers, Δt = 0.02 s, breaking with the
default set for two layers (up to 77 breaking columns on the shoal in N1,
25 in B1), H_m0 = 4σ over 100 s after 30 s, over the target height.

![Spectral cases behind the shoal of Vincent & Briggs](doc/figures/directional_shoal_spectra.png)

*H_m0 over the incident target along sections 3 and 4 for N1 (σ_m = 10°)
and B1 (σ_m = 30°), with the TVD and the blended convection scheme
(6.18), and with the blended scheme and the time scheme `nhCrankNicolson`
(6.40).*

| | N1, section 3 | N1, section 4 | B1, section 3 | B1, section 4 |
|---|---|---|---|---|
| largest H/H₀, measured | 1.34 | 1.33 | 1.25 | 1.04 |
| largest H/H₀, TVD / blended | 1.27 / 1.29 | 1.22 / 1.25 | 1.11 / 1.13 | 0.98 / 1.01 |
| mean difference over the nine points, TVD / blended | −0.13 / −0.11 | −0.12 / −0.09 | −0.10 / −0.08 | −0.08 / −0.05 |
| rms difference, TVD / blended | 0.14 / 0.12 | 0.13 / 0.10 | 0.12 / 0.10 | 0.10 / 0.08 |
| correlation with the measured points (blended) | 0.98 | 0.98 | 0.82 | −0.12 |
| rms difference with the mean over the section scaled out (blended) | 0.08 | 0.04 | 0.06 | 0.06 |

- *The pattern.* Behind the shoal the narrow spread N1 keeps a focus of
  1.33 times the incident height where the regular wave had 1.70, and
  the broad spread B1 leaves the height within 4% of the incident one at
  section 4. The model has both: the focus of N1 with the measured width
  (correlation 0.98 at both sections), the weaker focus of B1 at section
  3 (0.82), and a nearly flat section 4 for B1 (0.86 to 1.01 at the
  gauges). Its focus is 1.25 at section 4 against 1.33 measured, and with
  the mean of the section scaled out the profile of N1 is within 0.04 rms
  of the measured one there (0.08 at section 3).
- *The level.* The model is 5 to 11% of the incident height low on
  average with the blended scheme and 8 to 13% with the TVD scheme. Most
  of it is the loss of the short components on the way, which the
  periodic basin of the first test showed: the incident H_m0 at
  x = 1.5 m is 4.6% (N1) and 3.9 to 4.2% (B1) below the target, and the energy
  flux across the whole width fell by a further 12 to 14% between 1.5 m
  and section 4 with the TVD scheme and 6 to 7% with the blended scheme.
  B1, with little breaking, lost as much as N1, so the breaking on the
  shoal is not the main part. Over the model's own incident height the
  mean difference is −0.06 to −0.01 with the blended scheme. With the
  time scheme of 6.40, which does not damp the short components, the
  level is 1 to 8% low.
- *B1 at section 4* has a dip of the model to 0.86 at 2 m where the
  data stay at 1.01 to 1.04, which makes the correlation there
  meaningless for a section that the data show flat within ±0.04. With
  one frequency per direction and 90 components, the sea of the model is
  one sample of the target spectrum; a second sample was not run.

What is validated and what is not: the generation of a directional sea
(directions, spread, uniform wave height) and the bound long waves of
crossing components against exact answers, the refraction and
diffraction of a regular wave over a shoal against nine measured points,
and two directional seas over the same shoal against 36 measured points,
whose pattern the model has and whose level it puts 5 to 11% low through
the loss of the short waves on the way. Finer columns or more layers
for the short components, and more components or a second sample of the
sea, are not tested.

### 6.27 Where the breaking region starts: the early loss of height with three or more layers

With the default set of 6.17 and three or more layers, Ting & Kirby's
spilling breakers lost height about half a metre before the measured
breaking point (12.8 to 13.3 cm at 6.40 m, measured 16.2 cm). The onset
was not met there. The fronts rose at 0.38 to 0.44 √(gD) between 5.5 and
6 m, below α = 0.6. Two faults of the rules of `persistence wave` moved
the seaward edge of the breaking region there, one column with every
wave.

**What happened.** Where a wave runs from non-hydrostatic into hydrostatic
columns, the surface has a step. The last non-hydrostatic column is up to
1 cm low under the foot of the front and up to 2 cm high under the crest,
since the pressure gradient across that face is the whole non-hydrostatic
pressure of one side.

1. A column joins a breaking neighbour ahead of a steep front, and "ahead"
   was tested as a lower surface. The low column behind the edge passed the
   test and joined.
2. With that closed, the same column rose faster than the wave when the
   crest piled up on it, met the onset, and the edge still moved one
   column per wave.
3. Without both, the edge stayed where the first waves of the run had
   put it. A breaking column was kept for every later wave whose front
   rose faster than β√(gD) = 0.3 √(gD), and the fronts of unbroken waves
   do that from x = 4.5 m on. The place of breaking was a memory of the
   start of the run.

A run of 60 s had not reached the end of this: with two layers the edge
was still moving at 6.51 m after 30 waves (which happened to be near the
measured 6.4 m), with three it had stopped at 6.24 m.

**The rules now** (`newWave yes`, the default with `persistence wave`;
`newWave no` gives the rules before):

- Which of two columns lies ahead is decided on the mean surface of a
  column and its neighbours. Next to a breaking column the onset is tested
  on the mean rise of the column and its neighbours.
- A wave that arrives at breaking columns from columns that are not
  breaking is a new wave. The breaking columns are released when its
  trough passes, so the wave runs on in non-hydrostatic columns until its
  own front meets the onset. From there the columns ahead of it are kept,
  and everything shorewards is as before: hydrostatic through the whole
  wave, released when a front stays below β.

The seaward edge then sits where the front of the wave itself reaches α,
whatever came before. On the same beach the fronts of the model rise at
0.44 (two layers), 0.48 (three) and 0.50 √(gD) (five and ten layers) at
the measured breaking point, so α = 0.6 is too high for this model: with
three layers and 0.6 the waves break at 7.2 m, 0.8 m late. The defaults of `alpha`
with `persistence wave` were therefore 0.5 with three or more layers, 0.45
with two and 0.35 with one, calibrations on this beach and the three
flumes below. *These runs had the bed of the runs before 6.31, 2.2 cm
deeper than measured, where the measured breaking point is the wrong
depth. On the measured bed α = 0.6 (0.5 with two layers) breaks at the
measured point on this beach and on Hansen & Svendsen's (6.31), and that
is the default now; one layer keeps 0.35, the value of the flumes.*

![The seaward edge of the breaking region](doc/figures/breaking_edge.png)

*Left: the seaward edge of the breaking columns in every wave period with
three layers. Middle: wave height. Right: the largest ∂η/∂t/√(gD) of a
period, the quantity that the onset tests.*

**Ting & Kirby's spilling breakers** (`validation/breaking_edge.py`; lab:
16.5 cm at 5.99 m, 16.2 cm at 6.40 m, 12.6 cm at 6.99 m, breaking at
6.4 m; rms over the 21 stations of the experiment):

| layers | largest H at | H at 6.40 m | H at 6.99 m | H, rms | H, mean error after 7 m | mean level, rms |
|---|---|---|---|---|---|---|
| 3, rules before | 15.8 cm, 5.50 m | 13.2 cm | 12.0 cm | 1.11 cm | +0.65 cm | 0.37 cm |
| 10, rules before | 16.5 cm, 5.80 m | 12.8 cm | 11.7 cm | 1.25 cm | +0.43 cm | 0.39 cm |
| 2 | 15.8 cm, 5.90 m | 15.7 cm | 12.9 cm | 0.90 cm | +1.09 cm | 0.40 cm |
| 3 | 16.0 cm, 5.80 m | 15.8 cm | 12.9 cm | 0.87 cm | +0.98 cm | 0.39 cm |
| 5 | 16.7 cm, 6.10 m | 16.7 cm | 12.8 cm | 0.83 cm | +1.01 cm | 0.42 cm |
| 10 | 16.8 cm, 6.20 m | 16.1 cm | 13.1 cm | 1.01 cm | +1.30 cm | 0.49 cm |

The early loss is gone: the height at 6.40 m is within 0.5 cm of the
measured 16.2 cm with every number of layers (3.0 to 3.4 cm low before),
and the first drop is right (12.8 to 13.1 cm at 6.99 m, measured 12.6 cm).
The edge is between 6.4 and 6.9 m in the last ten waves with two, three
and five layers and between 6.2 and 7.1 m with ten.

**What the early breaking had hidden.** Two results are worse than before,
and both come from one known fault: after the first drop the bores of the
model lose height too slowly (11.5 to 12.0 cm at 7.49 m, measured 9.8 cm).
With the rules before, the waves had lost that height in advance.

- The mean error of H after 7 m is +1.0 to +1.3 cm (before +0.4 to
  +0.7 cm).
- The undertow with ten layers is 1.90 times the measured one at its
  strongest and 0.063 √(gh) rms below the trough (before 1.53 and 0.041).
  The surf-zone waves are 10 to 15% higher than measured, and their mass
  flux goes with the square of that.
- A stronger eddy viscosity does not help: with `nufac 4` the mean error
  after 7 m falls from +0.98 to +0.81 cm with three layers, with the cap
  reached in 81% of the steps.

**Irregular waves in the three flumes of 6.14** (H_m0, rms and mean error
in cm; defaults before: α = 0.4 and 0.6):

| | one layer, before | one layer, now (α = 0.35) | two layers, before | two layers, now (α = 0.45) |
|---|---|---|---|---|
| Battjes & Janssen, run 15 | 1.09 (+0.56) | 1.03 (+0.38) | 1.15 (+0.67) | 1.03 (+0.30) |
| Battjes & Janssen, run 13 | 0.49 (−0.15) | 0.51 (−0.29) | 0.55 (+0.06) | 0.49 (−0.21) |
| Boers 1B | 0.59 (+0.34) | 0.49 (+0.04) | 0.55 (+0.23) | 0.39 (−0.29) |
| breaking columns on average, run 15 | 113 | 71 | 98 | 68 |

Five of the six errors are smaller and one is 0.02 cm larger, with 30 to
50% fewer breaking columns: the columns that the rules before held
seawards of the breaking waves are gone. The lower α does the work that
those columns did.

**Hansen & Svendsen's spilling breakers** (5.6, ten layers; the largest
measured height is 10.4 cm at 8.2 m). Here the lower onset is a step
back at the breaking point. The waves reach 9.9 cm at 7.1 m with the
default (α = 0.5) and 10.1 cm at 7.4 m with α = 0.6 (the earlier set:
10.1 cm at 7.6 m), so they break 1.1 m early where they broke 0.6 m
early. The rms error of H after 8.3 m is 1.29 cm with the default and
1.04 cm with α = 0.6, against 1.54 cm with the earlier set, now with
heights that are too low (−0.9 cm on average) where they were too high
(+0.9 cm). One threshold does not put the breaking point right on both
beaches.

**Not rerun with the present rules** at the time: the Petten foreshore
and dike (6.15, 6.19), Haller's basin and the rip channels (6.16), the
longshore current and tutorial 4 of 6.17, and the composite beach,
conical island and Monai valley, which use the earlier set and are not
affected. The numbers of 6.14 to 6.19 for `persistence wave` are those
of the rules before; 6.41 has the reruns.

### 6.28 A river that is warmer than the sea: the channel of Zhou et al. (2017) with temperature

The paper of Zhou et al. (2017) has salinity as its only scalar. Here
the run of 6.21 (the same vertical plane, grid and closure) is repeated
with a second scalar: the river is fresh and 20 °C, the sea has 26 psu
and 10 °C. With β_T = −2·10⁻⁴ per K the temperature adds 0.0020 to the
density difference of 0.0195 from the salinity, so g′ is 10% larger. The
molecular diffusivities are 1.4·10⁻⁷ (T) and 1.4·10⁻⁹ m²/s (S), and
Pr_t = 1 for both (`validation/two_scalars.py`, `channel`; 66 min on one
core). Nothing measured or published stands beside this run. It is
compared with the run of 6.21 and with what two scalars of one origin
must do.

![channel with temperature](doc/figures/two_scalars_channel.png)

*Top: temperature at 350 s, with the line S = 13 psu. Bottom: temperature
against salinity in 6000 cells, the mean profiles at 250 m, and the front
of the two runs.*

| | salinity and temperature | salinity alone (6.21) |
|---|---|---|
| density difference | 0.0215 | 0.0195 |
| front at 350 s | 397 m | 387 m |
| front speed from 200 s | 1.253 m/s, 0.863 √(g′H) | 1.223 m/s, 0.884 √(g′H) |
| shear layer at 250 m: thickness, velocity difference | 4.14 m, 1.35 m/s | 3.61 m, 1.18 m/s |
| g′δ/ΔU² | 0.48 | 0.49 |
| billows between 100 and 350 m | 11, spacing 22.7 m | 15, spacing 16.7 m |
| T against the mixing line with S | within 2.3·10⁻⁴ K, rms 2.8·10⁻⁵ K, of 10 K | |

- The temperature stays on the mixing line with the salinity,
  T = 20 − 10 S/26, to 2·10⁻⁴ K everywhere. The two scalars enter with
  the same water and mix with the same subgrid diffusivity, and their
  molecular diffusivities, which differ by a factor of 100, are far
  below it. Both stay within their bounds (10 to 20 °C, 0 to 26 psu).
- The front is 2.5% faster than with salinity alone, where √g′ is 5.0%
  larger. With the same discharge sent in, the front speed does not
  follow √g′ alone.
- The bulk Richardson number of the shear layer is the same in the two
  runs (0.48 and 0.49), with a layer that is 15% thicker and a velocity
  difference that is 14% larger. The number of billows differs between
  the two snapshots (11 and 15).

Not done: a case with measured temperature, a case where the two scalars
have different sources or diffusivities that matter (double diffusion),
and heat exchange with the air.

### 6.29 The trailing waves of the landslide: what they depend on

The waves behind the leading wave of Enet & Grilli's slide are up to
three times the measured ones (5.5, 6.5). This section looks for the
cause. The excess is not removed. It is narrowed to the first second of
the motion, where the inviscid solution for the slide motion of the
benchmark is larger than the measurement from the first gauge on (at
d = 61 mm most of the excess at the first gauge came from where it was
read, 6.50).

**The generation of trailing waves against linear theory**
(`validation/slide_theory.py`). A body with the section of the slide, 5 mm
thick, moves over a flat bed in 0.3 m of water with the law of motion of
the benchmark. The waves behind it are the lee waves of a moving body,
with c(k) equal to its speed, which is what the trailing waves of the
benchmark are. Linear potential theory gives them exactly: for a bed
motion ζ(x, t) every cosine mode follows η″ + ω²η = ζ″/cosh kh.

![a sliding body on a flat bed](doc/figures/slide_theory.png)

| | rms difference at 4, 5, 6, 7 m (of the range) | rms of the tail over theory |
|---|---|---|
| NHFOAM, 3 layers, Δx = 2.5 cm | 0.020, 0.012, 0.009, 0.008 | 0.94, 0.92, 0.97, 0.95 |
| NHFOAM, 5 layers | 0.009, 0.007, 0.007, 0.007 | 1.00, 1.00, 1.01, 0.96 |
| NHFOAM, 10 layers | 0.010, 0.008, 0.007, 0.006 | 1.05, 1.03, 1.02, 0.96 |
| NHFOAM, 5 layers, Δx = 1.25 cm | 0.006, 0.005, 0.006, 0.006 | 1.01, 1.01, 1.02, 0.98 |
| NHWAVE, 3 layers | 0.042, 0.027, 0.015, 0.010 | 0.93, 0.73, 0.92, 0.94 |
| NHWAVE, 5 layers | 0.030, 0.021, 0.011, 0.008 | 0.94, 0.82, 0.97, 0.96 |

The model makes the right trailing waves for a given bed motion, within
1% of the range of the record and 5% in the tail with five layers.
NHWAVE, run on the same test, is within 4% and has 0.73 to 0.97 of the
tail.

**The benchmark again** (`validation/landslide_tail.py`; domain of 7 m
with the wall at 0.2 m, Δx = 2.5 cm, `limitedLinearV`, the default of
`make_case` today; the runs of 5.5 and 6.5 had `filteredLinear2V`). The
lab records are now the files of the benchmark itself, which have both
replicates and the gauge above the slide (g1) that 5.5 lacked. The two
replicates agree within 0.5 mm at every crest, so the measured decay is
not scatter.

![trailing waves of the landslide](doc/figures/landslide_tail.png)

Trough at g1, and the first three crests at g2 and g3 [mm], at the column
nearest to each gauge (6.50 interpolates them: the trough at g1 is then
−13.7 and −13.9 mm with 3 and 5 layers, and the crests at g2 are 0.4 to
0.8 mm lower):

| | g1 | g2 | g3 |
|---|---|---|---|
| measured | −12.9 | 14.9, 9.0, 3.2 | 22.0, 11.2, 3.3 |
| NHFOAM, 3 layers | −15.5 | 16.0, 10.9, 5.7 | 20.2, 13.2, 7.6 |
| NHFOAM, 5 layers | −15.7 | 17.5, 13.7, 7.6 | 23.3, 15.5, 8.8 |
| NHFOAM, 10 layers | −15.8 | 18.6, 17.1, 9.5 | 25.1, 18.0, 10.5 |
| NHFOAM, 5 layers, `filteredLinear2V` | −15.5 | 17.9, 15.8, 10.5 | 24.1, 17.5, 11.8 |
| NHFOAM, 5 layers, a₀ = 1.197 m/s² | −16.6 | 18.6, 14.8, 7.8 | 24.4, 16.2, 8.9 |
| the same, slide stopped at 2.1 m | −16.6 | 18.6, 15.1, 8.3 | 25.0, 15.7, 9.0 |
| NHWAVE, 3 layers (5.5) | −11.5 | 16.3, 8.3, 1.1 | 20.5, 12.9, 2.5 |
| NHWAVE, 5 layers | −11.7 | 17.2, 9.3, 1.7 | 23.8, 14.1, 2.2 |

What this shows:

- *Not the late motion of the slide.* With the slide brought to rest
  after 2.1 m (new option `stopDistance` of `bottomMotion`), the crests
  change by 0.6 mm or less. The trailing waves at the gauges come from
  the first second.
- *Not breaking.* With the breaking model switched on, no column meets
  the onset in 4 s.
- *Not the domain.* 7 m and 10 m, wall and beach give the same crests for
  the same scheme (15.8 and 10.5 mm here against 15.7 and 10.7 mm in 6.5
  at g2).
- *The trough above the slide.* At the nearest column it was 20% deeper
  than measured with any number of layers (−15.5 to −15.8 mm against
  −12.9 mm). That column lies 1.15 cm downslope of the gauge, where the
  surface is steep, and read at the gauge (6.50) the trough is −13.7 to
  −13.9 mm, 5 to 7% deeper than the −13.1 mm measured over 10 ms. Enet &
  Grilli (2007) give 15.5 mm as the prediction of their relation for this
  amplitude and 13.0 mm as the measured value, and name d = 61 mm as the
  case where the two differ most.
- *More resolution moves the model away from the measurement.* The
  second crest at g2 is 10.9, 13.7 and 17.1 mm with 3, 5 and 10 layers,
  and it is larger with the less diffusive convection scheme. The
  trailing waves are 0.45 to 0.6 m long in water of 0.4 to 1.5 m, so few
  uniform layers and a bounded scheme damp them. The agreement of a
  three-layer run is therefore partly a matter of resolution: NHFOAM
  with three layers is about as close to the measurement as NHWAVE at
  the first two crests.
- *NHWAVE keeps a small third crest with five layers too* (1.7 and
  2.2 mm), and its trough at g1 is 16% smaller than NHFOAM's at the
  gauge. On a grid of 1 cm its trough and its trailing waves move to
  NHFOAM's (6.50): the difference was the damping of its scheme on the
  grid of its example.
- *The law of motion of the benchmark is not certain.* The NHWAVE example
  and all runs before this section have a₀ = 1.12 m/s² with
  u_t = 1.70 m/s. The kinematics file of the benchmark has
  a₀ = 1.197 m/s² (t₀ = 1.42 s, as in Table 1 of the paper). With it the
  leading waves are 5 to 6% larger and the trailing ones hardly change.
  The paper states that the fitted law is reliable up to 0.5 t₀.

**A deeper slide** (d = 120 mm, a₀ = 1.17 m/s², u_t = 2.03 m/s, five
layers; no gauge 3 in this test):

| | g1 trough | g2: trough, crests | g4: trough, crests |
|---|---|---|---|
| measured | −5.0 | −9.2; 6.6, 3.1, 0.8 | −6.6; 6.8, 4.1, 3.0 |
| NHFOAM | −6.5 | −10.8; 8.6, 5.0, 1.2 | −8.3; 8.4, 5.3, 3.0 |

Here the leading trough and crest are 17 to 30% too high as well. The
second crest is 60% (g2) and 29% (g4) too high and the third within
0.4 mm.

Where this leaves the test: for the slide motion of the benchmark the
model gives a trough above the slide that is 5 to 7% (d = 61 mm, read at
the gauge, 6.50) and 20 to 25% (d = 120 mm) deeper than measured, and it makes
the right waves for a given bed motion on a flat bed. What remains are the motion of the real slide in
its first second, the water that passes through the 4 mm gap under it
(0.82 litres, 11% of the volume of the slide), and losses in the flow
around a body in 6 cm of water. None of the three is in the model. No
setting is offered that brings the trailing waves down, since fewer
layers and a more diffusive scheme do so for the wrong reason.

### 6.30 A tsunami over a dune on a sand bed (Yoshii et al. 2017, 2018)

Benchmark problem 3 of the NTHMP workshop on tsunami sediment transport
(2023) is a set of experiments in the 205 m long flume of CRIEPI. A
slope of 1/50 rises to the still water shoreline at x = 40 m, a dune
0.2 m high stands just landward of it, and the land has a slope of 1/50
(C2, C3), 1/100 (C7, C8) or none (C11, C13). A bore or a peaked wave
overtops the dune, floods the land and, where the land slopes, runs
back. Two channels 0.6 m wide lie side by side. The elevation and the
velocity were measured over a fixed bed, the bed levels before and after
the run over a bed of sand of 0.21 to 0.26 mm. Malone, Kirby and Shi
ran the six cases with FUNWAVE-TVD and its sediment module, and their
Brier skill scores are the reference here.

`validation/yoshii_flume.py` builds the cases from the files of the
benchmark (`C*.mat`, read from a local folder and not distributed). The
model is 2DV with Δx = 4 cm, as in FUNWAVE, and three layers. The bed is
the measured bed before the run. The inflow at x = 0.5 m takes the
measured velocity there, uniform over the depth and without absorption
(`theory timeSeries` with the integral of the velocity as the `paddle`
record), since that record holds the incident and the reflected waves
and the closing of the gate behind the wave. Film 5 mm, log-law friction
and skin roughness 2.5 d₅₀, the breaking model with its defaults, time
step from a Courant number of 0.6 up to 8 ms (C11: 0.3 and 4 ms, see
below).

![fixed bed](doc/figures/yoshii_hydro.png)

*C2 over the fixed bed: elevation and depth-averaged velocity at eight
stations.*

**Fixed bed.** For C2 the rms difference of the elevation over 43
stations up to 60 s was 2.3 cm (largest measured elevation 0.45 m). The
arrival of the bore, the overflow of the dune (2.2 m/s for 15 s at
x = 42 m), the return flow and the pond that stays behind the dune were
reproduced. After 60 s the short waves that travel between the beach and
the inflow were twice as high as measured at 10 and 20 m and four times
at the inflow, where the prescribed velocity reflects them fully.

**Sand bed.** Sediment settings that are the same in all cases: the
pick-up function of van Rijn (1984) with the critical Shields number
0.05 of Malone et al., bedload after Meyer-Peter and Müller, settling
velocity after Soulsby, the porosity of each case, and three options
that this test needed (below).

![bed](doc/figures/yoshii_bed.png)

*Left: bed around the dune before and after the run. Right: bed change
along the flume.*

| case | wave, land | rmse dune / profile [cm] | BSS dune (FUNWAVE) | BSS profile (FUNWAVE) | deepest erosion, lab [cm] |
|---|---|---|---|---|---|
| C2 | bore, 1/50 | 2.5 / 0.7 | 0.87 (0.89) | 0.86 (0.83) | −16.0, −19.1 |
| C3 | peaked, 1/50 | 2.3 / 0.8 | 0.89 (0.83) | 0.81 (0.51) | −22.6, −19.7 |
| C7 | bore, 1/100 | 2.4 / 0.6 | 0.87 (0.88) | 0.83 (0.76) | −23.5, −20.0 |
| C8 | peaked, 1/100 | 2.1 / 0.5 | 0.89 (0.92) | 0.86 (0.53) | −22.1, −19.6 |
| C11 | bore, flat | 1.2 / 0.3 | 0.87 (0.76) | 0.80 (−0.41) | −8.5, −12.8 |
| C13 | peaked, flat | 2.7 / 0.6 | 0.56 (0.92) | 0.51 (0.11) | −8.7, −8.9 |

The dune is the range from 39 to 43 m and the profile the whole bed
from 1.5 m on, as in Malone et al. The measured change was smoothed over
4 cm. FUNWAVE's numbers are their best set for each case, found by
varying its parameters case by case. NHFOAM's are one set for all.

On the sloping land the dune was removed as measured, and the skill was
within 0.03 of FUNWAVE's for the dune in three cases, 0.06 higher in the
fourth, and 0.03 to 0.33 higher for the profile. On the flat
land the dune stayed, as measured: 18.0 cm high after the run of C11
(18.8 cm measured) and 13.6 cm after C13 (14.5 cm). In every case the
scour hole at the lee foot of the dune was too shallow, 2.6 to 4.2 cm
against 4.8 to 8.7 cm measured (the deepest point within 1 m landward of
the foot), which holds the dune score of C13 at 0.56. In C2 a remnant of
the dune 7 cm high was left where the measured bed is 3.5 cm high.

The table is from the present version, with the settling and pick-up of
6.24 (the settling and mixing fluxes fitted exponentially between the
layers, the pick-up as an upward flux at the reference level) and the
default β of van Rijn (1984). Against the version before, the skill of
C2 to C11 changed by 0.01 or less, and that of C13 rose from 0.47 to
0.56 for the dune and from 0.43 to 0.51 for the profile. With β = 1,
which van Rijn used in his flume tests (6.24), the flat land of C13
eroded and the dune score fell to 0.04, so the default keeps the formula
of 1984.

**What the result depends on** (C2, Brier skill for the dune and the
profile, with the version before 6.24; with the present version the last
but one row gives 0.87 and 0.86):

| pick-up | dune | profile |
|---|---|---|
| van Rijn (1984) as it is, into the bottom cell | −0.22 | −1.60 |
| the same, placed at the bed (`pickupHeight` 2 d₅₀) | 0.04 | 0.02 |
| with the damping at high Shields numbers | 0.87 | 0.79 |
| damping and hindered settling | 0.76 | 0.41 |
| damping, hindered settling, placed at the bed | 0.86 | 0.86 |
| the last with five layers | 0.88 | 0.87 |

Three points came out of this test.

1. *Pick-up at high Shields numbers.* The Shields number reached 3 on
   the dune. There the pick-up function of 1984 gives erosion rates of
   centimetres per second, and the overflow dug a hole of more than
   25 cm behind the dune in four seconds. van Rijn, Bisschop and van
   Rhee (2019) fitted erosion tests at 2 to 6 m/s with a damping factor
   1/θ for θ > 1. `pickupDamping yes` applies it.
2. *The level of the pick-up.* The pick-up is a flux at the bed. Put
   into a bottom cell that is a third of the depth, it filled that cell
   to its equilibrium concentration at the bed, and the load of the thin
   flows over the land came out several times too high: the land of C8
   lost 3 cm and bed waves 5 to 8 cm high grew in the return flow, and
   the dune of C13 was removed. `pickupHeight` (already there for the
   tests of 6.24) carries the flux through a Rouse profile from the bed
   level, here 2 d₅₀, to the centre of the cell. With it the profile
   score of the four sloping cases rose from between −21.6 and 0.41 to
   between 0.82 and 0.86, and the result no longer depends on the number
   of layers.
3. *Hindered settling* (`hinderedSettling yes`, Richardson and Zaki,
   w_s (1 − C)ⁿ with n from the particle Reynolds number, 3.7 here) is
   new. On its own it made the result worse, with the pick-up at the bed
   it changed little.

Two things did not work at first and say something about the limits. A
run stopped when the time step of a film column collapsed (C3 at the
wall at the end of the land, a flat case in a long slope added behind
the land). `minDeltaT` in `controlDict` now bounds the adaptive step,
and the land was made long enough that the flow does not reach the
wall. C11 stopped at 48.7 s with a velocity that grew without bound in
the thin flow over the land, and ran through with a Courant number of
0.3 and steps up to 4 ms. Its numbers in the table are from that run.
Thin fast flows over a film remain the weak point of the model.

Not compared: the concentrations measured at x = 36 and 44 m, the
grading of the deposits, and the return flow over the sand bed, for
which there are no records. One grain size, no sheet-flow layer.

### 6.31 Ting & Kirby's beach was 2.2 cm too deep: the surf zone, the onset on two beaches, and the undertow

**The bed.** Up to 6.30 the runs of Ting & Kirby's spilling breakers
started the 1:35 slope at x = 0 of the paper, as its text has it (x is
measured from the toe of the slope). The paper's Table 1 gives the
still-water depth at the eight measuring stations. Those depths are 2.1
to 2.5 cm smaller than the bed of the runs: 0.208 m measured at
x = 5.945 m against 0.230 m, 0.097 m at 9.725 m against 0.122 m, and at
the breaking point 0.196 m at 6.40 m against 0.217 m. The measured depths
lie on a 1:35 plane that starts at x = −0.79 m, within 3 mm at every
station. `wetdry.tingkirby` now has that bed (`x_toe`, default
`wetdry.TK_TOE = -0.79`). The regression cases keep the bed of their
references (`x_toe=0.0`).

![bed and breaking point](doc/figures/tk_bed.png)

*(a) The bed of the runs before, the bed now and the depths of Table 1.
(b) Wave height on Ting & Kirby's beach. (c) Wave height on Hansen &
Svendsen's beach. The dotted lines mark the measured breaking point.*

**What the deeper bed did.** At every station the water of the runs was
10% (breaking point) to 25% (last station) deeper than in the flume.

1. The bores did not lose height too slowly. Measured against its own
   mean depth, the height of the three-layer run of 6.27 was within 0.01
   to 0.03 of the measured H/h between 8 and 11 m (0.552 against 0.560
   at 9 m, 0.477 against 0.499 at 11 m). The surf-zone error of +1.0 to
   +1.3 cm came from the 2 cm of extra depth.
2. The onset of 6.27 was set to α = 0.5 so that the waves broke at the
   measured x. On this bed that is 2 cm deeper than the measured breaking
   depth. On Hansen & Svendsen's beach the same α broke 1.1 m early.

**On the measured bed** (Ting & Kirby; edge: seaward edge of the
breaking columns in the last ten periods, measured breaking point
6.40 m; largest measured H 16.5 cm at 5.99 m; H in cm, rms and mean error
of H over the stations after 7 m):

| layers, α | edge | largest H, at | H at 6.99 / 8.00 / 8.98 / 10.98 m | after 7 m: rms (mean) | mean level, rms |
|---|---|---|---|---|---|
| lab | 6.40 m | 16.5, 5.99 m | 12.6 / 9.3 / 7.5 / 3.9 | | |
| 3, α = 0.5, bed before (6.27) | 6.59–6.69 m | 16.0, 5.80 m | 12.9 / 10.5 / 8.3 / 4.8 | 1.04 (+0.98) | 0.39 |
| 10, α = 0.5, bed before (6.27) | 6.24–7.09 m | 16.8, 6.20 m | 13.1 / 11.1 / 8.7 / 4.9 | 1.37 (+1.30) | 0.49 |
| **1, α = 0.35** | 4.20–4.52 m | 14.6, 3.90 m | 9.3 / 7.4 / 6.1 / 3.7 | 1.17 (−0.93) | 0.24 |
| 1, α = 0.5 | 5.75–6.62 m | 15.9, 5.70 m | 11.9 / 9.4 / 7.0 / 4.0 | 0.47 (−0.03) | 0.29 |
| 1, α = 0.6 | 6.82–7.30 m | 16.6, 6.80 m | 16.2 / 11.5 / 8.6 / 4.4 | 1.50 (+1.17) | 0.40 |
| **2, α = 0.5** | 6.15–6.40 m | 16.1, 5.50 m | 12.0 / 9.4 / 7.3 / 3.9 | 0.33 (+0.01) | 0.28 |
| 2, α = 0.55 | 6.62–6.72 m | 16.5, 6.10 m | 13.1 / 10.0 / 7.7 / 4.0 | 0.64 (+0.38) | 0.32 |
| 2, α = 0.6 | 6.85–6.95 m | 16.7, 6.10 m | 14.1 / 10.6 / 8.0 / 4.2 | 0.99 (+0.68) | 0.34 |
| **3, α = 0.6** | 6.30–6.37 m | 16.6, 5.50 m | 12.3 / 9.4 / 7.2 / 3.9 | 0.37 (+0.01) | 0.30 |
| **5, α = 0.6** | 6.00–6.32 m | 17.5, 5.80 m | 11.9 / 9.2 / 7.2 / 3.9 | 0.29 (−0.07) | 0.33 |
| **10, α = 0.6** | 5.62–6.42 m | 17.5, 5.60 m | 11.6 / 9.3 / 7.1 / 4.0 | 0.31 (−0.08) | 0.36 |
| 10, α = 0.7 | 5.47–6.27 m | 18.0, 5.50 m | 11.6 / 9.2 / 7.2 / 3.9 | 0.27 (−0.09) | 0.35 |

Inside the surf zone the heights were within 0.3 to 0.5 cm rms of the
measured ones, without a bias, wherever the waves broke near the
measured point. The mean level was closer too (0.28 to 0.36 cm rms,
before 0.39 to 0.49 cm).

**Hansen & Svendsen's spilling breakers** (5.6, test 061071; largest
measured H 10.4 cm at 8.22 m; rms and mean error of H after 8.3 m). In
these runs the waves were made with stream-function theory in the
relaxation zone (`hansen_svendsen_case(..., theory="streamFunction")`;
the default stays `linear`, as in 5.6 and the tutorial). With the linear
target of the runs before, the waves were up to 1.1 cm too high on the
slope (rms 0.44 cm before 7 m, now 0.32 cm with ten layers), and with ten
layers and α = 0.6 they broke 0.12 m earlier (edge 7.73–7.95 m against
7.85–8.07 m).

| layers, α | edge | largest H, at | H at 7.18 / 8.22 / 8.73 / 9.23 m | after 8.3 m: rms (mean) |
|---|---|---|---|---|
| lab | 8.22 m | 10.4, 8.22 m | 8.5 / 10.4 / 8.5 / 6.2 | |
| 10, α = 0.5, linear waves (6.27) | 7.53–7.69 m | 9.9, 7.10 m | 9.8 / 7.9 / 6.5 / 5.2 | 1.29 (−0.92) |
| **1, α = 0.35** | 7.01–7.29 m | 9.2, 7.00 m | 8.3 / 7.0 / 6.0 / 5.1 | 1.62 (−1.16) |
| 1, α = 0.5 | 8.11–8.29 m | 10.1, 8.10 m | 9.2 / 8.7 / 8.4 / 6.6 | 0.59 (+0.16) |
| **2, α = 0.5** | 8.11–8.15 m | 10.0, 8.10 m | 9.3 / 8.3 / 7.6 / 6.1 | 0.77 (−0.23) |
| **3, α = 0.6** | 8.21–8.23 m | 10.2, 8.20 m | 9.3 / 9.8 / 7.9 / 6.2 | 0.62 (−0.13) |
| **5, α = 0.6** | 8.05–8.13 m | 10.1, 7.80 m | 9.3 / 8.3 / 7.5 / 5.9 | 0.72 (−0.37) |
| **10, α = 0.6** | 7.85–8.07 m | 9.8, 7.60 m | 9.1 / 8.3 / 7.3 / 5.7 | 0.83 (−0.48) |
| 10, α = 0.7 | 7.95–8.21 m | 9.9, 7.70 m | 9.3 / 8.8 / 7.6 / 5.9 | 0.69 (−0.34) |

**The onset now.** One set put both breaking points where they were
measured: α = 0.6, the value of Smit et al. (2013), with three or more
layers, and α = 0.5 with one or two. With three layers the edge was 0.03
to 0.10 m seaward of the measured point on Ting & Kirby's beach and at
the measured point on Hansen & Svendsen's. With one and two layers it was
within 0.25 m of it on both beaches, except single waves on Ting &
Kirby's beach with one layer (up to 0.65 m seaward). The onset of 6.27
for one layer (α = 0.35) broke 2.0 m early on Ting & Kirby's beach and
1.1 m early on Hansen & Svendsen's. The defaults with `persistence wave`
are now α = 0.6 with three or more layers and 0.5 with two; one layer
keeps 0.35 (bold rows), for the reason below.

With five and ten layers the waves broke early on both beaches, 0.1 to
0.4 m (five layers) and up to 0.8 m (ten layers, where the edge moved
from wave to wave) on Ting & Kirby's beach and 0.1 to 0.4 m on Hansen &
Svendsen's. With these layers the waves grew higher than measured before
they broke (17.5 cm against 16.5 cm on Ting & Kirby's beach) and met the
onset sooner. A higher onset does not cure it: with α = 0.7 and ten
layers the edge stayed at 5.47 to 6.27 m on Ting & Kirby's beach and
moved by 0.1 m on Hansen & Svendsen's. This remains open.

The first drop was quicker in the model than in the flume. Once the
columns turned hydrostatic the crest fell at once. With three layers the
height was 14.1 cm at 6.40 m (measured 16.2 cm, which the flume kept to
6.48 m before it fell by 3.5 cm in half a metre), and on Hansen &
Svendsen's beach 7.9 cm at 8.73 m (measured 8.5 cm). From 7 m on the
model and the flume lost height at the same rate.

**The three flume tests with one and two layers** (irregular waves on
barred and plane beaches, 6.14 and 6.27; rms and mean error of H_m0 in
cm):

| | one layer, α = 0.35 | one layer, α = 0.5 | two layers, α = 0.45 (6.27) | two layers, α = 0.5 |
|---|---|---|---|---|
| Battjes & Janssen, run 15 | 1.03 (+0.38) | 1.82 (+1.42) | 1.03 (+0.30) | 1.15 (+0.57) |
| Battjes & Janssen, run 13 | 0.51 (−0.29) | 0.90 (+0.51) | 0.49 (−0.21) | 0.50 (−0.04) |
| Boers 1B | 0.49 (+0.04) | 1.99 (+1.76) | 0.39 (−0.29) | 0.37 (+0.08) |

With two layers the onset of the two beaches changed the flume tests by
−0.02 to +0.12 cm rms. With one layer it made the waves of the flumes too
high, with mean errors of +0.5 to +1.8 cm. One layer cannot put the
breaking point of these regular spilling breakers and the heights of
these irregular waves right with one onset, and why was not found. It
keeps 0.35, since one layer is mostly used for irregular waves, and Ting
& Kirby's and Hansen & Svendsen's waves then break 2.0 and 1.1 m early
with one layer.

**The undertow.** Measured as Ting & Kirby did (u/√(gh) and z/h with h
the mean depth, still water plus set-up; `plot_undertow.py` used the
still-water depth before, so the numbers of 6.7 and 6.27 differ in their
normalisation), with ten layers on the measured bed the strongest
undertow below the trough was 2.1 times the measured one (x > 6.5 m), and
the profiles differed from the measured ones by 0.074 √(gh) rms. The mean
flow under the bores was sheared over the whole depth: onshore in the
upper third, offshore below with its largest value at 0.7 of the depth.
The measured undertow is nearly uniform below the trough just after
breaking and grows towards the bed further in. In the default set nothing
mixes momentum between the layers of the breaking columns, since the
breaking viscosity acts through the side faces only. Five layers give
the same picture (1.8 times).

![undertow on the measured bed](doc/figures/tk_undertow_bed.png)

*Undertow on the measured bed: the default set, the default set with the
k–ω closure, and a tenth of a third of the breaking viscosity between the
layers.*

Vertical mixing brings the undertow down to or below the measured
strength (strongest undertow below the trough relative to the measured
one, x > 6.5 m; rms difference of the profiles below the trough in
√(gh); edge and H after 7 m as above; turbulent kinetic energy at the
first and last station of Ting & Kirby's Fig. 7):

| run | undertow | rms | edge | H after 7 m: rms (mean) | (k/gh)^½ at 7.28 / 9.72 m |
|---|---|---|---|---|---|
| lab | 1 | | 6.40 m | | 0.038 / 0.065 |
| default, 10 layers | 2.11 | 0.074 | 5.62–6.42 m | 0.31 (−0.08) | |
| default, 5 layers | 1.82 | 0.074 | 6.00–6.32 m | 0.29 (−0.07) | |
| default with k–ω, 10 layers | 0.93 | 0.037 | 5.70–5.85 m | 0.70 (−0.60) | 0.029 / 0.014 |
| default with k–ω, 5 layers | 1.02 | 0.037 | 5.75–5.87 m | 0.68 (−0.60) | 0.030 / 0.015 |
| HFA alone with k–ω, 10 layers | 1.03 | 0.037 | 5.52–5.77 m | 1.87 (+1.76) | 0.040 / 0.044 |
| `verticalMixing 0.03`, 10 layers | 0.77 | 0.045 | 5.52–5.92 m | 0.69 (−0.56) | |
| `verticalMixing 0.1`, 10 layers | 0.48 | 0.042 | 5.47–5.77 m | 0.83 (−0.66) | |
| `verticalViscosity 0.01` (before 6.32), 10 layers | 0.38 | 0.044 | 5.42–5.85 m | 0.90 (−0.57) | |

The k–ω closure (`kOmegaLF`, no-slip bed with wall functions and no
quadratic friction, as in 6.7) halved the error of the profiles and gave
the measured strength with five layers (1.02) and 0.93 of it with ten.
Its turbulent kinetic energy in the inner surf zone was a quarter to a
half of the measured one in √k, and with the HFA alone (no breaking
viscosity) it was closer to the measured one but the heights were 1.8 cm
too high, as in 6.7. `verticalViscosity` is new: an eddy viscosity
M D √(gD) between the layers of the breaking columns, with M = 0.01 the
value that undertow models of the cross-shore circulation use
(Svendsen & Putrevu 1990). It made the undertow nearly uniform over the
depth and too weak.

Every kind of vertical mixing also moved the breaking point 0.3 to 0.5 m
seawards and took 0.6 cm from the heights after 7 m. Why was not found
here (6.32 found it). So the undertow needs vertical mixing, and the k–ω
closure supplies about the right amount, but no setting here gives the
measured undertow and the measured heights at the same time. 6.32 takes
this up.

### 6.32 The undertow: mixing that grows after breaking, and the roller

Two options of the breaking model bring Ting & Kirby's undertow below the
trough to 0.035–0.038 √(gh) rms with 2 to 10 layers (0.074 √(gh) with
the default set and five or ten layers), and with two and three layers
leave the breaking point and the surf-zone heights of 6.31 as they were.
One is an eddy viscosity between the layers that grows with the age of
the breaking front (`verticalViscosity`), the other the roller stress
(`rollerStress`), which gives the momentum that a breaking front loses to
the water above the trough. With five and ten layers the breaking point
still moved 0.14 and 0.29 m seawards and the heights after 7 m fell by
0.3 and 0.5 cm on Ting & Kirby's beach, while on Hansen & Svendsen's
beach the edge moved towards the measured point and the heights after
8.3 m came 0.06 to 0.11 cm closer. From 8.5 m on the undertow is about
half the measured one. Both options are off by default.

```
breaking
{
    model               hybrid;
    verticalViscosity   0.01;   // M of nu_v = M D sqrt(g D)
    rollerStress        1;      // R, 1 the momentum loss of a bore
}
```

**Why vertical mixing moved the breaking point.** With the k–ω closure of
6.31 the crests of five and ten layers travelled 1 to 7% faster between
4.6 and 5.6 m than in the default set (crest speed between gauges 0.2 m
apart, mean of ten periods; 1.12 against 1.07 √(gh) at 5.4 m with five
layers). Their front slopes were within 4% of the default set's, so
∂η/∂t on the front rose with the crest speed and met the onset
∂η/∂t > α√(gD) earlier, on average 0.36 m (five layers) and 0.26 m (ten
layers). The faster crests ran on a different mean flow. Without
vertical mixing the layers of the default set slide over each other, and
at 5.5 m the mean flow of the surface layer was offshore at 0.05 √(gh)
with five layers and 0.07 √(gh) with ten, against the crests. With
mixing the circulation of the surf zone, onshore near the surface and
offshore near the bed, reached the breaking point, and the surface flow
there was close to zero. The onset criterion measures the rise of the
surface in a fixed frame and so follows the current under the crest. In a
test build of the solver, mixing only beyond x = 6.8 m kept the edge
(five layers 5.95–6.25 m against 6.00–6.32 m, three layers unchanged),
and mixing of the wave-averaged flow alone (a running mean over 4 s)
moved it as far as mixing of the instantaneous flow. The mixing changed
the waves through the mean flow at the breaking point, not through the
bores.

**The turbulence grows after breaking.** Below the trough the measured
(k/gh)^½ was 0.038 at 7.28 m and 0.057 to 0.065 from 7.89 m on (Ting &
Kirby 1994, Fig. 7). The k–ω closure put its largest
value at the breaking point (0.058 at 6.0 m with ten layers) and had lost
two thirds of it at 9 m (figure below, b). `verticalViscosity` now grows
with the age a_f of the breaking front, the time since the wave over the
column started to break, as min(a_f/T*, 1) with T* = 5√(D/g), the
breaking age of Kennedy et al. (2000) (`Tstar`). At the breaking depth T*
is 0.7 s, about 1 m of travel, and the viscosity reached M D√(gD) at 7.4
to 7.7 m (c). The age travels with the steep front (phase 2 of
`persistence wave`). A column of the front takes the oldest age of itself
and of its neighbours on the front, a new front starts at zero, and
behind the crest a column keeps the age of the last front until the next
one arrives. The breaking age of the columns would not do, since there a
new breaker takes the age of the older breaking region next to it.

![turbulence and eddy viscosity](doc/figures/tk_roller.png)

*Ting & Kirby's beach: (a) wave height, (b) turbulent kinetic energy below
the trough (measured) and over the depth (k–ω), (c) vertical eddy
viscosity, time and depth means, h the mean depth. The dotted line marks
the measured breaking point.*

**Why the mixing alone made the undertow too weak.** With the grown
viscosity and M = 0.01, the value of undertow models (Svendsen & Putrevu
1990), the edge of five layers moved by 0.13 m only (5.97–6.07 m), but
the undertow below the trough was nearly uniform over the depth and half
the measured one (0.54). In a closed flume the mean flow below the trough
returns what the waves carry onshore above it. The measured undertow below
the trough carried 0.046 to 0.049 h√(gh) between 7.3 and 9.1 m, the
model's waves 0.022 to 0.035 h√(gh) (minus the depth integral of the mean
velocity at fixed σ). In the undertow models the rest is the mass flux of
the roller, the aerated water on the front of a broken wave that travels
with the wave, and the roller's shear stress drives the onshore flow at
the trough level (Svendsen 1984b, Deigaard & Fredsøe 1989). A hydrostatic
front has no roller, and the momentum it loses is taken from the whole
depth.
Without vertical mixing the upper layers carried an onshore mean flow of
0.15 to 0.21 √(gh) that stood in for the roller, too strong and over too
much of the depth.

**The roller stress.** `rollerStress R` gives that momentum to the water
above the trough. While a breaking front rises,

    τ/ρ = R ¾ g a² (∂η/∂t)/(D √(gD)),

with a the rise of the surface since the last trough, in the direction of
the front (−∇η). Over the passage of a bore of height H this adds up to
g H³/(4 D √(gD)), the momentum flux that the bore dissipates (R = 1). The
stress acts on the cells above the trough level (at least the surface
cell) that move slower than √(gD) along the front, as a force per unit
mass τ/h_r over their height h_r, and the same momentum is taken from the
whole column, so the depth-integrated momentum is unchanged. It grows
with the age of the front as the viscosity does, and the velocity it
gives the roller in one step is held below a tenth of √(gD). With the
stress on the surface layer alone, the ten-layer run on Hansen &
Svendsen's beach oscillated near the shoreline, where that layer is thin,
and the heights there grew to twice the measured ones.

**On Ting & Kirby's beach.** The undertow column is the strongest
undertow below the trough relative to the measured one (mean of the
stations after 6.5 m), next to the rms difference of the profiles there in
√(gh). The edge is the seaward edge of the breaking columns in the last
ten periods, and H after 7 m the rms (mean) error in cm, as in 6.31. The
k–ω rows have the closure of 6.31.

| run | undertow | rms | edge | H after 7 m | mean level, rms |
|---|---|---|---|---|---|
| lab | 1 | | 6.40 m | | |
| default, 2 layers | 0.94 | 0.038 | 6.15–6.40 m | 0.33 (+0.01) | 0.28 |
| default, 3 layers | 1.37 | 0.049 | 6.30–6.37 m | 0.37 (+0.01) | 0.30 |
| default, 5 layers | 1.82 | 0.074 | 6.00–6.32 m | 0.29 (−0.07) | 0.33 |
| default, 10 layers | 2.11 | 0.074 | 5.62–6.42 m | 0.31 (−0.08) | 0.36 |
| k–ω, 2 layers | 0.95 | 0.037 | 6.00–6.12 m | 0.33 (−0.17) | 0.27 |
| k–ω, 3 layers | 1.09 | 0.039 | 5.85–5.97 m | 0.58 (−0.49) | 0.24 |
| k–ω, 10 layers | 0.93 | 0.037 | 5.70–5.85 m | 0.70 (−0.60) | 0.22 |
| `verticalViscosity 0.01`, 5 layers | 0.54 | 0.043 | 5.97–6.07 m | 0.54 (−0.45) | 0.24 |
| **both, 2 layers** | 0.81 | 0.035 | 6.15–6.37 m | 0.32 (−0.03) | 0.28 |
| **both, 3 layers** | 0.96 | 0.037 | 6.32–6.37 m | 0.36 (−0.04) | 0.28 |
| **both, 5 layers** | 0.84 | 0.038 | 5.82–6.10 m | 0.50 (−0.40) | 0.24 |
| **both, 10 layers** | 0.76 | 0.038 | 5.45–5.90 m | 0.68 (−0.59) | 0.23 |
| `verticalViscosity 0.005`, R = 1, 5 layers | 1.27 | 0.045 | 5.82–6.12 m | 0.42 (−0.31) | 0.27 |
| `verticalViscosity 0.005`, R = 1, 10 layers | 1.13 | 0.042 | 5.42–5.92 m | 0.63 (−0.55) | 0.24 |

(both is `verticalViscosity 0.01; rollerStress 1;`, with α = 0.5 for two
layers and 0.6 for the others)

![undertow with the roller](doc/figures/tk_undertow_roller.png)

*Undertow on Ting & Kirby's beach: the default set, the grown vertical
viscosity alone, and the vertical viscosity with the roller stress.*

With both options the profiles had their largest offshore velocity at the
bed, as measured, and the onshore flow at the trough level, and the
factor of two of the default set with five and ten layers was gone. The
strength of the undertow changed along the beach, though, from 1.5 to
2.1 times the measured one at 6.67 m (strongest undertow), close to it at
7.28 m (0.98 to 1.13), 0.70 to 0.86 at 7.89 m and 0.38 to 0.62 from 8.49
m on, where the measured undertow keeps its strength. The model's waves
there carried 0.021 to 0.026 h√(gh) onshore and the measured undertow
returned 0.049 h√(gh) at 9.1 m. The roller's own mass flux, which the
stress does not supply, is missing. In the transition region (6.67 m) the
measured undertow was largest just below the trough and the model's at
the bed. With two and three layers the edge and the heights stayed as in
6.31. With five and ten layers these waves were 0.8 to 1.0 cm higher
than measured before they broke and met the onset between 5.4 and 6.1 m
once the opposing surface flow of the unmixed layers was gone. With
M = 0.005 the undertow was stronger (1.13 to 1.27) and the error larger
(0.042 to 0.045). The values 0.01 and 1 come from the undertow models and
the bore, not from a fit.

In the test build, with five layers, the mean velocity at fixed heights
(the flume's measure) was within 0.01 √(gh) of the mean at fixed σ (the
comparison's) from 0.4 h below the mean level down to the bed, and within
0.02 √(gh) near the trough. The rms differences of the table changed by
up to 0.005 √(gh) with it.

**On Hansen & Svendsen's beach** (as in 6.31, with the rms and mean error
of H after 8.3 m in cm).

| layers | edge | largest H, at | H after 8.3 m | both: edge | largest H, at | H after 8.3 m |
|---|---|---|---|---|---|---|
| lab | 8.22 m | 10.4, 8.22 m | | | | |
| 2 (α = 0.5) | 8.11–8.15 m | 10.0, 8.10 m | 0.77 (−0.23) | 8.11–8.13 m | 10.2, 8.10 m | 0.79 (−0.26) |
| 3 | 8.21–8.23 m | 10.2, 8.20 m | 0.62 (−0.13) | 8.21–8.23 m | 10.2, 8.10 m | 0.62 (−0.10) |
| 5 | 8.05–8.13 m | 10.1, 7.80 m | 0.72 (−0.37) | 8.09–8.11 m | 10.4, 8.10 m | 0.66 (−0.30) |
| 10 | 7.85–8.07 m | 9.8, 7.60 m | 0.83 (−0.48) | 8.03–8.07 m | 10.3, 7.80 m | 0.72 (−0.38) |

With two and three layers nothing changed on this beach. With five and
ten layers the waves broke closer to the measured point and kept more of
their height.

The age of the front and the surface at the last trough are written with
the fields (`breakingFrontAge`, `etaTrough`) and read at a restart, and
the age is passed across processor boundaries. A regression case (`tkr`,
the default set with both options on the short Ting & Kirby case) repeats
the continuous run to 4·10⁻¹¹ m after a restart and the serial run to
2·10⁻⁷ m on two processors. The other cases are unchanged.

So for the undertow the options are worth it with two and three layers,
where they cost nothing else, and with five and ten layers they trade the
undertow against 0.3 to 0.5 cm of surf-zone height on Ting & Kirby's
beach. Still open are the roller's mass flux in the inner surf zone,
the undertow of the transition region, and the early breaking of five
and ten layers (6.31), which the default set only hides through its
opposing surface flow.

### 6.33 The open points of the surf zone, tested: the crests of five and ten layers, a gradual hydrostatic front, a roller at the wave speed

The points that 6.31 and 6.32 left open were tested on Ting & Kirby's
beach (measured bed, default set, α = 0.6). None of the changes tested
went into the solver.

**The higher waves of five and ten layers are not a grid effect.** With
Δx = 1.25 cm instead of 2.5 cm, five layers reached 17.3 cm at 5.49 m on
both grids (measured 16.0 cm) and their largest H was 17.3 cm at 5.60 m
(17.5 cm at 5.80 m on the 2.5 cm grid). Three layers reached 16.7 cm at
5.40 m (16.6 cm at 5.50 m). The finer grid moved the edge of five layers
0.3 m seawards (5.67–5.99 m against 6.00–6.32 m) and that of three
layers 0.1 m (6.17–6.29 m against 6.30–6.37 m). The excess is in the
crests. Between 2.5 and 5.5 m the crests of three to ten layers were 0.4
to 1.8 cm higher than measured, and their troughs were within 0.2 cm of
the measured ones. Every number of layers shoaled more than the flume.
Over the seven stations before 5 m the mean H was 12.7 cm measured,
13.0 cm with one layer, 13.3 cm with two, 13.4 cm with three and 13.6 cm
with five and ten (13.5 and 13.6 cm for three and five layers on the
finer grid). The measured heights on the slope also changed from station
to station (11.6 cm at 1.50 m, between 12.4 cm at 0.51 m and 13.0 cm at
2.49 m), which the steady waves of the model did not do, so these data
cannot tell whether the crests of the flume lost height or those of the
model gained it. The higher crests of five and ten layers also rose
faster at their front, and the onset came early with every α tested
(6.31).

![open points of the surf zone](doc/figures/tk_open.png)

*Ting & Kirby's beach: (a) crest and trough before breaking, (b) wave
height with Δx = 2.5 and 1.25 cm, (c) wave height with a hydrostatic
front that grows after the onset (test build). The dotted line marks the
measured breaking point.*

**A hydrostatic front that grows after the onset.** In a test build the
vertical mobility of the hydrostatic front grew with the age a_f of the
breaking front, from 1 to the factor 1000 as 1000^min(a_f/T_h, 1), so
that the crest kept some non-hydrostatic support after the onset. With
three layers and T_h = √(D/g) the height at 6.40 m was 15.4 cm (14.1 cm
without, measured 16.2 cm) at the same breaking point (6.30–6.32 m),
and the heights after 7 m were unchanged (0.38 cm rms). With
T_h = 2√(D/g) the edge moved 0.1 m seawards (6.20–6.22 m). With five
layers and T_h = √(D/g) the edge moved 0.2 m seawards (5.82–6.05 m) and
the mean error after 7 m went from −0.07 to −0.29 cm. With the options
of 6.32 the undertow of three and five layers changed by 0.04 to 0.06 of
the measured one at 6.67 m and by 0.01 or less at the other stations. On
Hansen & Svendsen's beach three layers kept their edge (8.21–8.23 m) and
their height at 8.73 m (8.0 cm against 7.9 cm, measured 8.5 cm). Like
the mixing of 6.32, the slower front moved the breaking point through
the mean flow at the onset, and it was not kept.

**A roller carried at the wave speed.** Between 7 and 10 m the fronts
of three layers rose from trough to crest in 0.14 to 0.18 s, so a front
was 1.7 to 3.0 H long and the water above the trough on it covered 0.8
to 1.5 H². That is about the roller area of 0.9 H² (Svendsen 1984a) with
which Svendsen (1984b) obtained the roller's mass flux. In a test build this water was
carried along the front at √(gD), grown with the age of the front as the
roller stress is, and the column as a whole gave the momentum
(`verticalViscosity 0.01`, three layers). The mean velocity below
z/h = −0.25, averaged over the five stations from 7.28 to 9.72 m, became
1.7 times the measured one (0.61 times with the options of 6.32), the
heights after 7 m were 2.0 cm too low (2.30 cm rms against 0.36 cm), and
the mean level was 0.63 cm rms (0.28 cm). Bringing the water above the
trough from its own velocity to √(gD) asks the column for several times
the momentum g H³/(4 D c) that the bore loses (6.32), and taken from the
water under the crest that momentum damped the waves. The roller's mass
flux needs a roller with its own mass and momentum flux, as the surface
roller of Boussinesq models has (Schäffer et al. 1993), and not a
redistribution of the momentum of the column. 6.34 adds its mass flux.

So the three points stay open. For spilling breakers two and three
layers with the onset of 6.31, and the options of 6.32 for the undertow,
remain the set that puts the breaking point, the heights and the
undertow near the measured ones.

### 6.34 The mass flux of the roller

In the undertow models the undertow returns the mass flux of the waves and
that of the roller, the aerated water on the front of a broken wave that
travels with it (Svendsen 1984b). The hydrostatic front carries the first
and not the second, and the column cannot give the roller its momentum
without damping the waves (6.33). `rollerFlux` adds the mass flux of the
roller alone.

```
breaking
{
    verticalViscosity 0.01;
    rollerStress      1;
    rollerFlux        0.9;  // A: A H^2 of roller per wave (Svendsen 1984a)
    rollerTime        50;   // running mean over rollerTime sqrt(D/g)
}
```

While a breaking front rises by a above the last trough, the roller passes
the column at the rate A 2a ∂η/∂t along the front, A H² per wave, grown
with the age of the front as the roller stress is (T* = 5√(D/g)). Svendsen
(1984a) put the roller area at 0.9 H², and the water above the trough on the
fronts of the model covers 0.8 to 1.5 H² (6.33). Each column keeps the
running mean of the flux over 50√(D/g), about 2.5 periods at 9 m, and the
surface layer carries it as a volume flux through the faces between
surface cells (`phiRoller`, written as `rollerFlux`). The flux enters the
continuity of the cells and the free surface, the flux that convects the
momentum and the scalars, but not the face velocity of the resolved flow,
and the water column returns it. The momentum of the roller stays with the
bore, whose set-up was within 0.3 cm of the measured one, and the shear
stress at the trough level comes from the roller stress. In the
three-layer run the roller flux was 0.021 to 0.023 h√(gh) at 7.50 and
7.88 m and 0.012 to 0.015 h√(gh) from 8.49 to 9.72 m, within 20% of
Svendsen's 0.9 H²/T at the local H, and it grew over the metre after the
breaking point with the age of the front.

**On Ting & Kirby's beach** (both: `verticalViscosity 0.01; rollerStress
1;`, α = 0.5 with two layers and 0.6 with the others; the undertow
columns as in 6.32, after 6.5 m and below z/h = −0.25, with the mean
difference model minus measured, positive where the model's undertow is
weaker; the other columns as in 6.31):

| run | undertow | rms [√(gh)] | mean [√(gh)] | edge | H after 7 m | mean level, rms |
|---|---|---|---|---|---|---|
| both, 2 layers | 0.81 | 0.035 | +0.021 | 6.15–6.37 m | 0.32 (−0.03) | 0.28 |
| **with `rollerFlux 0.9`** | 0.98 | 0.027 | +0.006 | 6.20–6.40 m | 0.36 (−0.00) | 0.29 |
| both, 3 layers | 0.96 | 0.037 | +0.016 | 6.32–6.37 m | 0.36 (−0.04) | 0.28 |
| **with `rollerFlux 0.9`** | 1.13 | 0.031 | +0.002 | 6.32–6.37 m | 0.39 (−0.02) | 0.28 |
| both, 5 layers | 0.84 | 0.038 | +0.022 | 5.82–6.10 m | 0.50 (−0.40) | 0.24 |
| **with `rollerFlux 0.9`** | 1.04 | 0.032 | +0.007 | 5.92–6.12 m | 0.47 (−0.36) | 0.25 |
| both, 10 layers | 0.76 | 0.038 | +0.025 | 5.45–5.90 m | 0.68 (−0.59) | 0.23 |
| **with `rollerFlux 0.9`** | 0.93 | 0.032 | +0.011 | 5.55–5.90 m | 0.68 (−0.59) | 0.23 |

Mean velocity below z/h = −0.25 relative to the measured one, station by
station:

| x | 6.67 m | 7.28 m | 7.88 m | 8.49 m | 9.11 m | 9.72 m |
|---|---|---|---|---|---|---|
| both, 3 layers | 1.69 | 0.81 | 0.82 | 0.44 | 0.57 | 0.42 |
| with `rollerFlux 0.9` | 1.89 | 1.11 | 1.17 | 0.64 | 0.76 | 0.59 |
| both, 10 layers | 1.35 | 0.68 | 0.66 | 0.35 | 0.46 | 0.36 |
| with `rollerFlux 0.9` | 1.79 | 1.01 | 0.93 | 0.51 | 0.60 | 0.48 |

![undertow with the roller flux](doc/figures/tk_undertow_rollerflux.png)

*Undertow on Ting & Kirby's beach: the default set, the vertical
viscosity and roller stress of 6.32, and these with the mass flux of the
roller.*

The mass flux of the roller brought the mean undertow below the trough
from +0.016 to +0.025 √(gh) weaker than measured to +0.002 to
+0.011 √(gh), and the rms difference of the profiles from 0.035–0.038 to
0.027–0.032 √(gh), with 2 to 10 layers. At 7.28 and 7.88 m the undertow
now has its measured strength (0.93 to 1.17 of it, before 0.66 to 0.82),
and from 8.49 m on 0.48 to 0.76 of it (before 0.35 to 0.57). The heights
after 7 m changed by 0.04 cm or less on average, the edge by up to 0.1 m
and the mean level by up to 0.01 cm rms. On Hansen & Svendsen's beach the
edges stayed (8.11–8.13, 8.21–8.23, 8.09–8.11 and 8.03–8.05 m with 2, 3,
5 and 10 layers) and the heights after 8.3 m came 0.01 to 0.08 cm rms
closer (0.77, 0.61, 0.62 and 0.64 cm). The transition region got worse: at
6.67 m, 0.27 m after the measured breaking point, the undertow was already
1.35 to 1.69 times the measured one and became 1.66 to 1.89 times. The
roller flux is small there, but the column returns the flux of the roller
that grows between 6.7 and 7.9 m over that whole stretch. From 8.49 m on
the undertow is still a quarter to a half weaker than measured. Below the
trough the three-layer run returned 0.052 and 0.053 h√(gh) at 7.28 and
7.88 m (0.038 and 0.037 without the roller flux) and 0.033 to
0.046 h√(gh) from 8.49 m on (0.024 to 0.033), the flume 0.046 h√(gh) at
the first two stations and 0.050 to 0.067 h√(gh) at the last three. The
roller area of Svendsen was kept rather than fitted.

A regression case (`tkq`, `tkr` with `rollerFlux 0.9`) repeats the
continuous run to 2·10⁻¹¹ m after a restart (the running mean is written
with the fields as `rollerFlux` and read at a restart) and the serial run
to 2·10⁻⁷ m on two processors. The other cases are unchanged.

For the undertow, `verticalViscosity 0.01; rollerStress 1; rollerFlux
0.9;` is now the set with the smallest error of the undertow. With two and
three layers it keeps the breaking point and the heights of the default
set, and with five and ten layers it shares the early breaking of 6.32. It
was tested on these two beaches with regular waves only (6.37 adds random
waves on a third beach), and the options stay off by default.

### 6.36 The momentum flux of the roller

The mass flux of the roller (6.34) brought the undertow of the inner surf
zone toward its measured strength but left that of the transition region,
0.27 m after the measured breaking point at 6.67 m, 1.7 to 1.9 times the
measured one. In the undertow models the roller stores the momentum the
wave loses at the breaking point and gives it to the mean flow further on,
which delays the forcing of the transition region (Svendsen 1984a; Schäffer
et al. 1993). In 6.34 the convecting flux carried the water of the roller
with the velocity of the surface cell; a roller moves at the wave speed.

```
breaking
{
    verticalViscosity 0.01;
    rollerStress      1;
    rollerFlux        0.9;
    rollerMomentum    1;     // delta (c - u)^2, Schäffer et al. (1993)
}
```

While a breaking front rises, the roller passes the column at the rate q
(6.34) and is δ = q/c thick, c = √(gD). Its momentum flux relative to the
water under it is δ(c − u)² = q(c − u)²/c (Schäffer et al. 1993), with u
the velocity of the surface cell along the front at that moment. Each
column keeps the running mean of this flux over the time of the roller
flux, 50√(D/g), and its divergence along the front, times
`rollerMomentum`, acts on the surface layer (through the face fluxes of the
roller, `fvc::div(phiRoller, ...)`). `rollerMomentumForm mean` takes
Q(c − ū) instead, ū the running mean of the velocity of the surface cell:
the roller term ρc²A/L of the radiation stress of Svendsen (1984a), less
what the convecting flux carries, Q ū. The running mean is written with the
fields as `rollerMomentum` and read at a restart.

**On Ting & Kirby's beach** (6.34 with `rollerMomentum`; the undertow
below the trough after 6.5 m as in 6.34, the ratios of the mean velocity
below z/h = −0.25 to the measured one; the heights after 7 m and the mean
level as in 6.31):

| run | rms [√(gh)] | mean [√(gh)] | 6.67 m | 7.28 m | 7.88 m | 8.49 m | 9.11 m | 9.72 m | edge | H after 7 m | mean level, rms |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 layers, `rollerFlux 0.9` (6.34) | 0.031 | +0.002 | 1.89 | 1.11 | 1.17 | 0.64 | 0.76 | 0.59 | 6.32–6.37 m | 0.39 (−0.02) | 0.28 |
| **with `rollerMomentum 1`** | 0.022 | +0.002 | 1.49 | 1.02 | 1.27 | 0.71 | 0.88 | 0.63 | 6.35–6.62 m | 0.49 (+0.13) | 0.33 |
| with `rollerMomentum 2` | 0.017 | +0.001 | 1.03 | 0.97 | 1.33 | 0.84 | 1.06 | 0.73 | 6.12–7.05 m | 0.60 (+0.32) | 0.40 |
| with `rollerMomentumForm mean` | 0.020 | −0.002 | 0.92 | 0.88 | 1.24 | 0.99 | 1.27 | 0.85 | 6.17–7.07 m | 1.19 (+0.86) | 0.45 |
| 10 layers, `rollerFlux 0.9` (6.34) | 0.032 | +0.011 | 1.79 | 1.01 | 0.93 | 0.51 | 0.60 | 0.48 | 5.55–5.90 m | 0.68 (−0.59) | 0.23 |
| **with `rollerMomentum 1`** | 0.026 | +0.011 | 1.47 | 1.01 | 0.97 | 0.52 | 0.67 | 0.51 | 5.45–5.80 m | 0.80 (−0.72) | 0.24 |

![undertow with the momentum of the roller](doc/figures/tk_undertow_rollermomentum.png)

*Undertow on Ting & Kirby's beach with three layers: the mass flux of the
roller (6.34), with its momentum flux relative to the water under it
(Schäffer et al. 1993) once and twice, and with Svendsen's ρc²A/L.*

With the momentum flux of the roller the undertow at 6.67 m fell from 1.89
to 1.49 times the measured one with three layers and from 1.79 to 1.47
with ten, and the rms difference of the profile there from 0.054 to 0.030
and from 0.042 to 0.024 √(gh). The rms difference of all the profiles
below the trough fell from 0.031 to 0.022 √(gh) (three layers) and from
0.032 to 0.026 √(gh) (ten). From 7.28 m on the ratios changed by 0.12 or
less, and from 8.49 m on the undertow is still 0.63 to 0.88 of the
measured one with three layers and 0.51 to 0.67 with ten.

With three layers the term also changed the breaking. Without it the
waves lost height at once after the breaking point, to 14.4 and 13.5 cm at
6.40 and 6.60 m against a measured 16.1 and 15.3 cm; with it they kept
16.7 and 15.1 cm, and at the three measured points from 6.0 to 7.0 m the
rms difference of the heights fell from 1.64 to 0.35 cm. After 7.5 m the
heights came 0.1 to 0.3 cm higher than without the term (1.3 cm above the
measured height at 7.5 m), and the breaking point moved by up to 0.27 m
from wave to wave. The set-up
rose 0.35 cm from 6.4 to 8.0 m and 1.07 cm from 8.0 to 10.0 m, against a
measured 0.51 and 0.53 cm (0.62 and 0.86 cm without the term): the
roller delays it, as in the undertow models, but too much further in. With
ten layers, which break 0.6 to 0.9 m early (6.31), the term changed the
heights by 0.1 cm or less on average after 7 m.

The relative flux was 0.49 to 0.66 of Q c at the six stations: with three
layers the surface cell under a rising front moved at 0.2 to 0.3 c along
it. Twice the term brought 6.67 m to 1.03 times the measured undertow and
all the profiles to 0.017 √(gh), but moved the breaking point by 0.9 m
from wave to wave and raised the heights after 7 m by 0.3 cm. Svendsen's
ρc²A/L takes the whole Q c and subtracts a mean surface velocity that is
offshore in the transition region, about twice the relative flux. Its
offshore push in the surface layer where the roller grows, between 6.0 and
7.3 m, drove an offshore surface current of 0.10 to 0.15 m/s there
(0.05 m/s offshore to 0.07 m/s onshore without the term), against which
the waves grew to 17–18 cm and broke later, and the heights after 7 m
came 0.9 cm high. Its ratio of 0.92 at 6.67 m comes with that current.

A first version replaced U by c n in the whole convection of the roller
flux, so that it also removed the product of the mean roller flux with the
wave velocity. With three layers and M = 1 it gave nearly the same as the
form `mean`: 0.92, 0.88, 1.30, 1.00, 1.24 and 0.82 of the measured
undertow at the six stations, the breaking point moving between 6.17 and
7.07 m, the heights after 7 m 1.27 cm rms from the measured ones (+0.90 cm
on average) and the mean level 0.45 cm rms. With M = 0.5 it gave 1.56,
1.03, 1.28, 0.71, 0.87 and 0.63, the breaking point between 6.37 and
6.60 m, the heights 0.51 cm rms (+0.14 cm) and the mean level 0.32 cm. The
change of the waves came from the mean force and not from the oscillating
part, and this version was replaced by the two forms above.

The regression case `tkm` (`tkq` with `rollerMomentum 1`) repeats the
continuous run to 4·10⁻¹¹ m after a restart and the serial run to
2·10⁻⁷ m on two processors; the other 29 cases are unchanged. The term is
off by default. With the undertow set of 6.34 it is the version that
fits the transition region and the breaking heights of three layers best
without upsetting the waves. It was set on Ting & Kirby's beach with
regular waves, and 6.37 tests it with random waves on another beach.

### 6.35 Turbulence of stems and stones: a canopy closure, the 3D porous block of Lara et al. (2012), and breaking over a submerged breakwater

Sections 5.12 and 6.20 had the drag and inertia of stems and rubble but
no turbulence made by them. With a k–ε or k–ω model the solver now adds
the turbulence of the stems and of the pores to the k and ε (or ω)
equations (section 3, `Cfk` and `Cfe` of a vegetation region, `turbulence`
of a porosity region). Three tests follow, a channel flow through
submerged stems, the 3D porous block that 6.20 left out, and the
breakwater of 6.20 again.

**Open-channel flow through submerged stems** (Shimizu & Tsujimoto 1994;
Ma et al. 2013, section 5). Wooden cylinders of 1 mm, λ = 0.1 cm⁻¹
frontal area per volume, 4.1 cm high, C_D = 1.2, in 6.31 cm (R31) and
7.47 cm (R32) of water, with depth-averaged velocities u₀ of 11.21 and
13.87 cm/s and energy slopes of 1.63·10⁻³ and 2.13·10⁻³. A periodic
column of 16 cells of 2 cm and 50 layers, the k–ε model of OpenFOAM, wall
functions at the bed and 180 s to a steady state (`validation/canopy.py`,
1–2 min a run). The measured profiles and the NHWAVE curves are read from
Figs. 1 and 4 of Ma et al. (2013).

Driven by g S with the reported slope and C_fε = 1.85, R31 and R32
reached depth-averaged velocities of 8.28 and 11.64 cm/s instead of 11.21
and 13.87 cm/s. The measured profiles do not
balance that slope. The measured stress at the top of the canopy,
0.058 u₀², equals g S (h − h_v) only for S ≈ 3.4·10⁻³, and the drag
½ C_D λ u² of the measured velocities in the canopy needs about the same.
The runs are therefore driven to the measured u₀ (`meanVelocityForce`),
which the agreement of the NHWAVE profiles with the data implies Ma et al.
did as well, and the pressure gradient this takes is reported as a slope.

| run | closure | slope needed [10⁻³] | rms of u/u₀ (mean) | rms of −u′w′/u₀² (mean) | peak of −u′w′/u₀² (measured) |
|---|---|---|---|---|---|
| R31 | k–ε, C_fε = 1.85 | 2.97 | 0.081 (−0.066) | 0.0067 (−0.0038) | 0.049 (0.058) |
| R31 | k–ε, C_fε = 1.33 | 4.42 | 0.255 (−0.078) | 0.0166 (+0.0155) | 0.074 |
| R31 | k–ε, no canopy terms | 4.06 | 0.208 (−0.070) | 0.0105 (+0.0094) | 0.068 |
| R31 | k–ω SST, C_fε = 1.85 | 3.03 | 0.084 (−0.065) | 0.0063 (−0.0035) | 0.050 |
| R31 | NHWAVE, C_fε = 1.28 | | 0.049 | 0.0044 | |
| R32 | k–ε, C_fε = 1.85 | 3.02 | 0.083 (−0.061) | 0.0087 (+0.0076) | 0.050 (0.046) |
| R32 | k–ε, C_fε = 1.33 | 4.91 | 0.259 (−0.069) | 0.0324 (+0.0304) | 0.082 |
| R32 | k–ε, no canopy terms | 4.52 | 0.227 (−0.065) | 0.0267 (+0.0248) | 0.076 |
| R32 | k–ω SST, C_fε = 1.85 | 3.04 | 0.085 (−0.061) | 0.0089 (+0.0076) | 0.051 |
| R32 | NHWAVE, C_fε = 1.33 | | 0.154 | 0.0054 | |

![canopy channel](doc/figures/canopy_channel.png)

*Mean velocity and Reynolds stress through submerged stems, runs R31 and
R32 of Shimizu & Tsujimoto (1994). Circles: measured. Dashed: NHWAVE (Ma
et al. 2013). Horizontal line: top of the canopy.*

With C_fε = 1.33, the value of López & García (2001) that Ma et al. used,
the eddy viscosity reached 7.8·10⁻⁴ m²/s (NHWAVE 1.4·10⁻⁴ m²/s), the
velocity profile came out nearly uniform and the stress 1.3 to 1.8 times
the measured one, worse than without canopy terms. In a uniform canopy
the two sources balance only for C_fε = C₂ C_fk = 1.92. With a smaller
ratio k grows until diffusion carries it out of the canopy, with a larger
one it dies away. Over C_fε = 1.33 to 2.3, R31 fitted best at 1.8 (rms
0.106 u₀ and 0.0044 u₀²) and R32 at 1.92 (0.081 u₀ and 0.0045 u₀²). At
2.05 the turbulence of the canopy died out and the peak stress fell to
0.012–0.017 u₀². 1.85 is the default. The velocity errors are mostly the
mean offset. The measured profiles average 1.066 u₀ over the depth, and
the rms difference about that offset is 0.047 u₀ (R31) and 0.056 u₀
(R32). Ma et al. used the nonlinear k–ε model of Lin & Liu (1998), which
fitted with 1.28 and 1.33, and OpenFOAM's linear model needs the larger
value. k–ω SST, with the sources converted to ω, came within 0.003 u₀ and
0.0005 u₀² of k–ε. Even with the canopy terms the runs needed 1.8 (R31)
and 1.4 (R32) times the reported slope.

All the closures and coefficients that were run (the same columns, 180 s
each; slope as above, ν_t the largest eddy viscosity of the column):

| run | closure | slope needed [10⁻³] | rms of u/u₀ (mean) | rms of −u′w′/u₀² (mean) | peak of −u′w′/u₀² | ν_t [m²/s] |
|---|---|---|---|---|---|---|
| R31 | k–ε, no canopy terms | 4.06 | 0.208 (−0.070) | 0.0105 (+0.0094) | 0.068 | 4.7·10⁻⁴ |
| R31 | C_fε = 1.33 | 4.42 | 0.255 (−0.078) | 0.0166 (+0.0155) | 0.074 | 7.8·10⁻⁴ |
| R31 | C_fε = 1.6 | 4.09 | 0.210 (−0.073) | 0.0115 (+0.0105) | 0.068 | 4.7·10⁻⁴ |
| R31 | C_fε = 1.8 | 3.32 | 0.106 (−0.067) | 0.0044 (+0.0003) | 0.055 | 1.9·10⁻⁴ |
| R31 | **C_fε = 1.85** | 2.97 | 0.081 (−0.066) | 0.0067 (−0.0038) | 0.049 | 1.3·10⁻⁴ |
| R31 | C_fε = 1.92 | 2.41 | 0.129 (−0.064) | 0.0128 (−0.0101) | 0.040 | 8.4·10⁻⁵ |
| R31 | C_fε = 2.05 | 1.74 | 0.322 (−0.069) | 0.0289 (−0.0233) | 0.012 | 2.3·10⁻⁵ |
| R31 | C_fε = 2.3 | 1.69 | 0.339 (−0.069) | 0.0298 (−0.0239) | 0.011 | 2.3·10⁻⁵ |
| R31 | C_fk = 0.07, C_fε = 0.16 (Shimizu & Tsujimoto) | 3.75 | 0.161 (−0.066) | 0.0065 (+0.0049) | 0.063 | 3.3·10⁻⁴ |
| R31 | k–ω SST, C_fε = 1.85 | 3.03 | 0.084 (−0.065) | 0.0063 (−0.0035) | 0.050 | 1.3·10⁻⁴ |
| R31 | `kOmegaLF`, C_fε = 1.85 | 0.98 | 0.591 (−0.114) | 0.0323 (−0.0270) | 0.000 | 6.0·10⁻⁷ |
| R31 | C_fε = 1.85, driven by g S (8.28 cm/s) | 1.63 | 0.351 (−0.334) | 0.0175 (−0.0143) | 0.027 | 9.8·10⁻⁵ |
| R32 | k–ε, no canopy terms | 4.52 | 0.227 (−0.065) | 0.0267 (+0.0248) | 0.076 | 7.1·10⁻⁴ |
| R32 | C_fε = 1.33 | 4.91 | 0.259 (−0.069) | 0.0324 (+0.0304) | 0.082 | 9.2·10⁻⁴ |
| R32 | C_fε = 1.6 | 4.30 | 0.201 (−0.066) | 0.0243 (+0.0227) | 0.072 | 5.6·10⁻⁴ |
| R32 | C_fε = 1.8 | 3.36 | 0.109 (−0.062) | 0.0126 (+0.0115) | 0.056 | 2.8·10⁻⁴ |
| R32 | **C_fε = 1.85** | 3.02 | 0.083 (−0.061) | 0.0087 (+0.0076) | 0.050 | 2.3·10⁻⁴ |
| R32 | C_fε = 1.92 | 2.48 | 0.081 (−0.058) | 0.0045 (+0.0016) | 0.041 | 1.6·10⁻⁴ |
| R32 | C_fε = 2.05 | 1.67 | 0.201 (−0.047) | 0.0150 (−0.0109) | 0.017 | 1.1·10⁻⁴ |
| R32 | C_fε = 2.3 | 1.68 | 0.261 (−0.056) | 0.0209 (−0.0152) | 0.014 | 7.9·10⁻⁵ |
| R32 | C_fk = 0.07, C_fε = 0.16 (Shimizu & Tsujimoto) | 4.15 | 0.188 (−0.063) | 0.0219 (+0.0202) | 0.069 | 5.4·10⁻⁴ |
| R32 | k–ω SST, C_fε = 1.85 | 3.04 | 0.085 (−0.061) | 0.0089 (+0.0076) | 0.051 | 2.0·10⁻⁴ |
| R32 | `kOmegaLF`, C_fε = 1.85 | 2.88 | 0.071 (−0.055) | 0.0069 (+0.0051) | 0.048 | 2.0·10⁻⁴ |
| R32 | C_fε = 1.85, driven by g S (11.64 cm/s) | 2.13 | 0.249 (−0.226) | 0.0048 (−0.0003) | 0.035 | 1.9·10⁻⁴ |

The measured peak of −u′w′/u₀² is 0.058 (R31) and 0.046 (R32). The
stabilised k–ω model `kOmegaLF` (Larsen & Fuhrman 2018), which limits the
eddy viscosity where the strain exceeds the rotation, lost the turbulence
of the canopy in R31 (ν_t 6·10⁻⁷ m²/s, a laminar profile) and gave the
closest profiles of all in R32 (0.071 u₀ and 0.0069 u₀²): its limiter
decides between the two, and it is not a closure for canopy flows. The
coefficients of Shimizu & Tsujimoto (C_fk = 0.07, C_fε = 0.16, ratio 2.3)
gave a velocity error of 0.16 to 0.19 u₀, between those of 1.33 and 1.85.
Driven by the reported slope, the flow was 26% (R31) and 16% (R32) slower
than measured, and the stress at the top of the canopy, which then
balances g S (h − h_v), came out at 0.027 and 0.035 u₀² against the
measured 0.058 and 0.046 u₀².

**A solitary wave at a porous block in a basin** (Lara et al. 2012; Ma et
al. 2014, section 5.2). A basin of 17.8 × 8.6 m with 0.4 m of water and a
flat bed. A block of rubble 0.5 m wide and 4.0 m long (n = 0.51, D50 =
15 mm, α = 200, β = 1.1) stands against one side wall with its seaward
face 10.5 m from the paddle and reaches above the water. A solitary wave
of 9 cm. Ma et al. used columns of 2 cm and ten layers (3.8 million
cells, 352 CPU hours). Here columns of 5 cm and four layers (245 000
cells), 25 min on two cores for 17.5 s, the exact solitary wave placed in
the basin with its crest at x = 3 m, walls on all sides
(`validation/lara_block.py`). The gauge records are read from Figs. 4 and
5 of Ma et al. (2014). Their Fig. 3 is a raster image. The gauge circles,
located by image processing, lie within 3 cm of a 0.5 m grid, which is
taken as the layout. One time shift puts the crest at gauge 1 at its
measured time.

Gauge 15 is drawn at x = 9.5 m, beside gauges 3 and 4, but its measured
crest and the NHWAVE crest arrive 0.64 s after theirs. At the speed of the
wave that is 1.4 m further on, and the comparison uses x = 11.0 m. Its
second crest still comes 1.6 s earlier than the measured one and the
NHWAVE one, so the position of that gauge remains uncertain.

| gauge | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| rms, t < 9 s: NHFOAM [cm] | 0.52 | 0.46 | 0.67 | 0.52 | 0.50 | 0.32 | 0.15 | 0.21 | 0.57 | 0.57 | 0.42 | 0.16 | 0.19 | 0.41 | 0.51 |
| NHWAVE [cm] | 0.27 | 0.50 | 0.32 | 0.53 | 0.38 | 0.59 | 0.29 | 0.22 | 0.66 | 0.56 | 0.45 | 0.56 | 0.42 | 0.84 | 0.30 |
| rms, 0–20 s: NHFOAM [cm] | 1.40 | 0.55 | 0.59 | 0.71 | 0.88 | 1.24 | 1.49 | 1.12 | 0.79 | 1.10 | 0.98 | 0.90 | 1.22 | 1.45 | 2.25 |
| NHWAVE [cm] | 1.30 | 0.54 | 0.38 | 0.68 | 0.80 | 1.14 | 1.24 | 0.93 | 0.58 | 0.63 | 0.70 | 0.87 | 1.03 | 1.39 | 1.40 |

![porous block](doc/figures/lara_block.png)

*Surface elevation at the 15 gauges (x, y in m) around the porous block of
Lara et al. (2012). Black: measured. Dashed: NHWAVE (Ma et al. 2014).
Blue: NHFOAM with k–ε and the turbulence of the pores.*

Over the first passage of the wave (t < 9 s) the mean rms difference was
0.41 cm (NHWAVE 0.46 cm), and NHFOAM was closer to the measurement at 10
of the 15 gauges. The crest in front of the block (gauge 5, 10.15 cm) and
beside its end (gauge 6, 8.68 cm against 8.58 cm) came out within 0.1 cm.
Over the whole 20 s the mean was 1.11 cm (NHWAVE 0.91 cm). The waves
reflected by the end wall arrive at gauges 1, 7 and 14 0.66, 0.60 and
0.31 s before the measured ones, as in NHWAVE (within 0.04 s), the phase
lag that Ma et al. and Higuera et al. (2014) put down to the geometry and
the positions in the basin. Behind the block the highest crests, those near 12–13 s, came
out 0.6 to 1.6 cm (10–19%) above the measured ones and 0.2 to 1.0 cm above
NHWAVE (gauges 7–11 and 13). The same run without a turbulence model
differed from the k–ε run by at most 1.1 mm at any gauge, so the turbulence
of the pores changes the flow in the block, not the waves around it.

**Breaking over a submerged breakwater** (Hieu & Tanimoto 2006; 6.20).
The flume of 6.20 (H = 9.2 cm, T = 1.6 s, h = 0.376 m, a rubble
breakwater 0.33 m high with 4.6 cm of water over its crest, Δx = 2 cm),
run with the breaking options and turbulence models of the solver
(`validation/breakwater.py`, 9 min a run with ten layers). Behind the
breakwater (x/L > 0.3) the measured height is 0.752 H_i, and NHWAVE had 0.678.

| run | rms of H/H_i (mean) | H/H_i behind | mean rms at the six gauges [mm] |
|---|---|---|---|
| `persistence wave` (the default), 10 layers | 0.080 (−0.051) | 0.587 | 16.9 |
| the default with k–ω and the turbulence of the pores | 0.083 (−0.053) | 0.581 | 16.9 |
| `persistence threshold` (the set of 6.7) | 0.061 (−0.006) | 0.660 | 17.6 |
| `persistence crest` (SWASH's rule) | 0.054 (−0.020) | 0.646 | 17.5 |
| `model HFA`, `persistence crest` | 0.059 (−0.029) | 0.631 | 17.4 |
| `persistence crest`, blended convection (6.26) | 0.057 (−0.024) | 0.638 | 17.5 |
| `persistence crest`, 20 layers | 0.090 (+0.038) | 0.739 | 18.5 |
| no breaking model | 0.076 (+0.011) | 0.680 | 17.5 |
| k–ω and the turbulence of the pores, no breaking model | 0.076 (+0.010) | 0.678 | 17.5 |
| `onset kinematic` | 0.505 (−0.496) | 0.209 | 20.0 |
| NHWAVE (40 layers) | 0.060 | 0.678 | |

![breakwater](doc/figures/breakwater_breaking.png)

*Wave height along the flume of Hieu & Tanimoto (2006) with breaking
options and turbulence models. Circles: measured. Dashed: NHWAVE (Ma et
al. 2014). Grey: position of the breakwater.*

All runs put the height over the crest at 1.30–1.36 H_i (measured 1.31 to
1.34) and fit the gauges equally well. The mean of about 17 mm comes from
the two gauges of 6.20 that are 0.29 s out of phase. They differ behind
the crest. The default keeps a broken wave hydrostatic from its front to
the next one (`persistence wave`, 6.14), and over the deep water behind
the breakwater that lost a further 0.06 to 0.09 H_i against
`persistence crest`, which stops breaking in a column once the crest has
passed. With that rule the rms along the flume fell from 0.080 to 0.054 H_i (NHWAVE
0.060), and the height behind rose from 0.587 to 0.646 H_i. With ten
layers the waves still lost height from x/L = 0.3 on, to 0.62–0.65 H_i at
the end, while the measured height stayed at 0.73–0.77 H_i, and the run
without any breaking model lost it as well (0.68 to 0.65). With twenty
layers that loss went away (0.74 to 0.81 H_i at the end, 0.739 on average
behind), but the waves broke later on the crest and kept 0.98 H_i to
x/L = 0.11, where the measured height had fallen to 0.86, so the rms along
the flume rose to 0.090. The blended convection scheme changed the height
behind by less than 0.01. No single run reproduced both the fall over the
crest and the height behind it, and the best overall was `persistence crest`
with ten layers.

The turbulence of the pores changed the height behind by 0.006 H_i, so what
passes the breakwater is set by the breaking over the crest, not by the
turbulence in the stones. k–ε blew up at 9.7 s, with and without the
breaking model (k and ε grew without bound under the steep fronts), and these
runs use the stabilised k–ω model `kOmegaLF` (Larsen & Fuhrman 2018), which
takes the sources through ω. With the kinematic onset the waves started
to break at the wavemaker. In the partial standing wave in front of the
breakwater the surface velocity at a crest exceeds 0.85 of the crest
speed found from the front faces, so `onset kinematic` does not suit waves
that a structure reflects.

### 6.37 The roller fluxes with random waves: Okayasu & Katayama (1992)

The mass and momentum fluxes of the roller (6.34, 6.36) were set and
tested on the regular waves of Ting & Kirby. Okayasu and Katayama (1992)
measured with an LDV the undertow of regular waves and of random waves of
nearly the same height and period on one 1/20 beach, which tests the two
terms with random waves, on a second beach and without retuning them.

**Set-up.** The flume of the paper is 17 m long and 0.5 m wide, with 0.35 m
of still water offshore and a smooth slope of 1/20 from x = −7 m to the
shoreline at x = 0. Case 1 had regular waves of H = 7.85 cm and T = 1.20 s.
Case 2 had random waves of the Bretschneider–Mitsuyasu spectrum with
H1/3 = 8.28 cm and T1/3 = 1.26 s by the zero-down crossings offshore,
recorded for 3 min after 3 min of waves. The velocity was measured on
seven lines from x = −4 m to the shoreline, from 2 mm above the bed to the
level of the troughs. Here the flume runs from x = −12.5 m, with a
relaxation zone of 3.5 m and 2 m of flat bed before the slope, which goes
on to x = +1 m. The grid has Δx = 2.5 cm and three layers, with Δt = 5 ms,
Cd = 0.006 and the breaking set of 6.36 (`model hybrid; alpha 0.6;
beta 0.3; verticalViscosity 0.01; rollerStress 1;`). Case 1 is a stream
function wave over 60 s, averaged from 30 s. Case 2 is a JONSWAP spectrum
with γ = 1 (the Pierson–Moskowitz shape of the Bretschneider–Mitsuyasu
spectrum), Tp = 1.32 s (1.05 T1/3) and 400 components from 0.5 to 3 fp,
over 330 s and averaged from 90 s. An input Hm0 of 8.28 cm gave H1/3 = 7.2
to 7.6 cm on the flat bed (the loss of 6.18 and of the relaxation zone), so
the runs use 9.4 cm, which gave H1/3 = 8.5 to 8.8 cm there from 90 to
330 s, 3 to 6% above the measured height. The profiles of Fig. 2 of the
paper were read from the scan to about 0.3 cm/s on six lines, from
x = −4.0 to −0.6 m (the line at the shoreline has no profile that can be
read). The script is `validation/okayasu1992.py`.

| run | −4.0 m | −3.0 m | −2.4 m | −1.8 m | −1.2 m | −0.6 m | all points | rms [cm/s] |
|---|---|---|---|---|---|---|---|---|
| regular, no roller flux | 0.83 | 1.08 | 1.69 | 0.65 | 0.76 | 0.39 | 0.84 | 5.22 |
| regular, `rollerFlux 0.9` | 0.82 | 1.09 | 1.70 | 0.93 | 0.98 | 0.50 | 0.98 | 4.90 |
| regular, **with `rollerMomentum 1`** | 0.82 | 1.05 | 1.45 | 0.89 | 1.11 | 0.55 | 0.96 | 3.78 |
| random, no roller flux | 1.07 | 1.31 | 1.60 | 1.06 | 0.78 | 0.87 | 1.03 | 2.27 |
| random, `rollerFlux 0.9` | 1.04 | 1.33 | 1.70 | 1.20 | 0.94 | 1.05 | 1.15 | 2.23 |
| random, **with `rollerMomentum 1`** | 0.98 | 1.03 | 1.40 | 1.14 | 1.03 | 1.13 | 1.11 | 1.79 |

*Ratio of the mean model velocity at the measured points of each line to
the measured mean, the same for all the points together, and the rms
difference of all the points.*

![undertow of regular and random waves](doc/figures/okayasu1992_undertow.png)

*Undertow of regular and random waves on the 1/20 slope of Okayasu and
Katayama (1992), three layers, 10 cm/s drawn as 0.3 m.*

The regular waves broke at x = −2.5 m in the model (largest height
9.75 cm) and at −2.45 m in the flume. The random waves had their largest
H1/3 of 8.9 to 9.1 cm between −4.0 and −3.0 m, and the paper puts the
breaking point of the significant wave at −3.0 m.

With random waves the momentum flux of the roller gave the profiles that
fit best. Its undertow is 0.98 to 1.14 of the measured one on five of the
six lines and 1.40 on the line at −2.4 m, and the rms difference of all
the points fell from 2.27 cm/s without the roller flux to 1.79 cm/s. The
mass flux alone did not help here (2.23 cm/s), since it raised the
undertow of the breaking region at −3.0 to −1.8 m, which was already too
strong, by 0.02 to 0.14 of the measured one. Its momentum flux took that
back, from 1.33 to 1.03 at −3.0 m and from 1.70 to 1.40 at −2.4 m.

With regular waves the two terms did what they did on Ting & Kirby's
beach. The mass flux brought the undertow at −1.8 and −1.2 m from 0.65 and
0.76 to 0.93 and 0.98 of the measured one, and the momentum flux brought
the line at −2.4 m, just after the breaking point, from 1.70 to 1.45. The
profile there has the wrong shape. The measured undertow is strongest
just below the troughs (−7.8 cm/s at z = −3 cm) and falls to −1 cm/s near
the bed, while the bottom layer of the model carries −15.6 cm/s (−11.7 cm/s
with the momentum flux) and the top layer flows onshore at 7.5 cm/s
(2.7 cm/s). On the line at −0.6 m, in 3 cm of still water, the model gives
0.39 to 0.55 of the measured undertow of about −9 cm/s. The undertow of the random waves on the first five lines is 0.52 to
0.80 of that of the regular waves in the flume and 0.57 to 0.79 in the
runs with the momentum flux.

The random waves need no other setting than the regular ones, and the
momentum flux of the roller, which 6.36 set on one beach with regular
waves, also gave the best undertow of random waves on this beach. The
line just after the breaking point is still 1.4 times the measured
undertow with both kinds of wave. Only one random record was run (seed 1,
240 s of averaging), and all the runs have three layers, so the early
breaking of five and ten layers (6.31) was not tested on this beach.

### 6.38 Why five and ten layers broke early, and an onset that grows with the layers

With five and ten layers the waves broke 0.1 to 0.8 m before the measured
breaking point of Ting & Kirby and 0.1 to 0.4 m before that of Hansen &
Svendsen, their crests stood above the measured ones on the slope on every
grid, and at the breaking point the crest fell at once (6.31, 6.33). The
three points were taken apart on Ting & Kirby's beach (measured bed,
default set, Δx = 2.5 cm, Δt = 5 ms, 60 s) and checked on Hansen &
Svendsen's.

**Where the onset fires.** The log line of the breaking columns now also
gives the columns that started to break in the step, by the onset itself
and by joining a breaking neighbour (`new by onset ... joined ...`). With
ten layers each wave started to break in one column at 5.35 to 5.85 m,
the place moving from wave to wave, and the breaking region then grew
shorewards by joining. The column that met the onset rose at 0.600 to
0.614 √(gD) while its two neighbours rose at 0.54 to 0.59 √(gD). The rise
is smooth from column to column and from step to step (the largest
∂η/∂t of a period at gauges 0.1 m apart differs from that of the
record smoothed over five steps by less than 3%), so the onset is not
set off by noise.

**How the fronts steepen without an onset.** With α = 5 (no breaking) the
largest rise of a period, ∂η/∂t/√(gD), grows along the slope as follows
(16 to 22 s):

| x [m] | 4.4 | 5.0 | 5.4 | 5.8 | 6.0 | 6.2 | 6.4 | 6.6 | 7.0 |
|---|---|---|---|---|---|---|---|---|---|
| measured H [cm] | 14.5 | 15.3 | 15.9 | 16.3 | 16.5 | 16.3 | 16.1 | 15.3 | 12.5 |
| 3 layers: H [cm] | 15.1 | 15.8 | 16.3 | 16.7 | 16.9 | 17.1 | 17.5 | 17.9 | 18.9 |
| 3 layers: rise | 0.38 | 0.46 | 0.51 | 0.60 | 0.66 | 0.73 | 0.81 | 0.91 | 1.20 |
| 10 layers: H [cm] | 15.7 | 16.3 | 17.0 | 18.0 | 18.6 | 19.4 | 20.1 | 20.9 | 23.7 |
| 10 layers: rise | 0.39 | 0.49 | 0.60 | 0.80 | 0.97 | 1.22 | 1.60 | 2.14 | 3.89 |

The front of three layers reaches 0.6 √(gD) at 5.8 m and steepens slowly
after it. That of ten layers reaches 0.6 at 5.4 m and then steepens fast,
1.0 at 6.0 m and 1.6 at the measured breaking point, as a front that turns
vertical. α = 0.6 therefore measures something different with ten layers:
it fires 0.5 to 1 m before the front of the model is near breaking. A
fully nonlinear potential flow model with the same onset, ∂η/∂t >
0.6√(gh), also started to break about 0.5 m before the measured point of
this experiment (Papoutsellis et al. 2019). The hydrostatic front
approximation was made for coarse vertical resolutions (Smit et al.
2013), where the fronts stay gentle, and 0.6 is a value for those and not
for a model whose fronts converge.

**The crests on the slope.** Ten layers carry a steady stream-function
wave of H/d = 0.6 over 22 m of flat bed without growth (14.6 to 14.8 cm
from a target of 15 cm, three layers 14.2 falling to 13.8 cm). On the
slope ten layers follow the shoaling of steady stream-function waves with
the energy flux of their incident height within about 2% up to x = 4.5 m
(from 12.25 cm at the toe: 13.3, 14.0 and 15.1 cm at 2.5, 3.5 and 4.5 m).
The measured heights lie 3 to 8% below that curve from 1.5 to 4.5 m, and
the measured mean level rises by 0.5 cm between 4.5 and 5.5 m, before the
largest height (6.0 m) and the breaking point. The flume waves lost energy
before they broke, which the model does not have. Laminar layers on the
side walls of the 0.6 m flume, 2√(νω/2)/b = 0.0042 s⁻¹ as a linear drag
(a porosity region with n = 1), took 0.0 to 0.7 cm from the heights and
are not the cause. The incident height at the toe was 12.2 to 12.8 cm in
the runs and 12.2 to 12.4 cm in the flume. So the higher crests are the
shoaling of an inviscid wave, which three layers hide by steepening less.

**An onset that grows with the layers** (persistence wave, the default):

| run | α | edge [m] | H at 5.99 / 6.40 / 6.99 m [cm] | rms of H, all stations | rms of H, 5.9–7.6 m | after 7 m: rms (mean) |
|---|---|---|---|---|---|---|
| measured | | 6.40 | 16.5 / 16.2 / 12.6 | | | |
| 3 layers | 0.6 | 6.30–6.37 | 16.5 / 14.2 / 12.3 | 0.94 | 1.51 | 0.37 (+0.01) |
| 5 layers, before | 0.6 | 6.00–6.32 | 17.1 / 13.7 / 11.9 | 1.07 | 1.73 | 0.29 (−0.07) |
| **5 layers, now** | 0.7 | 6.22–6.62 | 18.1 / 16.1 / 12.5 | 0.80 | 0.92 | 0.38 (+0.11) |
| 5 layers | 0.8 | 6.37–6.75 | 18.2 / 17.6 / 13.1 | | | 0.51 (+0.24) |
| 10 layers, before | 0.6 | 5.62–6.42 | 15.6 / 13.2 / 11.6 | 1.23 | 2.07 | 0.31 (−0.08) |
| **10 layers, now** | 1.0 | 5.90–6.55 | 18.9 / 15.7 / 12.2 | 0.97 | 1.28 | 0.33 (−0.05) |

On Hansen & Svendsen's beach (stream-function waves; measured 10.4 cm at
8.22 m; rms and mean error of H after 8.3 m):

| run | α | edge [m] | largest H, at | H at 8.22 m | after 8.3 m |
|---|---|---|---|---|---|
| 3 layers | 0.6 | 8.21–8.23 | 10.2 cm, 8.20 m | 9.8 | 0.62 (−0.13) |
| 5 layers, before | 0.6 | 8.05–8.13 | 10.1 cm, 7.80 m | 8.3 | 0.72 (−0.37) |
| **5 layers, now** | 0.7 | 8.21–8.29 | 10.4 cm, 7.90 m | 9.3 | 0.55 (−0.14) |
| 10 layers, before | 0.6 | 7.85–8.07 | 9.8 cm, 7.60 m | 8.3 | 0.83 (−0.48) |
| **10 layers, now** | 1.0 | 8.13–8.47 | 10.0 cm, 7.80 m | 9.8 | 0.45 (−0.11) |

![onset with five and ten layers](doc/figures/onset_layers.png)

*Wave height with three layers and with five and ten layers before (α =
0.6, dashed) and now (0.7 and 1.0). The dotted lines mark the measured
breaking points.*

The default of `alpha` with `persistence wave` is now 0.6 with three
layers, 0.6 + 0.05 (N − 3) up to five layers and 0.7 + 0.06 (N − 5) up to
1.0 with ten or more layers (0.35 with one and 0.5 with two as before).
It puts the seaward edge of the breaking columns of five and ten layers at
the measured breaking point of both beaches, and with it the crest keeps
its height to the measured breaking point: 16.1 and 15.7 cm at 6.40 m
(measured 16.2 cm) where it was 13.7 and 13.2 cm. The rms difference of
the heights on Ting & Kirby's beach fell from 1.07 to 0.80 cm (five
layers) and from 1.23 to 0.97 cm (ten), and on Hansen & Svendsen's beach
after the breaking point from 0.72 to 0.55 and from 0.83 to 0.45 cm. The
values between five and ten layers are interpolated, and more than ten
layers were not run. Runs that give `alpha` keep it, and all 30
regression cases are unchanged (they give `alpha` or have fewer layers).

**What is left.** On Ting & Kirby's beach the crest of five and ten
layers now reaches 18.1 and 18.9 cm at 6.0 m before it breaks, against a
measured 16.5 cm, since the inviscid wave keeps growing where the flume
wave had stopped. On Hansen & Svendsen's beach the largest heights are
right (10.0 to 10.4 cm against 10.4 cm). With three layers the crest
still falls at once at the breaking point (14.2 cm at 6.40 m).

**Other fixes tested.**

- *An eddy viscosity before the onset* (`alphaVisc`, new, off by
  default): in the columns that do not break, the ramp of Kennedy et al.
  (2000), ν = B δ² D ∂η/∂t with B growing from 0 at alphaVisc √(gD) to 1
  at twice that, through the side faces like the breaking viscosity. With
  ten layers, `alphaVisc 0.4; alpha 0.55;` gave the measured plateau of
  the height (16.6, 16.2 and 15.9 cm at 5.5, 6.0 and 6.4 m, measured
  16.0, 16.5 and 16.2 cm) and the smallest rms of all runs on Ting &
  Kirby's beach (0.85 cm), but the viscosity holds the fronts below the
  onset until 6.7 to 7.1 m, whatever α from 0.55 to 0.75, so that the
  height falls 0.5 m late (13.6 cm at 6.99 m, measured 12.6 cm; +0.51 cm
  after 7 m), and on Hansen & Svendsen's beach it gave 0.73 cm after
  8.3 m. With three layers it stopped the onset altogether (`alphaVisc
  0.35`) or moved it to 7.8 m (0.45).
- *The kinematic onset with the velocity of the surface* (u extrapolated
  from the two top cells, B_k = 0.85, ten layers): the first wave broke
  at 6.42 to 6.47 m, but then the onset crept seawards one column per
  step from the edge of the breaking region (6.2 to 5.6 m in 0.5 s), as
  the onset on ∂η/∂t did before 6.27, and after 13 s it fired all over
  the flume. It was not kept.
- *Walls of the flume* (above): 0.0 to 0.7 cm.


### 6.39 The crest at the start of breaking: a front that stays non-hydrostatic

With three layers the crest fell at once where the waves began to break
(14.2 cm of height at 6.40 m on Ting & Kirby's beach against a measured
16.1 cm, 6.38), and the undertow just after the breaking point was 1.44
times the measured one (the mean below z/h = −0.25 at 6.67 m, roller set
of 6.36, 120 s runs averaged over the last 40 s). The question was
whether the switch to the hydrostatic front causes both.

**Where the crest is lost.** With the roller set and three layers the
seaward edge of the breaking columns settled at 6.45 m, but the crest at
the station at 6.40 m was already 11.7 cm high against a measured 13.5 cm,
and 11.3 cm at 6.48 m (13.4 cm). Without breaking (α = 5, gauges 0.1 m
apart) the crest of three layers rises from 13.8 cm at 6.0 m to 15.1 cm at
6.7 m, so the solver loses nothing on its own. The onset fires on the
front face, where ∂η/∂t is largest, a few columns ahead of the crest. The
hydrostatic front then removes the non-hydrostatic pressure in front of
the crest before the crest gets there, and the crest drops within about
0.1 m.

**The fix** (`hydrostaticDelay`, new, off by default). The rising front of
a breaker (the columns of phase 2 of the persistence wave) keeps the
non-hydrostatic pressure until the breaker is `hydrostaticDelay` √(D/g)
old, counted from its onset and carried over by the columns that join it.
The columns behind the crest turn hydrostatic at once, and the breaking
viscosity, the onset and the persistence rules are not changed. 2 and 5
gave the same result to the last digit in the 120 s runs, so most fronts
of a breaker pass before that age. Shorter delays (0.5 and 1, 60 s runs)
did not give a clear trend and were not settled. With the delay the
pressure matrix takes its hydrostatic factor from the new flag of the
column, and with 0 that flag is the breaking flag as before. All 30
regression cases are unchanged, and a run with the delay restarts to
7e−12 m and runs in parallel to 2.4e−7 m.

On Ting & Kirby's beach (measured bed, the defaults of 6.38, 60 s; crest
elevation at the stations 6.40, 6.48 and 6.99 m, measured 13.5, 13.4 and
10.0 cm; height at 5.99, 6.40 and 6.99 m, measured 16.5, 16.2 and
12.6 cm):

| run | edge [m] | crest [cm] | H [cm] | rms of H, all stations | rms of H, 5.9–7.6 m | after 7 m: rms (mean) |
|---|---|---|---|---|---|---|
| 3 layers | 6.30–6.37 | 11.1 / 10.5 / 9.2 | 16.5 / 14.2 / 12.3 | 0.94 | 1.51 | 0.37 (+0.01) |
| 3 layers, delay 2 | 6.32–6.37 | 12.3 / 12.1 / 9.7 | 16.5 / 15.4 / 12.7 | 0.68 | 0.78 | 0.45 (+0.10) |
| 5 layers | 6.22–6.62 | 13.0 / 12.3 / 9.5 | 18.1 / 16.1 / 12.5 | 0.80 | 0.92 | 0.38 (+0.11) |
| 5 layers, delay 2 | 6.15–6.50 | 13.2 / 12.8 / 9.7 | 17.9 / 16.2 / 12.7 | 0.76 | 0.84 | 0.43 (+0.10) |
| 10 layers | 5.90–6.40 | 12.6 / 11.9 / 9.2 | 18.9 / 15.7 / 12.2 | 0.97 | 1.28 | 0.33 (−0.05) |
| 10 layers, delay 2 | 5.97–6.30 | 13.6 / 13.0 / 9.6 | 19.4 / 16.7 / 12.7 | 1.04 | 1.44 | 0.41 (+0.03) |

On Hansen & Svendsen's beach (measured 10.4 cm at 8.22 m):

| run | edge [m] | H at 8.22 m [cm] | after 8.3 m: rms (mean) |
|---|---|---|---|
| 3 layers | 8.21–8.23 | 9.8 | 0.62 (−0.13) |
| 3 layers, delay 2 | 8.21–8.23 | 10.0 | 0.41 (+0.14) |
| 5 layers | 8.21–8.29 | 9.3 | 0.55 (−0.14) |
| 5 layers, delay 2 | 8.29–8.33 | 9.8 | 0.43 (+0.17) |
| 10 layers | 8.13–8.47 | 9.8 | 0.45 (−0.11) |
| 10 layers, delay 2 | 8.03–8.49 | 10.0 | 0.34 (+0.18) |

![the crest at the start of breaking](doc/figures/crest_front.png)

*Crest elevation on Ting & Kirby's beach and wave height on Hansen &
Svendsen's, with the whole breaking region hydrostatic (dashed) and with
hydrostaticDelay 2 (solid). The dotted lines mark the measured breaking
points. The runs with the delay have gauges 1 m apart plus the measuring
stations, hence the straight segments.*

The crest now keeps more of its height where breaking starts with all
three resolutions, 0.5 to 1.6 cm more at 6.48 m and within 0.4 to 1.3 cm
of the measured crest there. With three layers the rms difference
of the heights on Ting & Kirby's beach fell from 0.94 to 0.68 cm, and from
1.51 to 0.78 cm around the breaking point. On Hansen & Svendsen's beach
the rms after the breaking point fell by 0.11 to 0.21 cm with each
resolution. The price is a wave that is now a little too high in the
inner surf zone, by up to 0.2 cm on average after 7 m and after 8.3 m.
With ten layers the crest before the onset is also higher (19.4 cm at
6.0 m, measured 16.5 cm), and the rms on Ting & Kirby's beach rose from
0.97 to 1.04 cm, so the overshoot before breaking of 6.38 is not touched.
With the roller set of 6.36 (three layers, 120 s) the crest at 6.40, 6.48
and 6.99 m went from 11.7, 11.3 and 9.3 cm to 13.0, 12.9 and 10.4 cm, the
edge stayed at 6.47 m, and the rms of the height after 7 m rose from 0.43
to 0.61 cm (mean +0.10 to +0.26 cm).

**The undertow did not change.** With the roller set the ratio of the
mean undertow below z/h = −0.25 to the measured one at 6.67, 7.28, 7.88,
8.49, 9.11 and 9.72 m was 1.44, 0.98, 1.28, 0.72, 0.91 and 0.67, and with
the delay 1.46, 1.04, 1.35, 0.75, 0.93 and 0.68. The profile at 6.67 m
still has its strongest offshore flow at the bed (−0.071 √(gh), measured
about −0.02, with the largest measured value, −0.051, just below the
trough). The crest that fell too early is therefore not what drives the
strong undertow at the start of the surf zone, and the delay is kept as
an option for the crest and the heights.

**Other tests on the undertow of the transition region** (three layers,
roller set, 120 s; ratio at 6.67 m; none kept):

- *Hydrostatic only in the top layers* (the vertical coefficient of the
  pressure equation raised in the top one or two of three layers of a
  breaking column, so that the lower layers keep the non-hydrostatic
  pressure): 1.46 and 1.42, edge steady at 6.27 and 6.33 m. The shear
  frozen in the hydrostatic columns is not the main cause either.
- *Relaxing the shear in the breaking columns* towards its running mean
  over 20 √(D/g) with a time scale of 2 √(D/g): 1.18, and the only test
  that gave the measured shape at 6.67 m (−0.035 at the bed and mid-depth,
  −0.065 near the trough), but the edge of the breaking region then
  wandered between 6.3 and 7.0 m. With 4 √(D/g) the edge was steady and
  the ratio 1.37, and with 0.5 and 1 the edge wandered and the profiles
  turned over.
- *The onset on the rise relative to the mean surface current*
  (∂η/∂t + Ū_s·∇η): 1.43, and it did not steady the wandering edge of the
  shear relaxation. The mean surface current there is about 0.02 √(gh),
  too small to shift the onset.
- *Why the edge wanders.* Where it wanders, the height of the incoming
  waves at 3 to 5 m swings by about 1 cm with the same period of six to
  seven waves, and the mean level with it. The moving breaking point sends
  long waves seawards, they come back from the wavemaker zone and change
  the next breakers. With the default set this loop is damped.
- *Streaming in the bottom boundary layer* (an onshore force in the bottom
  cell, 3 Cd |u|³/√(gD), taken back from the column): 1.38, and the
  profiles before breaking matched the measured ones, but the edge moved
  0.25 m shorewards.
- *A larger roller momentum* (rollerMomentum 2): 1.03 (1.13 when only the
  breaking columns carry it), but the edge wandered between 6.1 and 7.1 m,
  and with five layers too.
- *A vertical viscosity from the onset* (0.03, without the growth of
  6.32): 1.33. *A slower growth of the roller* (rollerTstar 10 and 15): no
  gain. *Keeping the columns hydrostatic for a while after they stop
  breaking*: a uniform profile at 6.67 m, but the edge 0.5 m seawards.
  *Filtering the non-hydrostatic pressure in time and space*: 1.41 to
  1.49, edge seawards.

### 6.40 A time scheme that does not damp the waves: `nhCrankNicolson`

The backward scheme takes 390 (Δt/T)³ c/c_g of the height of a wave per
wavelength (6.18), which the short components of a spectrum pay for. The
answer so far was a smaller time step. The alternative is the
Crank–Nicolson scheme, which with its off-centring coefficient ψ = 1 is
the trapezoidal rule and does not damp a linear wave at all.

**What had to be done.** OpenFOAM has the scheme for `ddt(U)`. Three
things were missing or wrong.

- *The free surface.* η follows `ddt(U)` (section 2). With Crank–Nicolson
  it is now advanced with
  ∂η/∂t at the new level = (1 + ψ)(η^{n+1} − ηⁿ)/Δt − ψ (∂η/∂t)ⁿ,
  so that â = Δt/(1 + ψ) and η̂ = ηⁿ + ψ â (∂η/∂t)ⁿ in the surface
  condition. The rate of the last level is kept and written with the
  fields (`etaDot`) for the restart. The inertia of porous structures and
  the volume through the discharge sections take the same levels.
- *The ddt flux correction.* OpenFOAM's `CrankNicolson` does not read the
  coefficient that `backward 1` sets, and limits the correction, which
  damps waves (section 3). With it a standing wave lost 3.3% of its
  amplitude in 9.5 periods, more than with backward (2.7%).
- *A fault of OpenFOAM v1912.* The scheme keeps the rates of the last
  level in fields (`ddt0(U)`, `ddtCorrDdt0(U)`, `meshPhiCN_0`) and tells
  by their time index whether they belong to the present step. In v1912
  that index is no longer set when a field without old-time levels is
  assigned, so the rates were worked out again at every call. With ψ = 1
  the rate of the flux correction then alternates between its value and
  zero from one pressure corrector to the next, the rate of the mesh flux
  alternates with every call, and that of `ddt(U)` with every outer
  corrector. A linear 2 Hz wave lost 1.9% per 10 m with three or five
  pressure correctors and 30% with two, four or six, a steeper one
  (ak = 0.05) 6.9% with three, and a run with two outer correctors gave
  nonsense. The first runs of the irregular flume lost more with this
  scheme than with backward (2.3% against 1.1% of the peak band in 12 m).
  In v2412 the scheme marks the rates itself when it evaluates them, so
  this fault is gone there, but the coefficient of the flux correction is
  still not read.

`nhCrankNicolson` (in `libNHFOAM`) is OpenFOAM's scheme with the
coefficient of the flux correction as a second entry and with the rates
marked as evaluated after every call:

```c++
ddtSchemes { default nhCrankNicolson 1 1; }   // psi, ddtPhiCoeff
```

NHFOAM stops with a message if `CrankNicolson` itself is given for
`ddt(U)`.

**Linear and steep regular waves.** The flume of 6.18 (0.4 m deep,
Δx = 4 cm, Δt = 0.01 s, two layers, the filtered central scheme), 30 m
long, with one regular wave. Loss of amplitude per 10 m, from the mean
amplitude over 2 to 5 m and over 8 to 11 m (60 to 80 s):

| wave | backward | the expression of 6.18 | `nhCrankNicolson 1 1` |
|---|---|---|---|
| 1 Hz, a = 0.7 mm (T/Δt = 100) | −0.46% | −0.43% | −0.07% |
| 2 Hz, a = 0.5 mm (T/Δt = 50) | −17.3% | −14.8% | −1.0% |
| 2 Hz, a = 3 mm (ak = 0.05) | −17.7% | | −1.7% (−1.6% with two outer correctors) |

A standing wave in a closed basin (a/h = 10⁻³, three layers, 32 columns
per wavelength, T/Δt = 50) keeps 0.9999 of its amplitude over 9.5 periods
with kh = 1 (backward 0.973) with a period 0.001% off (backward 0.39%
long), and with kh = 3 its rms elevation over periods 16 to 20 is 0.999
of that over the first four (backward 0.952).

**The irregular flume of 6.18.** Loss of H_m0 of the peak band between
2 m and the given distance, and of the band above 1.5 f_p:

| scheme, 2 layers | peak band at 12 m | at 24 m | at 40 m | band above 1.5 f_p at 12 m | at 40 m |
|---|---|---|---|---|---|
| `limitedLinearV 1`, backward | −5.1% | −9.3% | −13.6% | −39% | −74% |
| filtered or blended, backward | −1.1% | −2.2% | −3.7% | −14% | −42% |
| filtered or blended, `nhCrankNicolson 1 1` | −0.3% | −0.6% | −1.0% | −5.6% | −25% |

Between 2 and 12 m the amplitude at 1, 1.5 and 2 Hz is 0.997, 0.999 and
0.982 of its value (backward 0.993, 0.957 and 0.839; panel b of the
figure in 6.18). What is left above 1.5 Hz is no longer the time scheme.
At 2 Hz a wavelength has ten columns and two layers have kd = 6.4.

**SWASH's tutorial 3** (two layers, the blended scheme, Δt = 0.05 s;
H_s over linear shoaling):

| x [m] | 2.5 | 22.5 | 100 | 300 | 500 |
|---|---|---|---|---|---|
| backward | 0.964 | 0.938 | 0.929 | 0.913 | 0.905 |
| backward, Δt/2 | 0.963 | 0.939 | 0.934 | 0.926 | 0.921 |
| `nhCrankNicolson 1 1` | 0.964 | 0.940 | 0.935 | 0.928 | 0.924 |

The scheme gives what half the time step gave. Of the 9.5% that H_s was
below linear shoaling at 500 m, 1.9% were the time scheme. The 3.6% at
the wavemaker and the 2.4% within the first 20 m are still there and are
not explained, and the 1.6% from 22.5 to 500 m are left for the bed
friction (Manning 0.02) and the columns.

**The directional seas behind the shoal of Vincent & Briggs (6.26).**
The two spectral cases with the blended scheme were 5 to 11% of the
incident height low on average, most of it through the loss of the short
components on the way. The same runs with `nhCrankNicolson 1 1`
(H_m0 over the incident target at the nine measured points of each
section):

| | N1, section 3 | N1, section 4 | B1, section 3 | B1, section 4 |
|---|---|---|---|---|
| largest H/H₀, measured | 1.34 | 1.33 | 1.25 | 1.04 |
| largest H/H₀, backward / `nhCrankNicolson` | 1.29 / 1.32 | 1.25 / 1.28 | 1.13 / 1.16 | 1.01 / 1.04 |
| mean difference, backward / `nhCrankNicolson` | −0.11 / −0.08 | −0.09 / −0.06 | −0.08 / −0.05 | −0.05 / −0.01 |
| rms difference, backward / `nhCrankNicolson` | 0.12 / 0.10 | 0.10 / 0.07 | 0.10 / 0.08 | 0.08 / 0.06 |

The level is now 1 to 8% low, 3 to 4% of the incident height closer at
every section, and the focus of N1 is 1.32 and 1.28 (measured 1.34 and
1.33). The incident height at x = 1.5 m is 4.1% (N1) and 3.4% (B1) below
the target where it was 4.6 and 3.9%, so most of what is left is lost
within 1.5 m of the wavemaker, as in tutorial 3. The pattern does not
change (correlation 0.98 for N1; the dip of B1 at section 4 is still
there), and up to 97 columns break on the shoal in N1 where 77 did. A
run takes 46 min against 40 min.

**Where it can be used.** The eight regression cases that were run with
it (solitary wave, dam break, run-up, three breaking cases, irregular
and second-order generation, the bar) all ran, and its restart and
parallel run reproduce the continuous and the serial run to 3·10⁻¹¹ and
2·10⁻⁷ m. Ting & Kirby's breakers with three layers (60 s, the default
set) come out as with backward: edge of the breaking columns at 6.27 to
6.35 m (6.30 to 6.37 m), rms difference of the heights 0.86 cm (0.94 cm)
and 0.35 cm after 7 m (0.37 cm). A bore on a dry bed is the exception.
The solitary wave of H/d = 0.28 that breaks on the 1:20 beach ran up to
R/d = 0.66 with ψ = 1 (backward 0.53, measured 0.49 to 0.55), with the
surface of the tip 5 cm above the bed, since nothing damps the
oscillations at the front. With ψ = 0.98 the run-up is 0.50 and with
0.95 it is 0.53. Off-centring costs first-order damping, though: over 16
periods of the standing wave (kh = 1, T/Δt = 50) the rms elevation falls
to 0.941 with ψ = 0.98 and to 0.853 with 0.95, against 0.956 with
backward. So `nhCrankNicolson 1 1` is for waves on the way and in the
surf zone, and backward stays the scheme for bores that run over dry
land. Backward is still the scheme of the validation cases and of all
tutorials but `irregularWaves`, which now runs with the blended scheme
and `nhCrankNicolson 1 1`. The 30 regression cases are unchanged, and
a new one (`tkn`: breaking on a beach with the blended scheme and
`nhCrankNicolson 1 1`, with its restart and parallel run) covers the
scheme. The run-up case
took 21% longer with the new scheme.

**The convection scheme on triangles.** The blended scheme had been run
in 2DV and, with the breaking set, in the basin of Vincent & Briggs
(6.26), but not on an unstructured mesh. On the triangulated
strip of 5.8 (2 cm triangles, 6662 columns, the breaking solitary wave
with wetting and drying) the run-up is R/d = 0.495 with the blended
scheme and 0.489 with the TVD scheme (structured 0.531, measured 0.49 to
0.55), at the same time (6.64 and 6.63 s). The TVD scheme acts in 1830
columns on average, the dry beach and the wave, and the run takes 3%
longer. The rings of neighbours of the switch are those of the columns,
whatever their shape, so nothing had to be changed.

### 6.41 The Petten foreshore, the longshore current and the basins with the present defaults

Several tests still had the numbers of the breaking rules before 6.27
(6.27 lists them). Since then a wave that arrives from columns that do not
break has to meet the onset itself (`newWave`, 6.27), the onset is 0.35
with one layer and 0.5 with two (6.31) and grows to 0.7 with five and 1.0
with ten layers (6.38), and the cap of the breaking viscosity is part of
the default (6.17). The tests below were run again with `breaking { model
hybrid; }` and nothing else, on the grids and with the time step, the
convection scheme (TVD) and the time scheme (backward) of their sections.

**The foreshore of the Petten sea defence (6.15)**, two layers, so
α = 0.5 where it was 0.6. Error of H_m0 at the five stations after the
first (rms, mean; m):

| | 1.04, 0.04–0.3 Hz | 1.04, long waves | 2.51, 0.04–0.3 Hz | 2.51, long waves |
|---|---|---|---|---|
| SWASH as published | 0.29, +0.04 | 0.33, +0.32 | 0.35, +0.25 | 0.10, −0.08 |
| dike, rules before | 0.29, +0.23 | 0.21, −0.11 | 0.37, +0.32 | 0.57, +0.56 |
| dike, present default | 0.37, +0.30 | 0.21, −0.14 | 0.25, +0.22 | 0.49, +0.49 |
| no structure, rules before | 0.20, +0.10 | 0.49, −0.47 | 0.23, +0.18 | 0.11, +0.10 |
| no structure, present default | 0.24, +0.16 | 0.50, −0.48 | 0.18, +0.13 | 0.08, +0.06 |

![Petten foreshore with the present default](doc/figures/rerun_petten.png)

The steep waves of test 2.51 are 0.05 to 0.12 m rms closer to the
measured heights, the swell of test 1.04 is 0.04 to 0.08 m further from
them. In test 1.04 half as many columns break on average as before (50
against 97 with the dike), since the columns that the rules before held
seawards of the breaking waves are gone, and the lower onset does not
make up for them with waves of 16 s: from the bar on the short waves are
0.2 to 0.5 m too high, where they were 0.1 to 0.4 m too high. In test
2.51 41 columns break on average (48 before) and 30 without the structure
(40). The conclusions of 6.15 stand. With two layers and the default
set the short waves of test 2.51 are closer to the measured ones than in
SWASH's published run (0.25 against 0.35 m rms with the dike) and those
of test 1.04 further (0.37 against 0.29 m), the long waves of 1.04 need
the dike and those of 2.51 the open end, and the wavemaker gives 95 to
97% of the target at the first station. The cap of the viscosity was
reached in 17 to 37% of the steps of the four runs, and no run stopped.

**The longshore current (6.8, 6.17)**, Visser's case 4 on the grid of
6.8 with five layers, so α = 0.7 where it was 0.6:

| | H, rms | V, rms | largest V, distance from the shoreline | mean level, rms |
|---|---|---|---|---|
| default of 6.17 | 0.79 cm | 6.8 cm/s | 26.7 cm/s, 1.24 m | 0.31 cm |
| present default | 1.11 cm | 7.2 cm/s | 26.6 cm/s, 1.16 m | 0.29 cm |
| present default, blended convection scheme | 1.11 cm | 7.2 cm/s | 26.6 cm/s, 1.16 m | 0.29 cm |
| NHWAVE | 1.32 cm | 8.2 cm/s | 25.0 cm/s, 1.26 m | 0.47 cm |

![Longshore current with the present default](doc/figures/rerun_longshore.png)

The current does not change (its largest value 26.6 cm/s against 26.7
cm/s, 8 cm closer to the shoreline), and it is still too weak on this
coarse grid. The wave heights are 0.3 cm rms further from the measured
ones and 0.46 cm too high on average: with 0.7 the 1 s waves break later
on columns of 4 cm, which are coarse for the onset (6.16). The onset of
6.38 was set on two flumes with Δx = 2 and 2.5 cm, and this is the first
test of it on a coarser grid. The blended convection scheme gives the
same numbers to the last digit shown here, in a 3D run with oblique
breaking waves, periodic sides and wetting and drying, and takes 1%
longer. The figure is from that run.

**Haller's basin with the rip channels (6.16)**, one layer, so α = 0.35
where it was 0.6, 1000 s with the means over 200 to 1000 s:

| | rules before (rms, mean) | present default (α = 0.35) | present rules, α = 0.45 | present rules, α = 0.6 | SWASH as published |
|---|---|---|---|---|---|
| H over the bar, y = 11.23 m | 0.21, +0.07 cm | 0.27, −0.04 cm | 0.23, 0.00 cm | 0.35, +0.22 cm | 0.53, −0.19 cm |
| H in the channel, y = 13.68 m | 0.56, +0.46 cm | 0.80, +0.49 cm | 0.60, +0.50 cm | 0.84, +0.79 cm | 0.26, +0.09 cm |
| set-up over the bar | 0.04, +0.02 cm | 0.06, +0.04 cm | 0.05, +0.04 cm | 0.05, +0.02 cm | 0.04, +0.01 cm |
| set-up in the channel | 0.03, +0.01 cm | 0.03, +0.02 cm | 0.04, 0.00 cm | 0.07, −0.04 cm | 0.03, 0.00 cm |
| cross-shore current U, five sections | 3.3 cm/s, correlation 0.74 | 4.3 cm/s, 0.53 | 3.1 cm/s, 0.74 | 3.1 cm/s, 0.77 | 3.1 cm/s, 0.76 |
| alongshore current V, five sections | 2.8 cm/s, correlation 0.82 | 3.3 cm/s, 0.70 | 3.9 cm/s, 0.66 | 3.5 cm/s, 0.74 | 3.6 cm/s, 0.69 |
| rip at x = 12.2 m (measured 17 cm/s) and at x = 10 m (measured < 2 cm/s) | 10, 7 cm/s | 6.5, 9.5 cm/s | 7.7, 3.7 cm/s | 9.6, 4.0 cm/s | |
| breaking columns on average | 1200 | 1080 | 930 | 670 | |

![Haller test B with the present default](doc/figures/rerun_haller.png)

![Haller test B with the present default: mean currents](doc/figures/rerun_haller_currents.png)

This test is worse with the present default, and a run with the present
rules and the onset of the rules before (α = 0.6) shows that the onset
of one layer is the cause. With the present default the waves over the
bar and the set-up are as before, but the rip is weaker in the neck of
the channel (6.5 cm/s at x = 12.2 m against a measured 17 cm/s), it
reaches further offshore (9.5 cm/s at x = 10 m, where the gauges have
less than 2 cm/s), and the correlation of the cross-shore current with
the measured one falls from 0.74 to 0.53. With α = 0.6 and the present
rules the currents are as close as before or closer (cross-shore 3.1
cm/s rms, correlation 0.77; the rip 9.6 cm/s in the neck and 4.0 cm/s
at x = 10 m), but only 670 columns break on average and the waves are
too high, by 0.22 cm on average over the bar and 0.79 cm in the
channel. So the rule for arriving waves takes away the columns that
broke ahead of the waves, as on the flumes (6.27), and the lower onset
of one layer gives the heights back over the bar but weakens the rip.
With it the waves are 0.26 to 0.30 cm lower over the bar and in the
channel alike, and the set-up in the channel is higher relative to that
behind the bar (the mean errors of the set-up are +0.04 and +0.02 cm,
with 0.6 +0.02 and −0.04 cm). That the smaller difference in set-up
drives the weaker rip is likely but has not been shown. The onset of
one layer, 0.35, was set on three flumes with irregular waves (6.27,
6.31), and this is its first test in a basin.

**An onset between the two, 0.45.** In the basin 0.45 gives the best
wave heights of the three onsets, 0.23 cm rms over the bar with no mean
error and 0.60 cm in the channel, and the cross-shore current of the
rules before (correlation 0.74, the rip 7.7 cm/s in the neck and 3.7
cm/s at x = 10 m); only the alongshore current is further from the
measured one (correlation 0.66). On the three flumes, run again with the
present code, it is worse than 0.35 everywhere (one layer, H_m0 rms and
mean error):

| one layer | α = 0.35 (the default) | α = 0.45 |
|---|---|---|
| Battjes & Janssen, run 15 | 1.03 (+0.38) cm | 1.52 (+1.13) cm |
| Battjes & Janssen, run 13 | 0.51 (−0.29) cm | 0.66 (+0.27) cm |
| Boers 1B | 0.49 (+0.04) cm | 1.44 (+1.28) cm |

With 0.45 the irregular waves start to break too late and stay 1.1 to
1.3 cm too high in the two strongly breaking flumes; with 0.35 the
present code gives the numbers of 6.27 to the last digit. So no single
onset fits the flumes with irregular waves and the basin with regular
waves: the default stays at 0.35, which the flumes need, and a
one-layer basin with regular waves and rip currents is better run with
`alpha 0.45` (heights and the cross-shore circulation) or `alpha 0.6`
(the currents alone).

**Run-up and overtopping of the Petten dike (6.19)**, two layers, so
α = 0.5, the runs of 6.19 with the default set:

| 2% run-up above the still water [m] (highest) | rules before | present default | Van Gent (2001) | EurOtop (2018) |
|---|---|---|---|---|
| test 1.04, film 0.1 m | 3.84 (5.12) | 4.05 (5.33) | 4.99 | 5.08 |
| test 1.04, film 0.02 m | 4.12 (5.60) | 4.33 (5.39) | | |
| test 2.51, crest +12 m | 5.93 (7.19) | 5.29 (7.30) | 5.58 | 6.82 |

| test 2.51, crest | R_c/H_m0 | q [l/s per m], rules before | q, present default | events, before / now | EurOtop, mean and 90% band |
|---|---|---|---|---|---|
| +12 m | 2.19 | 0 | 0.17 | 0 / 5 | 0.58 (0.13–2.3) |
| +10 m | 1.59 | 5.47 | 3.70 | 28 / 17 | 7.8 (2.7–20.5) |
| +10 m, film 0.02 m | 1.59 | 5.72 | 6.23 | 36 / 34 | |
| +8 m | 0.99 | 111.6 | 92.3 | 191 / 215 | 78 (40–145) |

![Petten dike with the present default](doc/figures/rerun_petten_dike.png)

The run-up of the swell of test 1.04 is now 13 to 20% below the two
formulas (17 to 24% before), and all four discharges of test 2.51 lie in
the 90% band of EurOtop: the highest crest is now overtopped by 5 waves
in an hour (0.17 l/s per m, the formula 0.58), and the lowest gives
92 l/s per m where the formula gives 78 (112 before). The 2% run-up of
test 2.51 fell from 5.93 to 5.29 m, between the two formulas (5.58 and
6.82 m), while its highest run-up rose from 7.19 to 7.30 m. The film
counts for more than before at the crest of +10 m (3.7 and 6.2 l/s per m
with 0.1 and 0.02 m, before 5.5 and 5.7), which says how uncertain one
hour of overtopping events is at this level: 17 and 34 events. As in
6.19 this is a check against design formulas, not against measurements.

**SWASH's tutorial 4 in 3D (6.17)**, one layer, so α = 0.35 where it
was 0.4, 1500 s with statistics from 600 s (the run was restarted from
its fields at 1200 s after the machine restarted):

| | H_s/(h + set-up) at h = 3, 2, 1.5, 1 m | largest H_s | largest longshore current | set-up at the shoreline |
|---|---|---|---|---|
| front only (`persistence crest`, 6.13) | 0.68, 0.87, 0.96, 1.06 | 2.05 m at h = 4.0 m | 0.43 m/s at h = 1.6 m | 18.4 cm |
| default of 6.17 | 0.58, 0.65, 0.69, 0.77 | 2.04 m at h = 4.9 m | 0.54 m/s at h = 2.5 m | 17.0 cm |
| present default | 0.56, 0.63, 0.68, 0.77 | 2.06 m at h = 5.2 m | 0.52 m/s at h = 2.5 m | 16.4 cm |

![Tutorial 4 with the present default](doc/figures/rerun_oblique.png)

The present default changes this case little: the inner surf zone is
within 0.02 of the default of 6.17, the current 4% weaker at the same
place, and the set-up 0.6 cm lower. Nothing measures this case.

With these reruns the Petten foreshore and dike, the longshore current,
Haller's basin and tutorial 4 have the present default. The vegetation
and breakwater tests of 6.20 and 6.35 (four, six and ten layers) ran with
the default of their time, with the onset 0.6 and partly before the rule
for arriving waves (6.27), and have not been run again; with the present
default their onset would be 0.65, 0.76 and 1.0 (6.43 has the breakwater
with the present default, where no column then breaks). The composite beach, the
conical island and the Monai valley use the earlier set by their scripts
and are not affected.

### 6.42 Turbulence through the surface of the breaking fronts, and a surface without stress

Derakhti et al. (2016a) found that the surface condition ∂u/∂σ = 0 of the
original NHWAVE, with σ-transformed diffusion terms that were not
complete, put spurious vorticity and too much turbulence into the bore
fronts, and that consistent stress conditions brought the eddy viscosity
of a spilling breaker to within about 30% of that of the RANS model of
Lin & Liu (1998). With those
conditions and a k–ε closure their undertow in the transition region was
too sheared and strongest at the bed. They put this down to an eddy
viscosity under the bore front that was too small, since a smooth surface
without stress lets in none of the turbulence of the roller, and
suggested physically based surface conditions for k (Derakhti et al.
2016b). The k–ω
closure of NHFOAM has the same symptom on Ting & Kirby's beach. Its
turbulence peaks at the breaking point and is a quarter to a half of the
measured one in the inner surf zone (6.32). Two options test the surface
of the breaking fronts:

```
breaking
{
    kSurfaceFlux    0.1;    // C: share of the bore's loss that enters as k
}
```

and, for U on the surface patch,

```
surface
{
    type            nhStressFreeVelocity;
    value           uniform (0 0 0);
}
```

`kSurfaceFlux C` (with `kOmegaLF`) gives the k equation a source in the
surface cell of each rising breaking front, the flux
C ¾ g a² (∂η/∂t)/D per unit area spread over the height of the cell, with
a the rise of the surface since the last trough. It acts in the columns
of the roller stress (6.32) and grows with the age of the front in the
same way, over T* = 5√(D/g). Over the passage of a bore of height H the
flux adds up to C g H³/(4D) per unit area and density, the share C of the
energy the bore dissipates. Feddersen & Trowbridge (2005) put the
turbulence of breaking waves into a k–ε model in this way, as a flux of k
through the surface tied to the dissipation of the waves, and found that
it reduced the vertical shear of the mean flow. `nhStressFreeVelocity`
sets the tangential traction of the surface to zero. The normal
derivative of the tangential velocity then balances the gradient of the
normal velocity along the surface, the transpose part of the stress,
which the momentum equation keeps and the default `zeroGradient` leaves
at the surface. The condition takes the velocity gradient of the cells
under the surface once per time step and writes its value with the field,
so that a restart continues the run exactly.

**On Ting & Kirby's beach** the runs use the measured bed, the present
default breaking set and the k–ω closure `kOmegaLF` with wall functions
and no quadratic friction, for 60 s with means from 40 s. The undertow is
taken after 6.5 m and below z/h = −0.25 as in 6.34. The table gives the
strongest undertow relative to the measured one, the rms and the mean
difference in √(gh) (positive where the model's undertow is weaker), the
turbulence (k/gh)^½ below the trough at 7.28, 7.88 and 9.72 m (three
stations of Ting & Kirby's Fig. 7), the depth mean ν_t of the time-mean
eddy viscosity at 7.28 and 8.49 m in 10⁻³ h√(gh), and the edge and the
heights after 7 m in cm as in 6.31. "Roller" is `rollerFlux 0.9;
rollerStress 1;`.

| run | undertow | rms | mean | (k/gh)^½ at 7.28 / 7.88 / 9.72 m | ν_t at 7.28 / 8.49 m | edge | H after 7 m |
|---|---|---|---|---|---|---|---|
| lab | 1 | | | 0.038 / 0.065 / 0.065 | | 6.40 m | |
| **five layers** | | | | | | | |
| closure alone | 1.03 | 0.037 | +0.022 | 0.032 / 0.027 / 0.015 | 2.3 / 1.3 | 5.97–6.02 m | 0.54 (−0.45) |
| `nhStressFreeVelocity` | 1.02 | 0.037 | +0.022 | 0.032 / 0.026 / 0.013 | 2.3 / 1.1 | 6.00–6.05 m | 0.51 (−0.41) |
| `kSurfaceFlux 0.25` | 0.45 | 0.044 | +0.033 | 0.095 / 0.094 / 0.069 | 12.4 / 1.7 | 6.00–6.07 m | 0.62 (−0.48) |
| `kSurfaceFlux 0.1` | 0.49 | 0.043 | +0.032 | 0.072 / 0.070 / 0.051 | 11.2 / 2.6 | 5.95–6.05 m | 0.61 (−0.51) |
| `rollerFlux 0.9` | 1.20 | 0.031 | +0.008 | 0.033 / 0.029 / 0.016 | 2.2 / 1.5 | 6.00–6.05 m | 0.50 (−0.40) |
| `kSurfaceFlux 0.1; rollerFlux 0.9;` | 0.66 | 0.035 | +0.018 | 0.073 / 0.075 / 0.053 | 9.1 / 7.9 | 5.95–6.02 m | 0.61 (−0.51) |
| roller | 1.53 | 0.040 | +0.001 | 0.050 / 0.059 / 0.041 | 3.6 / 5.4 | 6.00–6.07 m | 0.45 (−0.33) |
| **`kSurfaceFlux 0.1` with the roller** | 1.00 | 0.031 | +0.013 | 0.077 / 0.085 / 0.058 | 12.5 / 10.8 | 5.95–6.05 m | 0.60 (−0.50) |
| roller with `rollerMomentum 1` | 1.50 | 0.037 | +0.002 | 0.045 / 0.062 / 0.046 | 2.6 / 5.7 | 5.97–6.00 m | 0.49 (−0.39) |
| **`kSurfaceFlux 0.1` with the roller and `rollerMomentum 1`** | 0.96 | 0.026 | +0.013 | 0.073 / 0.088 / 0.060 | 10.9 / 12.8 | 5.95–6.05 m | 0.62 (−0.52) |
| **`kSurfaceFlux 0.05` with the roller and `rollerMomentum 1`** | 1.07 | 0.026 | +0.011 | 0.062 / 0.078 / 0.054 | 8.3 / 11.0 | 5.92–6.02 m | 0.60 (−0.51) |
| **ten layers** | | | | | | | |
| closure alone | 0.99 | 0.040 | +0.022 | 0.035 / 0.027 / 0.014 | 2.9 / 1.5 | 6.15–6.20 m | 0.48 (−0.36) |
| `nhStressFreeVelocity` | 1.02 | 0.040 | +0.021 | 0.036 / 0.028 / 0.014 | 3.1 / 1.5 | 6.20–6.27 m | 0.45 (−0.31) |
| `kSurfaceFlux 0.1` | 0.56 | 0.044 | +0.030 | 0.070 / 0.074 / 0.057 | 13.9 / 3.3 | 6.12–6.20 m | 0.58 (−0.49) |
| `rollerFlux 0.9` | 1.08 | 0.034 | +0.010 | 0.035 / 0.030 / 0.018 | 2.6 / 2.2 | 6.17–6.22 m | 0.47 (−0.31) |
| roller | 1.46 | 0.035 | +0.002 | 0.049 / 0.059 / 0.046 | 4.1 / 6.2 | 6.17–6.22 m | 0.44 (−0.27) |
| **`kSurfaceFlux 0.1` with the roller** | 1.01 | 0.032 | +0.012 | 0.073 / 0.090 / 0.066 | 11.5 / 12.5 | 6.12–6.20 m | 0.55 (−0.43) |
| roller with `rollerMomentum 1` | 1.41 | 0.032 | +0.002 | 0.041 / 0.061 / 0.052 | 2.6 / 6.9 | 6.15–6.20 m | 0.43 (−0.28) |
| **`kSurfaceFlux 0.1` with the roller and `rollerMomentum 1`** | 0.94 | 0.026 | +0.013 | 0.068 / 0.092 / 0.069 | 10.9 / 14.3 | 6.10–6.20 m | 0.57 (−0.45) |
| **`kSurfaceFlux 0.05` with the roller and `rollerMomentum 1`** | 1.04 | 0.026 | +0.011 | 0.056 / 0.082 / 0.061 | 7.7 / 11.4 | 6.10–6.17 m | 0.54 (−0.43) |

Mean velocity below z/h = −0.25 relative to the measured one, station by
station:

| x | 6.67 m | 7.28 m | 7.88 m | 8.49 m | 9.11 m | 9.72 m |
|---|---|---|---|---|---|---|
| closure alone, 5 layers | 1.39 | 0.66 | 0.65 | 0.35 | 0.59 | 0.48 |
| `kSurfaceFlux 0.1`, 5 layers | 1.17 | 0.54 | 0.48 | 0.29 | 0.32 | 0.30 |
| roller, 5 layers | 1.85 | 1.15 | 1.21 | 0.59 | 0.84 | 0.59 |
| `kSurfaceFlux 0.1` with the roller, 5 layers | 1.63 | 0.98 | 0.90 | 0.50 | 0.61 | 0.48 |
| roller with `rollerMomentum 1`, 5 layers | 1.51 | 1.16 | 1.28 | 0.61 | 0.90 | 0.61 |
| `kSurfaceFlux 0.1` with the roller and `rollerMomentum 1`, 5 layers | 1.36 | 0.99 | 0.96 | 0.51 | 0.67 | 0.49 |
| `kSurfaceFlux 0.05` with the roller and `rollerMomentum 1`, 5 layers | 1.36 | 1.02 | 1.01 | 0.53 | 0.72 | 0.52 |
| closure alone, 10 layers | 1.59 | 0.68 | 0.63 | 0.34 | 0.49 | 0.44 |
| `kSurfaceFlux 0.1`, 10 layers | 1.35 | 0.56 | 0.49 | 0.30 | 0.31 | 0.30 |
| `kSurfaceFlux 0.1` with the roller, 10 layers | 1.70 | 0.94 | 0.93 | 0.51 | 0.62 | 0.49 |
| roller with `rollerMomentum 1`, 10 layers | 1.58 | 1.06 | 1.26 | 0.63 | 0.88 | 0.62 |
| `kSurfaceFlux 0.1` with the roller and `rollerMomentum 1`, 10 layers | 1.42 | 0.92 | 0.97 | 0.52 | 0.67 | 0.51 |
| `kSurfaceFlux 0.05` with the roller and `rollerMomentum 1`, 10 layers | 1.43 | 0.95 | 1.03 | 0.54 | 0.71 | 0.53 |

![turbulence with the flux of k](doc/figures/tk_kflux_tke.png)

*Turbulent kinetic energy on Ting & Kirby's beach, five layers: the k–ω
closure alone, with the flux of k (C = 0.25 and 0.1), with the roller
and its momentum flux (`rollerFlux 0.9; rollerStress 1; rollerMomentum
1;`), and with C = 0.05 and that roller. Time means at fixed σ, plotted
at the mean height of each level.*

![undertow with the flux of k](doc/figures/tk_kflux_undertow.png)

*Undertow on Ting & Kirby's beach, five layers: the closure alone, with
the flux of k (C = 0.1), with the roller and its momentum flux
(`rollerFlux 0.9; rollerStress 1; rollerMomentum 1;`), and with the flux
of k (C = 0.1 and 0.05) and that roller.*

**A surface without tangential stress changed little.** With five layers
the strongest undertow was 1.02 of the measured one (1.03 with
`zeroGradient`), the rms difference stayed at 0.037 √(gh), the mean
velocity below the trough moved by 0.03 of the measured one or less at
every station, the turbulence below the trough by 0.002 or less, the edge
by 0.03 m and the heights after 7 m by 0.03 cm. With ten layers the
undertow moved by 0.04 of the measured one or less and the turbulence by
0.001, while the waves broke 0.05 to 0.07 m later and the heights after 7
m came 0.03 cm closer to the measured ones. The traction that
`zeroGradient` leaves at the surface is ν_t ∂u_n/∂s, the eddy viscosity
times the gradient of the normal velocity along the surface, small next to
the momentum that the fronts lose. NHFOAM discretises the stress on the
faces of the σ-mesh as they lie, with the non-orthogonal correction, so no
terms of a coordinate transformation are left for the surface condition to
unbalance, and the eddy viscosity of its closure under the fronts was too
small (2 to 3·10⁻³ h√(gh) at 7.28 m), not too large as in the original
NHWAVE.

**The flux of k brings the turbulence of the inner surf zone to its
measured level.** With C = 0.1 the turbulence below the trough at 7.88
and 9.72 m was 0.070 and 0.051 with five layers and 0.074 and 0.057 with
ten (measured 0.065 at the two stations, the closure alone 0.027 and
0.014 to 0.015), and from 7.88 m on its profiles follow the measured ones
over the depth. At 7.28 m, 0.9 m after the measured breaking point, it
was 0.070 to 0.072, about twice the measured 0.038. The measured
turbulence builds up over the first metre and a half after breaking,
while the waves of the model break 0.2 to 0.45 m before the measured
point and the flux reaches its full share within about a metre. C = 0.25
gave 0.069 to 0.095, too much from 7.28 to 8.49 m. The eddy viscosity at
7.28 m rose from 2 to 3·10⁻³ h√(gh) to 11 to 14·10⁻³ h√(gh), about the
M = 0.01 of the undertow models (Svendsen & Putrevu 1990).

**With the flux alone the undertow was weaker.** It became nearly uniform
over the depth and half the measured one (strongest undertow 0.49 and 0.56
of the measured one with C = 0.1, and the mean below the trough 0.29 to
0.56 of the measured one after 7 m). Only in the transition region did it
come closer, at 6.67 m to 1.17 and 1.35 times the measured mean below the
trough, from 1.39 and 1.59. In a closed flume the mean flow below the
trough returns what the waves and the roller carry onshore above it
(6.32). With the closure alone the upper layers carried an onshore mean
flow that stood in for the roller. The mixing spreads that flow over the
depth, as breaking reduced the vertical shear in the model of Feddersen &
Trowbridge (2005), and the water below the trough then returns the mass
flux of the waves alone.

**With the roller the flux of k improved the undertow.** The mass flux and
the stress of the roller (6.32, 6.34) give the water above the trough the
roller's mass and momentum. With `rollerFlux 0.9; rollerStress 1;` the rms
difference of the undertow fell from 0.040 and 0.035 √(gh) without the
flux of k to 0.031 and 0.032 √(gh) with it (five and ten layers), and the
strongest undertow, at the bed, from 1.53 and 1.46 times the measured one
to 1.00 and 1.01. With the momentum flux of the roller as well
(`rollerMomentum 1`, 6.36) the rms difference fell from 0.037 and 0.032
√(gh) to 0.026 √(gh) with five and ten layers, the strongest undertow from
1.50 and 1.41 times the measured one to 0.96 and 0.94 of it, and the mean
below the trough at 6.67 m from 1.51 and 1.58 to 1.36 and 1.42 times the
measured one. The roller's stress and momentum flux push the water above
the trough onshore. Without the flux of k the closure keeps that momentum
near the surface, the upper layers run onshore and the return flow is
strongest at the bed, the too sheared profile of Derakhti et al. (2016b).
The turbulence of the fronts mixes it down. With C = 0.1 the turbulence
below the trough was 0.058 to 0.092 from 7.88 m on, 0.9 to 1.5 times the
measured one, where the roller alone had raised that of the closure to
0.041 to 0.064, 0.6 to 1.1 of it. Half the share, C = 0.05, gave the same
undertow with the roller and its momentum flux (0.026 √(gh) rms, strongest
undertow 1.07 and 1.04 of the measured one), the turbulence 0.8 to 1.3
times the measured one from 7.88 m on and the heights after 7 m 0.02 to
0.03 cm closer. The mass flux of the roller without its stress gave 0.031
and 0.034 √(gh), with the sheared profiles and the turbulence of the
closure alone, and the flux of k did not improve it (0.035 √(gh) with five
layers). The undertow set of 6.36, with `verticalViscosity 0.01` in place
of the closure, differed by 0.022 and 0.026 √(gh) with three and ten
layers (with the onset of that time). Two errors stay, in the transition
region, where the mean undertow below the trough at 6.67 m is 1.36 to 1.42
times the measured one with the momentum flux of the roller (1.63 to 1.70
without it), and in the inner surf zone from 8.49 m on, where it is half
of it (0.48 to 0.67).

**The heights** after 7 m were 0.07 to 0.15 cm rms further from the
measured ones with the flux of k than without it (0.55 to 0.62 cm against
0.43 to 0.54 cm) and 0.06 to 0.17 cm lower on average, with the larger
eddy viscosity under the fronts. The edge moved by 0.05 m at most and the
mean level by 0.03 cm rms or less.

The flux of k needs the k–ω closure, which the default set does not use,
and the two options stay off by default. C = 0.1 fits the turbulence of
this beach with the closure alone and C = 0.05 with the roller, and
neither has been tested on other beaches. A regression case (`tkk`: `tkw`
with `kOmegaLF`, `kSurfaceFlux 0.1` and `nhStressFreeVelocity` on the
surface) repeats the continuous run to 5·10⁻¹¹ m after a restart (the
gauges exactly) and the serial run to 3·10⁻⁷ m on two processors. The
other cases are unchanged. `validation/tk_kflux.py <dir>` builds the runs
of this section, and `plot_tke.py` and `plot_undertow.py` draw the
figures.

### 6.43 The flux of k and the roller on other beaches: Okayasu & Katayama, Hansen & Svendsen and the submerged breakwater

The set of 6.42 (the k–ω closure `kOmegaLF`, `kSurfaceFlux 0.05;
rollerFlux 0.9; rollerStress 1; rollerMomentum 1;`) was found on Ting &
Kirby's beach. Here it runs unchanged on three cases that did not set
it. The undertow of regular and random waves on the 1/20 slope of Okayasu
& Katayama (1992) tests it against velocities, and the wave heights of
Hansen & Svendsen (1979) and of the submerged breakwater of Hieu &
Tanimoto (2006) test whether it does harm where only heights were
measured. On the beaches the closure runs have wall functions on a
no-slip bed and no quadratic friction, as in 6.42. The script is
`validation/kflux_beaches.py`.

**Okayasu & Katayama (1992).** The flume, the waves and the measured
profiles are those of 6.37, here with five layers and the present default
breaking set (60 s of regular waves averaged from 30 s, 330 s of random
waves averaged from 90 s). The table has the ratio of the mean model
velocity at the measured points of each line to the measured mean, the
same for all the points, and the rms difference of all the points. Its
first row of each kind of wave is the best run of 6.37 (three layers,
`verticalViscosity 0.01`, the roller with its momentum flux).

| run | −4.0 m | −3.0 m | −2.4 m | −1.8 m | −1.2 m | −0.6 m | all points | rms [cm/s] |
|---|---|---|---|---|---|---|---|---|
| regular, three layers, set of 6.37 | 0.82 | 1.05 | 1.45 | 0.89 | 1.11 | 0.55 | 0.96 | 3.78 |
| regular, closure alone | 0.95 | 1.42 | 1.78 | 0.52 | 0.43 | 0.23 | 0.77 | 5.75 |
| regular, closure with the roller | 0.95 | 1.42 | 1.70 | 0.96 | 1.32 | 0.66 | 1.13 | 5.17 |
| regular, **closure, roller and `kSurfaceFlux 0.05`** | 0.96 | 1.43 | 1.49 | 0.85 | 1.01 | 0.54 | 0.98 | 4.59 |
| random, three layers, set of 6.37 | 0.98 | 1.03 | 1.40 | 1.14 | 1.03 | 1.13 | 1.11 | 1.79 |
| random, closure alone | 1.10 | 1.13 | 1.35 | 0.89 | 0.64 | 0.78 | 0.89 | 1.66 |
| random, closure with the roller | 1.10 | 1.07 | 1.44 | 1.17 | 1.05 | 1.28 | 1.17 | 2.19 |
| random, **closure, roller and `kSurfaceFlux 0.05`** | 1.08 | 1.04 | 1.35 | 1.07 | 0.94 | 1.14 | 1.08 | 1.63 |

![undertow of regular and random waves with the flux of k](doc/figures/okayasu1992_kflux.png)

*Undertow of regular and random waves on the 1/20 slope of Okayasu and
Katayama (1992): the best run of 6.37 with three layers, and five layers
with the closure alone, with the roller, and with the roller and the flux
of k. 10 cm/s is drawn as 0.3 m.*

The flux of k did on this beach what it did on Ting & Kirby's. With the
roller and without the flux the closure kept the roller's momentum near
the surface and the return flow at the bed was too strong. The flux
brought the rms difference from 5.17 to 4.59 cm/s with regular waves and
from 2.19 to 1.63 cm/s with random waves, and the undertow of the inner
lines at −1.8 and −1.2 m to 0.85 and 1.01 of the measured one (regular)
and to 1.07 and 0.94 (random). With random waves the set gave the
smallest difference of all the runs on this beach, 1.63 cm/s against
1.79 cm/s for the best run of 6.37, with C as it was set on Ting &
Kirby's beach. The closure alone came as close in rms (1.66 cm/s) but
with 0.64 to 0.89 of the measured undertow on the three inner lines,
where the set had 0.94 to 1.14.

With regular waves the three-layer run of 6.37 stayed better, 3.78 cm/s
against 4.59 cm/s. One part of the difference lies before the breaking
point. At −3.0 m, 0.5 m before it, all three closure runs gave 1.42 times
the measured mean (rms 2.1 cm/s, against 0.8 cm/s with three layers).
Their return flow was strongest in the lower half of the depth (−5 cm/s),
where the measured one is strongest under the troughs and falls to
−0.6 cm/s at the bed, and no breaking option acts there. The other part
is the line just after the breaking point at −2.4 m, 1.49 times the
measured mean with the set, as with every run of 6.37 (1.45 to 1.70).
The regular waves broke at −2.5 to −2.4 m (largest height 10.1 to
10.6 cm, against 9.75 cm with three layers and the breaking point of the
flume at −2.45 m). The random waves had H1/3 = 8.7 to 9.0 cm on the flat
bed, 4 to 9% above the measured 8.28 cm, with the input of 6.37.

**Hansen & Svendsen (1979)**, test 061071 with stream-function waves as
in 6.38 (measured largest height 10.4 cm at 8.22 m; rms and mean
difference of the height before 7 m and after 8.3 m):

| run | largest H | seaward edge of breaking | rms before 7 m [cm] | rms after 8.3 m [cm] |
|---|---|---|---|---|
| 5 layers, default set | 10.4 cm at 7.90 m | 8.21–8.29 m | 0.31 (+0.16) | 0.55 (−0.14) |
| 5 layers, closure alone | 10.6 cm at 8.10 m | 8.29–8.31 m | 0.30 (+0.16) | 0.49 (+0.00) |
| 5 layers, **closure, roller and `kSurfaceFlux 0.05`** | 10.7 cm at 8.20 m | 8.25–8.29 m | 0.30 (+0.16) | 0.53 (−0.00) |
| 10 layers, default set | 10.0 cm at 7.80 m | 8.13–8.47 m | 0.31 (+0.18) | 0.45 (−0.11) |
| 10 layers, closure alone | 11.5 cm at 8.50 m | 8.53–8.55 m | 0.26 (+0.17) | 0.77 (+0.64) |
| 10 layers, **closure, roller and `kSurfaceFlux 0.05`** | 11.5 cm at 8.40 m | 8.47–8.49 m | 0.26 (+0.15) | 0.58 (+0.50) |

![wave heights with the flux of k](doc/figures/kflux_hansen_svendsen.png)

*Wave height on Hansen & Svendsen's beach with five and ten layers: the
default set, the k–ω closure alone, and the closure with the roller and
the flux of k.*

With five layers the set did no harm. The heights after 8.3 m were within
0.53 cm rms of the measured ones (0.55 cm with the default set) and the
largest height came at 8.20 m, 0.02 m from the measured place. With ten
layers the closure delayed breaking on this beach. The waves grew to
11.5 cm, 1.1 cm above the measured largest height, and broke 0.2 to 0.3 m
after the measured point, so the heights after 8.3 m were 0.5 to 0.6 cm
too large. The flux of k and the roller took a quarter of that error back
(0.77 to 0.58 cm rms), and the default set without the closure stayed
closer (0.45 cm). The late breaking belongs to the closure with ten
layers, which on Ting & Kirby's beach moved the breaking point the other
way (6.32).

**The submerged breakwater** (6.35; the closure with the turbulence of
the pores, slip bed as there):

| run | rms of H/H_i (mean) | H/H_i behind | mean rms at the six gauges [mm] |
|---|---|---|---|
| measured | | 0.752 | |
| default set, 10 layers | 0.076 (+0.011) | 0.680 | 17.5 |
| closure, 10 layers | 0.076 (+0.010) | 0.678 | 17.5 |
| closure, roller and `kSurfaceFlux 0.05`, 10 layers | 0.076 (+0.010) | 0.678 | 17.5 |
| default set, 5 layers | 0.090 (−0.040) | 0.572 | 17.8 |
| closure, 5 layers | 0.090 (−0.040) | 0.571 | 17.8 |
| closure, roller and `kSurfaceFlux 0.05`, 5 layers | 0.090 (−0.040) | 0.571 | 17.8 |
| `persistence crest`, onset 0.6, 10 layers (6.35) | 0.054 (−0.020) | 0.646 | 17.5 |
| the same with the closure | 0.054 (−0.020) | 0.644 | 17.5 |
| the same with the closure, roller and `kSurfaceFlux 0.05` | 0.054 (−0.020) | 0.645 | 17.5 |

The breakwater does not test the set. With the present default no column
met the onset on the crest, with ten layers (onset 1.0, 6.38) or with
five (0.7), so the default run with ten layers equals the run without a
breaking model of 6.35 (0.076, 0.680), and the roller and the flux of k,
which act in breaking columns only, changed nothing. With five layers the
waves lost height without a breaking column (0.57 H_i behind). With
SWASH's rule and the onset 0.6, the best set of 6.35, columns broke in
174 of the 10 000 time steps and over 0.12 m of the flume, and the
closure, the roller and the flux of k changed the height behind by
0.002 H_i or less.

**What the three cases say.** The flux of k with the roller carried over
to a second beach without retuning. It improved the undertow of regular
and random waves against the closure with the roller alone, and with
random waves it gave the best undertow of all the runs. Three limits
remain. With regular waves the three-layer set of 6.37 with a constant
vertical viscosity is still 0.8 cm/s closer. With ten layers the closure
delays breaking on Hansen & Svendsen's beach and the heights of the surf
zone are 0.13 cm rms further from the measured ones than with the default
set. The undertow before the breaking point, which with five layers and
the closure is 1.4 times the measured one at −3.0 m, is outside the reach
of any breaking option. Only one random record was run (seed 1),
and the turbulence itself was not measured on these beaches.

### 6.44 A length scale at the surface of the fronts, and the bed under the closure

Three things were left open by 6.42 and 6.43: the turbulence of the first
metre after breaking, which runs ahead of the measured one, the late
breaking of the k–ω closure with ten layers on Hansen & Svendsen's beach,
and its undertow before the breaking point on Okayasu & Katayama's slope.
A surface condition for ω was tried for the first. The other two turned
out to come from the bed.

**A length scale at the surface** (`kSurfaceLength L`, with
`kSurfaceFlux`). The flux of k of 6.42 leaves ω free at the surface, so
the closure chooses the length scale of the turbulence it lets in.
Feddersen & Trowbridge (2005) set a roughness length z₀ of the surface as
a share of the wave height. With `kSurfaceLength L` the surface cell of
the columns that take the flux of k keeps

    ω ≥ √k / (C_μ^¼ κ (L a + Δz/2)),

the ω of a mixing length κ (z₀ + z′) with z₀ = L a, a the rise of the
surface since the last trough, at the centre of the cell Δz/2 below the
surface. The default 0 leaves ω free.

On Ting & Kirby's beach (five layers, the closure with `kSurfaceFlux
0.05` and the roller with its momentum flux, the columns of the table of
6.42):

| L | undertow | rms | mean | (k/gh)^½ at 7.28 / 7.88 / 9.72 m | ν_t at 7.28 / 8.49 m | H after 7 m |
|---|---|---|---|---|---|---|
| lab | 1 | | | 0.038 / 0.065 / 0.065 | | |
| ω free (6.42) | 1.07 | 0.026 | +0.011 | 0.062 / 0.078 / 0.054 | 8.3 / 11.0 | 0.60 (−0.51) |
| 10 | 1.07 | 0.026 | +0.011 | 0.062 / 0.078 / 0.054 | 8.3 / 11.0 | 0.60 (−0.51) |
| 3 | 1.23 | 0.028 | +0.007 | 0.055 / 0.069 / 0.050 | 6.2 / 7.1 | 0.57 (−0.48) |
| 1 | 1.50 | 0.035 | +0.002 | 0.050 / 0.063 / 0.046 | 3.8 / 4.5 | 0.53 (−0.44) |
| 0.3 | 1.67 | 0.042 | −0.003 | 0.048 / 0.060 / 0.044 | 2.9 / 3.5 | 0.51 (−0.42) |
| 0.1 | 1.75 | 0.046 | −0.005 | 0.047 / 0.059 / 0.044 | 2.5 / 3.2 | 0.51 (−0.41) |
| the roller without the flux of k (6.42) | 1.50 | 0.037 | +0.002 | 0.045 / 0.062 / 0.046 | 2.6 / 5.7 | 0.49 (−0.39) |

The condition does what it should to the turbulence and takes the
undertow back. With z₀ of 0.1 to 1 times the rise, the range of Feddersen
& Trowbridge, the turbulence at 7.28 m fell from 1.6 to 1.2 to 1.3 times
the measured one, but the eddy viscosity fell to 2.5 to 4.5·10⁻³ h√(gh),
the strongest undertow rose to 1.5 to 1.75 times the measured one and the
rms difference to 0.035 to 0.046 √(gh), the run of the roller without the
flux of k or worse. The gain of 6.42 came from an eddy viscosity of about
10⁻² h√(gh) under the fronts, which needs a length scale of the order of
the depth, and a length scale tied to the roller's height does not give
it with this closure. L = 3 is a middle (1.45 times the measured
turbulence at 7.28 m, rms 0.028 √(gh), strongest undertow 1.23), L = 10
changes nothing, and no value lowered the turbulence of the first metre
without giving up part of the undertow. The option stays in the solver,
off by default.

**The bed under the closure.** The closure runs of 6.31, 6.32, 6.42 and
6.43 had wall functions on a no-slip bed and no quadratic friction. With
the bottom layer 2 to 4 cm thick, a slip bed with the quadratic friction
(Cd = 0.006 on Ting & Kirby's and Okayasu & Katayama's beaches, none on
Hansen & Svendsen's as in its default run) and the wall functions for k
and ω kept gave on Ting & Kirby's beach:

| run | undertow | rms | mean | (k/gh)^½ at 7.28 / 7.88 / 9.72 m | edge | H after 7 m |
|---|---|---|---|---|---|---|
| lab | 1 | | | 0.038 / 0.065 / 0.065 | 6.40 m | |
| closure alone, no-slip bed (6.42), 5 layers | 1.03 | 0.037 | +0.022 | 0.032 / 0.027 / 0.015 | 5.97–6.02 m | 0.54 (−0.45) |
| closure alone, slip bed, 5 layers | 1.18 | 0.040 | +0.014 | 0.036 / 0.027 / 0.009 | 6.25–6.42 m | 0.34 (−0.10) |
| set of 6.42, no-slip bed, 5 layers | 1.07 | 0.026 | +0.011 | 0.062 / 0.078 / 0.054 | 5.92–6.02 m | 0.60 (−0.51) |
| **set of 6.42, slip bed, 5 layers** | 1.07 | 0.025 | +0.009 | 0.056 / 0.077 / 0.054 | 6.10–6.20 m | 0.48 (−0.36) |
| set of 6.42, no-slip bed, 10 layers | 1.04 | 0.026 | +0.011 | 0.056 / 0.082 / 0.061 | 6.10–6.17 m | 0.54 (−0.43) |
| **set of 6.42, slip bed, 10 layers** | 1.01 | 0.026 | +0.011 | 0.055 / 0.081 / 0.061 | 6.12–6.17 m | 0.52 (−0.41) |

on Hansen & Svendsen's beach (the columns of 6.43):

| run | largest H | seaward edge of breaking | rms before 7 m [cm] | rms after 8.3 m [cm] |
|---|---|---|---|---|
| 5 layers, default set | 10.4 cm at 7.90 m | 8.21–8.29 m | 0.31 (+0.16) | 0.55 (−0.14) |
| 5 layers, closure alone, no-slip bed | 10.6 cm at 8.10 m | 8.29–8.31 m | 0.30 (+0.16) | 0.49 (+0.00) |
| 5 layers, closure alone, slip bed | 10.6 cm at 8.20 m | 8.21–8.25 m | 0.31 (+0.16) | 0.54 (−0.15) |
| 5 layers, set, no-slip bed | 10.7 cm at 8.20 m | 8.25–8.29 m | 0.30 (+0.16) | 0.53 (−0.00) |
| 5 layers, **set, slip bed** | 11.4 cm at 8.20 m | 8.21 m | 0.32 (+0.16) | 0.56 (−0.15) |
| 10 layers, default set | 10.0 cm at 7.80 m | 8.13–8.47 m | 0.31 (+0.18) | 0.45 (−0.11) |
| 10 layers, closure alone, no-slip bed | 11.5 cm at 8.50 m | 8.53–8.55 m | 0.26 (+0.17) | 0.77 (+0.64) |
| 10 layers, closure alone, slip bed | 11.3 cm at 8.30 m | 8.37–8.41 m | 0.31 (+0.18) | 0.30 (+0.12) |
| 10 layers, set, no-slip bed | 11.5 cm at 8.40 m | 8.47–8.49 m | 0.26 (+0.15) | 0.58 (+0.50) |
| 10 layers, **set, slip bed** | 11.6 cm at 8.30 m | 8.39–8.41 m | 0.32 (+0.18) | 0.39 (+0.26) |

and on Okayasu & Katayama's slope (five layers, the columns of 6.43):

| run | −4.0 m | −3.0 m | −2.4 m | −1.8 m | −1.2 m | −0.6 m | all points | rms [cm/s] |
|---|---|---|---|---|---|---|---|---|
| regular, three layers, set of 6.37 | 0.82 | 1.05 | 1.45 | 0.89 | 1.11 | 0.55 | 0.96 | 3.78 |
| regular, default set without the closure | 0.95 | 1.21 | 0.91 | 1.06 | 1.88 | 0.37 | 1.03 | 5.18 |
| regular, closure alone, no-slip bed | 0.95 | 1.42 | 1.78 | 0.52 | 0.43 | 0.23 | 0.77 | 5.75 |
| regular, closure alone, slip bed | 0.94 | 1.16 | 1.26 | 0.57 | 0.42 | 0.21 | 0.66 | 4.54 |
| regular, set, no-slip bed | 0.96 | 1.43 | 1.49 | 0.85 | 1.01 | 0.54 | 0.98 | 4.59 |
| regular, **set, slip bed** | 0.91 | 1.16 | 1.37 | 0.85 | 1.03 | 0.55 | 0.94 | 3.76 |
| random, three layers, set of 6.37 | 0.98 | 1.03 | 1.40 | 1.14 | 1.03 | 1.13 | 1.11 | 1.79 |
| random, set, no-slip bed | 1.08 | 1.04 | 1.35 | 1.07 | 0.94 | 1.14 | 1.08 | 1.63 |
| random, **set, slip bed** | 1.08 | 1.04 | 1.35 | 1.07 | 0.94 | 1.11 | 1.07 | 1.55 |

![undertow with the closure on a slip bed](doc/figures/okayasu1992_bed.png)

*Undertow on the 1/20 slope of Okayasu and Katayama (1992): the best run
of 6.37 with three layers, and five layers with the set of 6.42 on a
no-slip bed and on a slip bed with the quadratic friction. 10 cm/s is
drawn as 0.3 m.*

![wave heights with the closure on a slip bed](doc/figures/kflux_bed_hansen_svendsen.png)

*Wave height on Hansen & Svendsen's beach with five and ten layers: the
default set, the set of 6.42 on a no-slip bed, and the closure alone and
the set on a slip bed.*

The two open items of 6.43 came from the no-slip bed. On Hansen &
Svendsen's beach with ten layers the waves of the closure on a slip bed
had their largest height at 8.30 m (8.40 to 8.50 m with the no-slip bed,
measured 8.22 m), and the heights after 8.3 m were within 0.30 cm rms of
the measured ones with the closure alone and 0.39 cm with the set, from
0.77 and 0.58 cm, and closer than the default set without the closure
(0.45 cm). On Okayasu & Katayama's slope the undertow 0.5 m before the
breaking point fell from 1.42 to 1.16 times the measured mean, next to
1.21 with five layers and no closure. With the no-slip bed the bottom
cell there carried −4.0 cm/s and with the slip bed −1.9 cm/s, where the
lowest measured point, 0.7 cm above the bed, has −0.6 cm/s. With the slip
bed the set gave 3.76 cm/s rms with regular waves, as close as the
three-layer run of 6.37 (3.78 cm/s), and 1.55 cm/s with random waves
(1.63 cm/s with the no-slip bed, 1.79 cm/s in 6.37), the smallest
difference of all the runs for each kind of wave.

On Ting & Kirby's beach with five layers the slip bed moved the edge of
breaking shoreward, from 5.97–6.02 m to 6.25–6.42 m with the closure
alone and from 5.92–6.02 m to 6.10–6.20 m with the set (measured 6.40 m).
The heights after 7 m came from 0.54 to 0.34 cm rms and from 0.60 to
0.48 cm, and the undertow of the set stayed where it was (0.025 √(gh)
rms, strongest undertow 1.07 of the measured one). With ten layers the
set changed little (edge 6.12–6.17 m, heights 0.52 cm, undertow
0.026 √(gh)). So the early breaking of the closure with five layers
(6.31) belonged to the no-slip bed too.

Section 6.45 looks at why the wall functions on a no-slip bed do this
with bottom cells 2 to 4 cm thick, and at the bed shear stress of the
slip bed.

**Where this leaves the three items.** The turbulence of the first metre
after breaking is still 1.5 times the measured one at 7.28 m, and the
surface condition for ω lowers it only at the cost of the undertow. The
late breaking with ten layers and the undertow before breaking are
largely gone with the slip bed (on Hansen & Svendsen's beach that bed
had no friction, and with it the late breaking is back, 6.45). What
stays is the largest height of the
closure on Hansen & Svendsen's beach, 0.9 to 1.2 cm above the measured
10.4 cm, the line just after the breaking point (1.37 times the measured
undertow on Okayasu & Katayama's slope with regular waves, 1.41 at 6.67 m
on Ting & Kirby's beach) and the inner surf zone of Ting & Kirby's beach
(half the measured undertow from 8.49 m on). The closure runs of the
flumes should use the slip bed with the quadratic friction when the
bottom cells are centimetres thick. `validation/tk_kflux.py` and
`validation/kflux_beaches.py` build the runs of this section, and the
regression case `tkk` now has `kSurfaceLength 3` as well.

### 6.45 The bed under the closure: the bed shear stress of the slip bed, and why the wall functions fail on thick cells

Section 6.44 left two things open. It did not say why wall functions on
a no-slip bed move the breaking point and the undertow when the bottom
cells are 2 to 4 cm thick, and it did not compare the bed shear stress of
the slip bed that replaced them. This section does it on Ting & Kirby's
beach, with a record of the bed shear stress that the solver now writes,
and looks at what follows for sediment.

**The record** (`gaugeBedStress yes`). With this switch the solver writes
`postProcessing/gauges/<t0>/tauBed.dat`, the horizontal components of the
bed shear stress over the density at the gauge columns, as the momentum
equation has it in each step. It is the sum of the quadratic friction
C_d |u_h| u of the bottom cell (`bottomFriction`, with the speed of the
step before) and of the stress (ν + ν_t) ∂u/∂n of the bottom patch, which
a no-slip bed has with a wall function or without one and a slip bed has
not. `gaugeVelocity yes` writes the velocity of the bottom layer next to
it.

**Runs.** All runs are on the measured bed with the present default
breaking set and the closure `kOmegaLF`, 60 s, with the means and the
records of the last ten periods at 15 stations. The beds are a slip bed
with C_d = 0, 0.0015, 0.003, 0.006 and 0.012, the wall functions on a
no-slip bed (the bed of 6.31 to 6.43), the same with C_d = 0.006 added,
and the wall functions on layers graded towards the bed (the lowest
fifth of the depth in five cells that grow by a factor 8, four uniform
layers above, so the bottom cell is 1.1% of the depth and its centre 1.2
to 1.9 mm above the bed). Two more runs have the set of 6.42 on the slip
bed with C_d = 0.006 and on the no-slip bed, and three have ten layers.
`validation/bed_stress.py` builds the runs, prints the tables and draws
the figures.

**What the stress should be.** With velocity amplitudes of 0.23 to 0.43 m/s and
a period of 2 s the Reynolds number of the boundary layer, Re = U_w A/ν
with A = U_w T/2π, is 2·10⁴ to 6·10⁴ along this beach. On a smooth bed
the boundary layer is then laminar, since Jensen et al. (1989) saw the
first turbulence at about 10⁵. Its stress follows from the velocity above it
without a constant to choose. Each harmonic U cos ωt carries
√(νω) U cos(ωt + π/4), which is the friction factor f_w = 2/√Re with a
lead of 45°. `bed_stress.py` sums the harmonics of the recorded velocity
of the bottom cell, taking the false bottom of the flume as smooth. The
boundary layer is a few Stokes lengths √(2ν/ω) = 0.8 mm thick, so the
bottom cell of five layers (centre 2.1 to 3.5 cm above the bed before
breaking) is outside it. After breaking the turbulence of the fronts can
reach the bed, and the laminar value is then a lower bound of the
oscillating part. Ting & Kirby did not measure the bed shear stress.

| x [m] | h [cm] | u_b at the crest / trough, slip bed [cm/s] | laminar | slip bed, C_d = 0.006 | no-slip bed, wall functions | no-slip bed, bottom cell 1.1% of the depth |
|---|---|---|---|---|---|---|
| 2.00 | 32.0 | 34.9 / −24.8 | 7.1 / −3.9 | 7.3 / −3.7 (1.02) | 1.3 / −1.0 (0.18) | 3.9 / −2.2 (0.55) |
| 4.00 | 26.3 | 41.0 / −24.0 | 9.1 / −4.3 | 10.1 / −3.5 (1.11) | 1.7 / −1.1 (0.19) | 5.7 / −2.1 (0.61) |
| 5.50 | 22.0 | 45.9 / −22.9 | 11.0 / −4.6 | 12.7 / −3.2 (1.16) | 2.5 / −1.7 (0.23) | 7.3 / −2.2 (0.65) |
| 6.67 | 18.7 | 44.8 / −37.3 | 20.2 / −5.1 | 12.1 / −8.3 (0.60) | 4.6 / −3.5 (0.23) | 7.6 / −5.5 (0.33) |
| 7.89 | 15.2 | 37.3 / −33.0 | 16.9 / −4.4 | 8.4 / −6.6 (0.49) | 2.2 / −2.4 (0.15) | 17.4 / −3.4 (0.58) |
| 9.11 | 11.7 | 28.5 / −30.7 | 12.1 / −3.3 | 4.9 / −5.7 (0.40) | 1.2 / −1.7 (0.11) | 15.1 / −3.5 (0.58) |

*Bed shear stress over the density at the crest / trough [10⁻⁴ m²/s²],
means of the last ten periods, the closure alone with five layers and
with the graded layers. Laminar: under the velocity of the slip bed. In
brackets the stress at the crest over the laminar one under the run's own
velocity.*

![bed shear stress](doc/figures/bed_stress_tingkirby.png)

*Velocity of the bottom cell and bed shear stress over a wave period
before breaking (4.0 m), just after it (6.67 m) and in the inner surf
zone (8.50 m): the slip bed with C_d = 0.006, the wall functions on a
no-slip bed with five uniform layers and with the bottom cell 1.1% of
the depth, and the laminar boundary layer under the velocity of the slip
bed.*

Before breaking the slip bed with C_d = 0.006 gave 0.94 to 1.16 of the
laminar stress at the crest and 0.66 to 0.94 at the trough. This is a
coincidence of the scale, where the laminar stress is 5.2 to
6.4·10⁻³ u_b² at the crest of these waves. The slip bed has the stress in phase with the
velocity, without the lead of 45°. The wall functions on the no-slip bed
gave 0.16 to 0.23 of the laminar stress at the crest (1.1 to 1.4·10⁻³
u_b²) and 0.21 to 0.37 at the trough. After breaking the laminar stress
at the crest rises to 8 to 16·10⁻³ u_b², since the front is steep. The
slip bed had 0.37 to 0.77 of it and the wall functions 0.10 to 0.34. At
the trough the slip bed had 1.4 to 2.4 times the laminar stress, which
does not feel the undertow, and a mean stress of −0.6 to −3.4·10⁻⁴ m²/s²
against the undertow (−0.3 to −2.2·10⁻⁴ with the wall functions). With
the set of 6.42 the numbers were close to these: 0.93 to 1.12 of the
laminar stress at the crest before breaking on the slip bed and 0.16 to
0.22 on the no-slip bed, 0.23 to 0.85 and 0.20 to 0.33 after it.

**Why the wall functions give a fifth.** The wall function takes the
stress from the log law between the bed and the centre of the bottom
cell, with the friction velocity of the turbulent kinetic energy of that
cell: τ_b = C_μ^¼ √k κ u_b / ln(E y⁺), y⁺ = C_μ^¼ √k y/ν. Two things
go wrong when the cell is centimetres thick.

- The k of the cell does not follow the wave. Its production and
  dissipation in the wall cell bring it to equilibrium over
  κ y/(C_μ^½ u_*) = 3.5 to 6 s with y = 2.3 to 3.2 cm, two to three wave
  periods. It stays near its mean (√k = 1.4 to 1.7 cm/s at 2 to 5 m),
  and the stress is linear in the velocity, τ_b = c u_b with c = 4 to
  5·10⁻⁴ m/s at the crest and at the trough, which the mean k of the
  cell gives within 7%.
- The log law itself is too weak there. In equilibrium with the velocity
  of the crest it gives 2.3·10⁻³ u_b² at 3.2 cm, 0.4 of the laminar
  stress, since it lets the velocity grow up to the cell centre where
  the boundary layer of a 2 s wave ends millimetres above the bed.

With the bottom cell 1.1% of the depth (y⁺ = 15 to 22) the wall
functions gave 2.8·10⁻³ u_b² at the crest, 0.53 to 0.65 of the laminar
stress. The wall functions also fill the bottom cell with the turbulence
of a log layer. Before breaking the eddy viscosity of the lower two
layers was 23 to 54 ν with the no-slip bed and 1 to 9 ν with the slip
bed, where the boundary layer of the flume is laminar and thinner than a
tenth of the cell.

**What the weak friction does.** The runs with a slip bed and a range of
friction coefficients show that the bed of 6.31 to 6.43 misbehaved
because its friction was weak, and not because of the no-slip condition
or of the turbulence of the wall functions:

| bed | 10³ τ_b/(ρ u_b²) at the crest before breaking | edge, first breaking waves [m] | edge, last ten periods [m] | mean u_b at 2.0 / 4.0 / 5.5 m [cm/s] | front steepness at 5.0 m |
|---|---|---|---|---|---|
| slip, C_d = 0 | 0 | 6.12 | 5.85–5.90 | −3.3 / −5.0 / −8.8 | 0.48 |
| slip, C_d = 0.0015 | 1.5 | 6.15 | 5.95–6.02 | −2.9 / −4.3 / −6.4 | 0.47 |
| no-slip, wall functions | 1.1–1.4 | 6.12 | 5.97–6.02 | −2.9 / −4.2 / −6.5 | 0.46 |
| slip, C_d = 0.003 | 3.0 | 6.17 | 6.10–6.15 | −2.5 / −3.6 / −4.8 | 0.44 |
| slip, C_d = 0.006 | 6.0 | 6.20 | 6.25–6.42 | −1.8 / −2.9 / −3.8 | 0.42 |
| no-slip, wall functions and C_d = 0.006 | 7.1–7.2 | 6.20 | 6.32–6.40 | −1.8 / −2.9 / −3.9 | 0.42 |
| slip, C_d = 0.012 | 12 | 6.25 | 6.32–6.55 | −1.2 / −2.3 / −3.1 | 0.42 |
| ten layers: slip, C_d = 0 | 0 | 6.32 | 5.95–6.02 | −3.5 / −4.9 / −12.4 | 0.49 |
| ten layers: no-slip, wall functions | 1.3–1.6 | 6.32 | 6.15–6.20 | −2.0 / −2.6 / −3.8 | 0.46 |
| ten layers: slip, C_d = 0.006 | 6.0 | 6.37 | 6.07–6.32 | −1.3 / −2.2 / −4.4 | 0.46 |
| measured (laminar: 5.2–6.4) | | | 6.40 | | |

*The closure alone on Ting & Kirby's beach. Edge: seaward edge of the
breaking columns. u_b: velocity of the bottom cell. Front steepness:
largest ∂η/∂t over √(gD), mean of the last ten periods.*

![breaking point against the bed friction](doc/figures/bed_stress_edge.png)

*(a) Seaward edge of breaking in each wave period. (b) The edge of the
last ten periods (mean and range) against the stress at the crest before
breaking. (c) Stress at the crest over the square of the velocity of the
bottom cell. (d) Mean velocity of the bottom cell. Five layers, the
closure alone.*

With five layers the edge of breaking moved from 5.85–5.90 m without
friction to 6.32–6.55 m with C_d = 0.012. The wall functions sit on that
line at their own stress. A slip bed with C_d = 0.0015 gave their edge
(5.95–6.02 m against 5.97–6.02 m) and their mean velocities of the bottom
cell to 0.1 cm/s. With C_d = 0.006 added, the no-slip bed gave the edge
and the velocities of the slip bed with C_d = 0.006. So the turbulence
that the wall functions put in the lower layers did not move the
breaking point, and the stress did.

The friction acts through the mean flow more than on the waves. The
first breaking waves, which meet no undertow yet, broke at 6.12 m without
friction and at 6.25 m with C_d = 0.012. The rest of the 0.6 m came
between 30 and 45 s, as the mean flow settled. Without friction the return
flow below the trough is uniform over the lower layers before breaking
(−5.0 cm/s in the bottom cell at 4.0 m) and the undertow leaves the surf
zone along the bed (−8.8 cm/s at 5.5 m, 0.4 m before the edge). With
C_d = 0.006 the bottom cell carried −2.9 and −3.8 cm/s there and the
fronts at 5.0 m were 11% less steep (0.42 against 0.48) with heights
within 4%. The
lowest measured points before breaking have +0.4 cm/s (2 cm above the
bed at −1.27 m) and −1.6 cm/s (2 cm above the bed at 5.95 m), where the
bottom cell of the slip bed with C_d = 0.006 has −1.4 and −4.4 cm/s and
the bed without friction −2.4 cm/s and waves that break already. Which
part of the mean flow steepens the fronts was not isolated.

With ten layers the wall functions gave 1.3 to 1.6·10⁻³ u_b², still a
quarter of the laminar stress, and their turbulence filled the lower
four layers (12 to 93 ν before breaking). Their edge (6.15–6.20 m) was
then close to that of the slip bed with C_d = 0.006 (6.07–6.32 m) and
0.2 m shoreward of the bed without friction (5.95–6.02 m). The set of
6.44 had the two beds within 0.05 m with ten layers too. The graded layers move the first breaking waves by
themselves (6.57 m against 6.12 m with five uniform layers), so the
edge of that run (6.37–6.55 m) does not say what its bed does.

**Hansen & Svendsen's beach with the friction.** The slip bed of 6.44
on this beach had no friction, as its default run has none. With
C_d = 0.006, which the same laminar boundary layer asks for (T =
1.667 s), ten layers gave:

| run | largest H | seaward edge of breaking | rms before 7 m [cm] | rms after 8.3 m [cm] |
|---|---|---|---|---|
| measured | 10.4 cm at 8.22 m | | | |
| default set, no closure (6.43) | 10.0 cm at 7.80 m | 8.13–8.47 m | 0.31 (+0.18) | 0.45 (−0.11) |
| closure alone, slip bed without friction (6.44) | 11.3 cm at 8.30 m | 8.37–8.41 m | 0.31 (+0.18) | 0.30 (+0.12) |
| closure alone, no-slip bed, wall functions (6.43) | 11.5 cm at 8.50 m | 8.53–8.55 m | 0.26 (+0.17) | 0.77 (+0.64) |
| closure alone, slip bed, C_d = 0.006 | 11.7 cm at 8.50 m | 8.55–8.67 m | 0.23 (+0.14) | 0.96 (+0.82) |
| set, slip bed without friction (6.44) | 11.6 cm at 8.30 m | 8.39–8.41 m | 0.32 (+0.18) | 0.39 (+0.26) |
| set, no-slip bed, wall functions (6.43) | 11.5 cm at 8.40 m | 8.47–8.49 m | 0.26 (+0.15) | 0.58 (+0.50) |
| set, slip bed, C_d = 0.006 | 11.7 cm at 8.50 m | 8.49–8.51 m | 0.23 (+0.12) | 0.76 (+0.60) |

The friction moved the breaking point shoreward here too, by 0.1 to
0.25 m, and on this beach the closure with ten layers was late already.
The heights after 8.3 m went from 0.30 and 0.39 cm rms to 0.96 and
0.76 cm, further from the measured ones than with the wall functions.
So the gain that 6.44 reported on this beach belonged to a bed without
friction, and the late breaking of the closure with ten layers is open
again. The heights before 7 m came 0.08 to 0.09 cm closer with the
friction.

**For sediment.** The sediment module does not use the bed shear stress
of the flow. It takes its own skin friction from the velocity of the
bottom cell with the log law at the cell centre,
u_* = κ |u_b| / ln(30 z₁/k_s) with k_s = 2.5 d₅₀ (`sediment.H`), on
either bed. Three things follow.

- The choice of bed reaches the sediment through the velocity of the
  bottom cell. With the set of 6.42 the two beds differed by 0.8 to
  1.4 cm/s in the mean before breaking (−1.5 to −5.1 cm/s on the slip
  bed, −2.6 to −6.3 cm/s on the no-slip bed), by up to 4% at the crest
  before breaking and up to 13% after 7 m, and by the 0.2 m of the
  breaking point. At the lowest measured points of the inner surf zone
  the two gave the same undertow (−0.062 to −0.100 √(gh) from 7.89 m
  on, measured −0.085 to −0.110).
- The log law at the centre of a thick cell is too weak under waves,
  for the same reason as the wall function. The table has it next to
  half the wave friction factor of Soulsby (1997) and Soulsby & Clarke
  (2005), the larger of the rough value 1.39 (A/z₀)^−0.52 with z₀ =
  d₅₀/12 and the smooth one (2/√Re below Re = 1.5·10⁵), for sand of
  0.2 mm under the velocities of the set on the slip bed:

  | x [m] | U_w [cm/s] | Re | ½ f_w, smooth bed | ½ f_w, sand of 0.2 mm | log law, 5 layers | 10 layers | 20 layers | z₁ = 2 mm |
  |---|---|---|---|---|---|---|---|---|
  | 2.00 | 29.8 | 2.8·10⁴ | 0.0059 | 0.0077 | 0.0029 (0.38) | 0.0036 (0.46) | 0.0044 (0.57) | 0.0073 (0.95) |
  | 4.00 | 31.0 | 3.1·10⁴ | 0.0057 | 0.0076 | 0.0031 (0.41) | 0.0038 (0.50) | 0.0047 (0.62) | 0.0073 (0.97) |
  | 5.95 | 34.0 | 3.7·10⁴ | 0.0052 | 0.0072 | 0.0033 (0.46) | 0.0041 (0.56) | 0.0051 (0.71) | 0.0073 (1.01) |
  | 6.67 | 41.7 | 5.5·10⁴ | 0.0042 | 0.0065 | 0.0034 (0.52) | 0.0042 (0.65) | 0.0053 (0.81) | 0.0073 (1.13) |
  | 7.89 | 31.1 | 3.1·10⁴ | 0.0057 | 0.0076 | 0.0036 (0.47) | 0.0044 (0.59) | 0.0056 (0.75) | 0.0073 (0.97) |
  | 9.11 | 26.0 | 2.1·10⁴ | 0.0068 | 0.0083 | 0.0038 (0.46) | 0.0048 (0.57) | 0.0061 (0.73) | 0.0073 (0.88) |

  *U_w: half the range of the velocity of the bottom cell. In brackets
  the log law over ½ f_w of the sand.*

  On the cells of five layers the module has 0.35 to 0.52 of the wave
  skin friction, 0.42 to 0.65 with ten layers and 0.52 to 0.81 with
  twenty. The log law gives it within 17% when it is taken 2 mm above
  the bed, about the thickness of the boundary layer. At 4.0 m (crest
  velocity 0.40 m/s) the Shields number of this sand is 0.37 with ½ f_w
  and 0.15 with the log law of five layers, and with a critical value
  of 0.05 the pick-up of van Rijn (T^1.5) is then 5.6 times and his
  bedload (T^2.1) 11 times smaller. `bottomFriction { ks ...; }` takes
  the same log law, so a wave run should give C_d.
- The mixing at the bed follows the turbulence of the bottom cell.
  Before breaking the slip bed has 1 to 9 ν there and the wall functions
  23 to 54 ν. Where the wall function has an eddy viscosity at the bed,
  the profile between the reference level and the cell centre takes its
  friction velocity from that weak stress, on either bed.

**What this settles.** With bottom cells of centimetres the closure runs
of the flumes should have the slip bed with the quadratic friction. Its
stress is the stress of the boundary layer of these waves at the crest,
within 16% before breaking, where the wall functions have a fifth of it.
C_d = 0.006 belongs to waves of 2 s and 0.3 to 0.45 m/s. At another
scale C_d should be half the wave friction factor. Here ½ f_w of the
smooth bed is 0.004 to 0.008 and that of sand of 0.2 mm 0.0064 to 0.0088.
The slip bed has the stress in phase with the velocity and 0.2 to 0.85
of the laminar stress under the steep fronts of the surf zone.
The sediment module needs its own skin friction corrected for waves (a
wave friction factor, or the log law at the thickness of the boundary
layer) before a beach profile is run on these layers, which was not
done here (6.46 does it). No sediment run was made, the reference for sand is a formula and
not a resolved boundary layer, and the stress under the broken waves was
compared with the laminar one only. On Hansen & Svendsen's beach the
closure with ten layers has its largest height 0.3 m shoreward of the
measured one with the friction.
The regression case `tkbed` records the bed shear stress of the closure
on a no-slip bed with the quadratic friction, its parallel run gives the
record of the serial run, and a new check of the suite compares the
record with the velocity of the bottom layer (C_d |u| u on a slip bed to
4·10⁻¹⁰, ν u/z₁ on a no-slip bed without a turbulence model to 0.2%).

### 6.46 The skin friction of the sediment under waves

Section 6.45 ended with the skin friction of the sediment module. The log
law at the centre of a bottom cell of 2 to 4 cm has 0.35 to 0.5 of the
skin friction of the boundary layer of the waves, which is millimetres
thick. This section adds an option that takes the log law where that
boundary layer ends, checks it against the answers it must give and
against a steady current, and shows what it changes over sand of 0.2 mm
on Ting & Kirby's beach. No measured sediment transport was compared.

**The option** (`skinFriction wave` in the `sediment` dictionary, with
`wavePeriod`). The wave friction factor f_w gives the largest stress
under a wave of velocity amplitude U_w as ½ f_w U_w². The log law has the
same stress for the same velocity at one level z_δ above the bed,

```
2 [κ / ln(30 z_δ/k_s)]² = f_w,      L_δ = ln(30 z_δ/k_s) = κ √(2/f_w),
```

which the option takes as the edge of the wave boundary layer. On this
beach it is 1.1 to 2.0 mm above the bed, where the centres of the bottom
cells are 11 to 40 mm (five layers) and 6 to 20 mm (ten layers) above
it. Between that edge and the cell centre the option takes the
oscillating part of the velocity as uniform and the mean part as the log
law of a current. So the velocity at the edge is the velocity u_b of the
bottom cell with its mean ⟨u_b⟩ brought down by the log law, and the
skin friction is the log law for that velocity,

```
u_δ = ⟨u_b⟩ L_δ/L_1 + (u_b − ⟨u_b⟩),    u*² = (κ/L_δ)² |u_δ|²,    L_1 = ln(30 z_1/k_s),
```

with z_1 the centre of the bottom cell and the stress and the bedload
along u_δ. Where the bottom cell is thinner than the boundary layer
(L_1 below L_δ) the log law at the cell centre stays. Three answers
follow from the form. A velocity that does not change (u_b = ⟨u_b⟩) has
the log law at the cell centre, whatever f_w is. A velocity without a
mean has ½ f_w |u_b|². A mesh that resolves the boundary layer has the
default.

f_w is the one that 6.45 used as the reference, after Soulsby (1997)
and Soulsby & Clarke (2005): the larger of the rough value
1.39 (A/z₀)^−0.52, with z₀ = k_s/30 and A = U_w T/2π, and of the smooth
value (2 Re^−½ for Re = U_w A/ν up to 1.5·10⁵, 0.0521 Re^−0.187 above),
at most `waveFrictionMax` (0.3). T is `wavePeriod`. The mean ⟨u_b⟩ and
the amplitude U_w = √2 rms(u_b − ⟨u_b⟩) are running values of each
column. Each step enters them with the weight Δt/min(t, n T), which is
the plain mean over the time run so far at the start and an exponential
mean over n = `waveAveraging` periods (5) later. U_w is not taken below
half of |u_b − ⟨u_b⟩|. A sinusoid never reaches that bound, and it keeps
the first waves over still water from the friction factor of a
vanishing amplitude. The running values are kept for restarts in the
fields `uBedMean` and `uBedVar` and in the state file. The option acts
on the Shields number, so on the pick-up, the reference concentration
and the bedload. It does not change the flow or the mixing.

**The record.** With `gaugeBedStress yes` and sediment the solver also
writes `postProcessing/gauges/<t0>/tauSkin.dat`, the skin friction of the
sediment over the density at the gauge columns (with its direction) and
the velocity of the bottom cell, for any `skinFriction`. The `averaging`
block now takes the fields of the sediment too
(`fields (C shields)` gives `CMean` and `shieldsMean`).

**The law against its answers.** `validation/sediment.py` has the same
law in Python (`wave_skin_friction`), step by step as the solver has it.
Applied to the recorded velocity of the bottom cell it gives the
recorded skin friction to 1.4·10⁻⁵ of its largest value in the
regression case, and to 8·10⁻⁴ and 9·10⁻⁴ over the 60 s of the two runs
below with the default option, which have the same flow as the runs
with the new one (the stations there are not at column centres, so the
depth of the replay is not exactly that of the column). For a velocity
that rises to 0.5 m/s in 5 s and stays, the law gives the log law to
3·10⁻¹³ at the end, with f_w at its bound of 0.3 by then. Under a
sinusoid of 0.3 m/s it gives ½ f_w U² at the crest within 0.1%.

**A steady current.** A flume of 10 m, 0.4 m deep, with ten layers
carries 0.5 m/s after a ramp of 5 s over sand of 0.2 mm. The running
values see the ramp as a wave, so the Shields number of the option
starts above that of the same run with the default (0.258) and returns
to it as the running mean settles. The table has the range of the ratio
over the bottom cells between 2 and 8 m.

| t [s] | 10 | 20 | 30 | 40 | 50 | 60 | 70 | 80 | 90 |
|---|---|---|---|---|---|---|---|---|---|
| option over log law | 1.58–1.73 | 1.22–1.26 | 1.11–1.12 | 1.07 | 1.04 | 1.02 | 1.01 | 1.005 | 1.002 |
| first version over log law | 1.69–1.82 | 1.56–1.60 | 1.58–1.61 | 1.73–1.74 | 1.84–1.85 | 1.92 | 1.97 | 2.00 | 1.70–1.74 |

The form above came out of this test, which the first version of the
option did not pass. That version weighted the friction factor between
the log law at the cell centre and the wave friction factor by the share
of the mean in the velocity, f = α f_c + (1 − α) f_w with
α = |⟨u_b⟩|/(|⟨u_b⟩| + U_w), and applied it to the velocity of the bottom
cell. Van der A et al. (2013) weigh the friction factor of their
transport formula in this way, between the friction factor of the
current at a level δ (0.20 m in their calibration, above the wave
boundary layer) and the wave friction factor. The wave friction factor grows as
the amplitude falls, up to its bound, so the wave part (1 − α) f_w does
not leave with the waves. With 1.4 cm/s of the ramp left in the running
amplitude at 80 s it was still as large as f_c, and the Shields number
came within 4% of the log law at 150 s and within 1% at 180 s. For a
current of 0.5 m/s with waves of 2 s and a tenth of its velocity that
weighting has 1.87 f_c at a cell centre 2 cm above the bed, and 2.0 f_c
with waves of 3%. In the form above the wave
friction factor acts on the part of the velocity that departs from the
mean alone. It has the mean stress within 5% of the stress of the
current for waves of up to a tenth of the current, and the log law
itself once the velocity is steady. Its largest stress for waves of a
tenth of the current is 1.76 times the stress of the current, where the
quadratic law at the cell centre has 1.21. The boundary layer of weak
waves on a strong current is thickened by the turbulence of the
current, which the wave friction factor does not know, so the option
overstates the peaks there and the default suits such a flow better.
`sand_waves.py trial` prints these numbers and replays the first
version, whose law it keeps in Python, on the records of the runs
below (it gives the skin friction of the runs made with that version
to 4·10⁻⁴).

**On Ting & Kirby's beach.** Four runs of 60 s on the measured bed have
the set of 6.42 on the slip bed with C_d = 0.006 (the bed that 6.45
recommends), five or ten layers, and the default or the new option, over
sand of 0.2 mm that does not change the bed (k_s = 2.5 d₅₀, the pick-up
function of van Rijn two grains above the bed, his bedload). The
sediment does not act on the flow, so the two options have the same
velocities. The table has the last ten waves at 13 of the 16 stations,
with the amplitude U_w = √2 rms and the mean of the velocity of the
bottom cell of five layers, the Shields number θ at the crest and at
the trough, and the mean bedload. Breaking starts at 6.1 to 6.2 m.

| x [m] | U_w [cm/s] | ⟨u_b⟩ [cm/s] | θ crest, log law, 5 / 10 layers | θ crest, option | θ trough, log law | θ trough, option | bedload, log law [10⁻⁶ m²/s] | bedload, option |
|---|---|---|---|---|---|---|---|---|
| −2.0 | 25.0 | −1.4 | 0.066 / 0.081 | 0.223 / 0.224 | 0.041 / 0.048 | 0.114 / 0.113 | 0.004 / 0.015 | 0.57 / 0.59 |
| 2.0 | 29.4 | −1.9 | 0.108 / 0.134 | 0.322 / 0.325 | 0.055 / 0.065 | 0.132 / 0.130 | 0.055 / 0.126 | 1.47 / 1.54 |
| 4.0 | 29.4 | −2.9 | 0.139 / 0.176 | 0.413 / 0.421 | 0.048 / 0.057 | 0.104 / 0.106 | 0.125 / 0.273 | 2.53 / 2.69 |
| 5.0 | 31.6 | −4.2 | 0.176 / 0.219 | 0.498 / 0.504 | 0.065 / 0.074 | 0.131 / 0.126 | 0.237 / 0.456 | 3.54 / 3.66 |
| 5.945 | 28.4 | −6.5 | 0.162 / 0.201 | 0.520 / 0.496 | 0.069 / 0.075 | 0.122 / 0.123 | 0.148 / 0.296 | 3.32 / 2.94 |
| 6.2 | 29.4 | −13.4 | 0.168 / 0.180 | 0.549 / 0.492 | 0.123 / 0.152 | 0.206 / 0.225 | −0.041 / −0.252 | 1.77 / 0.48 |
| 6.4 | 31.9 | −11.6 | 0.251 / 0.314 | 0.734 / 0.735 | 0.117 / 0.153 | 0.195 / 0.218 | 0.224 / 0.203 | 4.29 / 3.42 |
| 6.665 | 32.9 | −9.7 | 0.255 / 0.311 | 0.711 / 0.715 | 0.109 / 0.138 | 0.182 / 0.195 | 0.301 / 0.372 | 4.47 / 3.97 |
| 7.275 | 31.0 | −11.3 | 0.140 / 0.187 | 0.419 / 0.431 | 0.132 / 0.149 | 0.218 / 0.213 | −0.172 / −0.180 | 0.61 / 0.75 |
| 7.885 | 26.8 | −12.6 | 0.076 / 0.102 | 0.260 / 0.263 | 0.142 / 0.164 | 0.239 / 0.236 | −0.289 / −0.456 | −0.94 / −0.92 |
| 8.495 | 24.0 | −10.6 | 0.059 / 0.081 | 0.207 / 0.212 | 0.131 / 0.150 | 0.229 / 0.223 | −0.163 / −0.267 | −0.73 / −0.68 |
| 9.11 | 21.8 | −8.9 | 0.048 / 0.065 | 0.166 / 0.170 | 0.120 / 0.139 | 0.218 / 0.213 | −0.099 / −0.180 | −0.61 / −0.58 |
| 9.725 | 19.3 | −7.2 | 0.042 / 0.057 | 0.148 / 0.149 | 0.096 / 0.114 | 0.180 / 0.177 | −0.033 / −0.073 | −0.28 / −0.28 |

![skin friction of the sediment under waves](doc/figures/sand_waves_skin.png)

*Sand of 0.2 mm on Ting & Kirby's beach with the log law at the cell
centre and with the log law at the edge of the wave boundary layer,
five and ten layers. (a, b) Shields number with the sign of the stress
over the wave at 4 m and at 7.885 m. (c) Its value at the crest.
(d) The crest skin friction over ½ f_w u_c², with u_c the crest velocity
of the bottom cell. (e) Mean bedload. (f) Mean suspended load.*

With the log law the skin friction at the crest is 0.31 to 0.42 of
½ f_w u_c² on five layers and 0.37 to 0.51 on ten (u_c is the crest
velocity of the bottom cell and f_w belongs to U_w), about what 6.45
estimated, and ten layers have 1.07 to 1.37 times the crest value of
five. With the option the crest value is 2.8 to 3.5 times that of the
log law on five layers and 2.3 to 2.8 times on ten, and the trough
value 1.65 to 2.8 and 1.4 to 2.4 times. Five and ten layers agree
within 3% at the crest at 14 of the 16 stations. The other two are the
stations around the breaking point (5 and 10% at 5.945 and 6.2 m),
where the velocities of the two meshes differ.

The crest value is 1.05 to 1.25 times ½ f_w u_c² up to 7.3 m and 1.32 to
1.38 times from 7.9 m (1.03 to 1.26 with ten layers), and the trough
value is 0.75 to 0.94 of ½ f_w u_t² (0.81 to 0.96). The mean velocity of
the bottom cell is offshore here (the undertow, 1.4 to 13 cm/s), and the
log law leaves 0.57 to 0.68 of it at the edge of the boundary layer
(0.63 to 0.75 with ten layers). So the crest velocity is higher at the
edge than in the cell and the trough velocity lower.

The mean bedload goes with the power 2.1 of the excess Shields number.
On five layers the option has 15 to 160 times the bedload of the log
law before breaking (0.57 to 3.5·10⁻⁶ against 0.004 to 0.24·10⁻⁶ m²/s)
and 3 to 9 times from 7.9 m. It is onshore up to 7.3 m and offshore
from 7.9 m. The direction around the breaking point hangs on how the
undertow enters the skin friction. The first version had the mean
bedload offshore at 6.2 and 7.275 m (−0.55 and −0.99·10⁻⁶ m²/s) where
this one has it onshore (1.77 and 0.61), and −1.71·10⁻⁶ m²/s at 7.885 m
where this one has −0.94.

**The suspended load is not resolved on these layers**, with either
option. On five layers the option has 4 to 16 times the mean suspended
load of the log law from 2 m shoreward (and 35 to 72 times seaward of
that, where the log law barely exceeds the threshold of motion), but
ten layers have half the load of five (0.41 to 0.51 of it) with the
same Shields numbers. The bottom cell holds 56 to 96% of the load, and
its mean concentration is the same on the two meshes within 5% at 15 of
the 16 stations and within 10% at the other. The exchange with the bed
takes the concentration at the pick-up level as R times that of the
cell centre, with the equilibrium profile of the mixing of the bottom
cell, and R is at its upper bound of 1000 here, since the bottom cell of
the slip bed has little turbulence (a mean ν_t of 0.2 to 160 ν on five
layers). In all
four runs the mean pick-up is 890 to 1200 times the settling velocity
times the mean concentration of the bottom cell at 15 of the 16
stations. The concentration of the bottom cell then follows the pick-up
alone, and the load follows the height of the cell. The loads are small
as well (0.03 to 0.36·10⁻⁶ m on five layers with the option). The
module needs the mixing between the bed and the centre of a thick
bottom cell under waves before the suspended load of a beach means
anything (6.47 adds it).

**The start of a run.** The first bores over still water are stronger
than the later ones, so the log law has 1.0 to 1.8 times its later crest
or trough value up to 7.3 m during the run and 1.5 to 3.4 times from
7.9 m. The option has 1.1 to 1.5 and 2.3 to 4.2 times. Without the
bound on U_w it would have 1.4 to 3.4 and 6.3 to 14 times, since the
running amplitude lags the first waves. The bound changes the crest
value of the last ten waves by less than 1%.

**What this settles, and what it does not.** With `skinFriction wave`
the skin friction of the sediment under waves no longer hangs on the
height of the bottom cell (3% between five and ten layers away from the
breaking point, where the log law has 22 to 37%), it has the wave
friction factor where the mean flow is weak, and a steady flow keeps
the log law. It was checked against its own law and limits and not
against measured transport or a resolved boundary layer, and no beach
profile was run. The stress has no lead over the velocity (the stress
of a laminar boundary layer leads by 45°), no effect of the
acceleration and no roughness of ripples or of a sheet-flow layer.
`wavePeriod` is one value that the user gives (the peak period for
irregular waves). The mean velocity is brought down with the grain
roughness and not with the larger roughness that a current feels above
a wave boundary layer. Weak waves on a strong current get peaks that
are too high, and the start of a mean flow is seen as a wave for some
averaging periods. The friction of the flow (C_d of the slip bed) stays
a separate constant. The suspended load under waves needs the near-bed
mixing first (above; 6.47 adds it).

The regression case `sedwave` (six periods on Ting & Kirby's beach with
five layers, sand and the option) keeps the record of the skin friction
at three gauges. Its restart gives the continuous run (0 at the gauges,
4·10⁻¹¹ m in the field, 5·10⁻¹⁷ m²/s² in the skin friction and 4·10⁻¹²
in the concentration), its parallel run the serial one (2.4·10⁻⁷ m and
1.2·10⁻⁹ m²/s² in the skin friction), and a new check of the suite
replays the law on the record and tests its two limits.
`validation/sand_waves.py` builds the runs of this section, prints the
tables and draws the figure.

### 6.47 The suspended load under waves: the near-bed mixing of the waves

Section 6.46 ended with a suspended load that followed the height of the
bottom cell. Ten layers carried half the load of five with the same
Shields numbers, since the bottom cell of the slip bed has no mixing
between the bed and its centre under waves. This section adds that
mixing (`waveMixing yes` in the `sediment` dictionary, after van Rijn
2007) and a bottom cell that carries the load of its profile. It checks
the two against a column that resolves the profile and against a steady
flume, and shows what they give in a flat flume and on Ting & Kirby's
beach. No measured concentration under waves was compared (6.48 does).

**The mixing.** Van Rijn (2007) describes the sand that waves keep in
suspension above the bed by a mixing coefficient that is constant over
a near-bed layer of thickness δ_s,

```
ε_w = 0.018 β_w δ_s U_w   for z ≤ δ_s,     δ_s = 2 δ_w,     δ_w = 0.36 A (A/k_sw)^−0.25,
β_w = 1 + 2 (w_s/u*_w)² ≤ 1.5,             ε = √(ε_c² + ε_w²),
```

with U_w the amplitude of the near-bed velocity, A = U_w T/2π, δ_w the
thickness of the wave boundary layer for the wave roughness k_sw, and
δ_s kept between 0.1 and 0.5 m. The coefficient rests on concentration
profiles over sand of 100 to 300 μm. The option puts ε_w on
the faces between the layers that lie within δ_s of the bed and combines
it with the turbulent mixing ε_c of the model as above. U_w is the
running amplitude √2 rms of the velocity of the bottom cell and T is
`wavePeriod`, the values that `skinFriction wave` keeps (6.46), and they
are kept for either option. k_sw is `waveRoughness` (default `ks`), the
limits of δ_s are `waveMixingLayerMin` and `waveMixingLayerMax`,
`waveMixingLayer` gives δ_s itself, and δ_s is not taken above half the
depth. The paper does not say which friction velocity u*_w stands in
β_w. The option takes √(f_w/2) U_w with the wave friction factor of
6.46. Two parts of van Rijn's distribution are left out, his factor for
breaking waves and the mixing of the upper half of the depth, which
stay with the turbulence of the model.

**The bottom cell.** Between the level a of the pick-up and the top of
a bottom cell of centimetres the concentration falls by a large factor,
so the value at the cell centre times the height of the cell is not the
load of the cell. With the option the bottom cell carries the load of
the equilibrium profile above a,

```
φ(z) = exp(−∫_a^z w_s/ε dz′),     I = ∫_a^Δz φ dz,     C₁ Δz = c_a I,
```

with ε = √((K z (1 − z/D))² + ε_w²) inside the cell (K from the
turbulent mixing of the cell, as before, and ε_w up to δ_s). The net
flux from the bed into the cell is E − w_s (Δz/I) C₁, which is zero for
c_a = E/w_s. The cell above exchanges with the value of the profile at
the level z* = max(z₁, a), φ(z*) (Δz/I) C₁, over the distance from z* to
its centre, with the exponential fitting of 6.24. Three more things
follow from the mean. The flow through the face above the bottom cell
carries the value of the profile at that face, φ(Δz) (Δz/I) C₁, where
the convection scheme would take C₁. The damping of the mixing by the
suspension (`mixingDamping vanRijn`) takes the concentration at z* for
the bottom cell. Where the bottom cell does not reach clearly above a
(Δz below 1.25 a) the level of the exchange is lowered to 0.8 Δz, and
the pick-up or the reference concentration stays as it is. The option
needs the exponential fitting of the settling (the default).

**The level a.** In van Rijn's model this mixing acts above a reference
level a of 1 cm or more, where the concentration is his reference
concentration, c_a = 0.015 (d₅₀/a) T^1.5/D*^0.3. The module has that
concentration as
`pickup reference` with `referenceHeight` (1 cm by default, and a fifth
of the depth at most), and the option belongs with it. The other
pick-up of the module, the function of van Rijn (1984) as a flux two
grains above the bed, does not go with this mixing. A coefficient that
stays constant down to the bed is several times the mixing of a current
at 2 d₅₀, which falls to zero at the bed, and it carries the high
concentration of that level upward. In the flume below the pick-up
function had 6.4 times the load of the reference concentration with
the same mixing, and in a steady current a residual motion of 2.5% of
the velocity doubled its concentrations. The solver warns when the
option is given with `pickup vanRijn`. In the module the excess Shields
number T is that of each time step, so the mean reference concentration
has the mean of T^1.5 over the wave, where van Rijn takes T of the mean
stress. In the flume below the mean of T^1.5 is 2.1 times T^1.5 of the
mean stress (the Shields number reaches 0.19 there, four times the
critical one).

**The record.** With `gaugeBedStress yes` and a suspended load the
solver also writes `postProcessing/gauges/<t0>/sedLoad.dat`. For each
gauge column it has the suspended load (the volume of sand per plan
area, in m), the concentration of the bottom cell and the suspended
transport in x and y (m²/s), the load of each cell with the velocity of
that cell.

**A column that resolves the profile.** `validation/sediment.py` solves
the same equation for one column on 300 cells that grow from the level
a, with the exponential fitting and implicit steps (`suspension_1dv`).
It takes the recorded skin friction of a run for the reference
concentration and the recorded velocity of the bottom cell for the
mixing, with the running amplitude and the mixing as the solver has
them (`running_amplitude`, `wave_mixing`). The column has no flow, so
it lacks the convergence of the flow under the crests and the
transport along the flume. It reaches the load c_a I of the equilibrium
profile within 0.3%, and under a periodic pick-up its mean load is that
of the mean pick-up. The integral of the bottom cell (`profile_load`,
as the solver has it) gives the Rouse profile to 9·10⁻⁶ and the
exponential profile to 4·10⁻⁴.

**A flat flume.** Regular waves of 2 s and 0.12 m run over 0.4 m of
water in a flume of 24 m (columns of 5 cm, steps of 0.01 s, no
turbulence model, 40 s) over sand of 0.2 mm that does not change the
bed (w_s = 2.6 cm/s, k_s = 2.5 d₅₀, `skinFriction wave`). At 12 m the
amplitude U_w is 23.3 cm/s and the mean reference concentration at 1 cm
is 2.5·10⁻⁴. The wave boundary layer is 0.77 cm thick, so δ_s is at van
Rijn's lower limit of 0.1 m, a quarter of the depth, with
ε_w = 6.3·10⁻⁴ m²/s (β_w at its bound) and a profile that decays over
ε_w/w_s = 2.4 cm. A second setting has δ_s = 2 δ_w = 1.53 cm
(`waveMixingLayerMin 0`), with ε_w = 0.96·10⁻⁴ m²/s, a decay over
0.37 cm and half a centimetre of mixing above the reference level. The
table has the mean suspended load of the last ten waves at 12 m in
10⁻⁶ m and, in brackets, that load over the load of the resolved
column.

| | 5 layers | 10 | 20 | 30 | 40 |
|---|---|---|---|---|---|
| reference concentration at 1 cm, without the option | 0.286 | 1.26 | 4.80 | | |
| … with the option, δ_s = 10 cm | 5.98 (1.01) | 5.80 (0.99) | 5.81 (1.00) | 5.87 (1.01) | 5.80 (1.00) |
| … with the option, δ_s = 1.53 cm | 0.723 (1.00) | 0.706 (1.00) | 0.705 (1.00) | 0.842 (1.19) | 0.755 (1.07) |
| pick-up function at 2 d₅₀, without the option (6.46) | 0.139 | 0.066 | | | |
| … with the option, δ_s = 10 cm | 38.0 (1.01) | 37.0 (1.00) | 37.0 (1.00) | | |

Without the option the load follows the height of the bottom cell with
either pick-up. With the reference concentration 20 layers carry 17
times the load of five, and with the pick-up function ten layers carry
half the load of five, as in 6.46. With the option and δ_s = 10 cm the
loads of five to 40 layers lie within 3% of each other (5.80 to
5.98·10⁻⁶ m), and each is the load of the resolved column within 1%.
The load over the mean reference concentration is 2.33 cm, the integral
of the profile above 1 cm (2.35 cm).

During a wave the load of the runs swings further than that of the
column, between 0.72 to 0.75 and 1.39 to 1.50 times its mean against
0.75 and 1.26. The surface rises by 7 cm and falls by 5 cm on 40 cm of
water here, and the flow that converges under the crest gathers the
sand with it, which the column does not have.

With δ_s = 1.53 cm the load is an eighth (0.71 against 5.80·10⁻⁶ m), so
the lower limit of 0.1 m sets the load of this small flume. Five, ten
and 20 layers have the load of the resolved column within 0.5%, since
their bottom cells hold the whole mixing layer. With 30 layers the cell
above the bottom cell reaches above δ_s, and the exchange through the
face below δ_s fills it up to its centre (19% more). With 40 layers the
bottom cell ends at the reference level, and the level of the exchange
is lowered by 2 mm (7% more). A mixing layer that ends half a
centimetre above the reference level is outside what the option was
made for.

The pick-up function at 2 d₅₀ with the same mixing carries 6.4 times
the load of the reference concentration, with the same agreement
between the layers. Its concentration at the bed (E/w_s) is 6.3 times
the reference concentration at 1 cm for the same Shields number, and
the two profiles decay over the same 2.4 cm.

A first version let the convection scheme carry the mean of the bottom
cell through the face above it. The σ faces follow the surface and the
water does not quite, so the flow through them goes up and down under
a wave. With the mean of the cell, which is several times the
concentration at that face, it pumped sand upward. With five layers the
cells above the bottom cell then held 9% of the load where the profile
has 3%, and the load was 1.06 times that of the resolved column. The
runs in the table have 5% above the bottom cell with five layers.

Concentrations of up to −3·10⁻⁹ occur in the cells above a thin mixing
layer (against 4·10⁻⁵ in the bottom cells), about as in the runs of
6.46 (−4·10⁻¹⁰ against 5·10⁻⁶ on five layers). The convection scheme
of the sediment is not strictly bounded at a front.

**The suspended transport** of the same runs, in 10⁻⁶ m²/s with
δ_s = 10 cm. The second row is the mean load times the mean of its
velocity (the transport over the load), the third is the rest.

| | 5 layers | 10 | 20 | 30 | 40 |
|---|---|---|---|---|---|
| mean suspended transport | −0.035 | −0.025 | −0.001 | −0.010 | −0.024 |
| with the mean velocity of the load | −0.096 | −0.096 | −0.098 | −0.099 | −0.098 |
| the rest, load and velocity varying together | 0.061 | 0.071 | 0.096 | 0.089 | 0.074 |

The mean velocity near the bed is against the waves here (−1.6 to
−1.7 cm/s in the bottom cell), and the transport that goes with it is
the same within 3% for all the meshes. The part that the waves carry
forward, since the load is larger under the crest, differs by up to
57% between the meshes, without a trend with the number of layers. The
net transport is the small difference of the two, from −0.035 to
−0.001·10⁻⁶ m²/s. The phase of the load against the velocity hangs on
how the bottom cell and the cells above it exchange, which differs
between the meshes (with five layers one cell holds 95% of the load and
answers the pick-up with one time scale of 0.9 s). This difference was
not looked into further. The option makes the load independent of the
layers. It does not do that for the net transport of a wave over a
flat bed.

**A steady current.** The pick-up flume of van Rijn (1986) of 6.24
(0.25 m of water, 0.67 m/s, sand of 230 μm, clear water flowing onto a
loose bed, 20 layers, the closure of that section) has no waves. The
runs below have the module as it was, the option with
`waveMixingCoeff 0`, which leaves the bottom cell with the load of its
profile alone, and the option as it is, each with the reference
concentration at 5 mm and with the pick-up function at 2 d₅₀. For the
runs with the option the transport above a is the plain sum over the
cells.

| | transport above 5 mm at 4 / 10 / 20 / 40 depths [kg/s/m] | concentrations at 2.5 / 5 / 10 cm, 40 depths [mg/l] | cells above the bottom cell over the module as it was, 40 depths |
|---|---|---|---|
| measured | 0.018 / 0.031 / 0.039 / 0.048 | 1100 / 390 / 135 | |
| reference concentration, as the module was | 0.035 / 0.047 / 0.055 / 0.061 | 1425 / 541 / 171 | |
| … `waveMixingCoeff 0` | 0.036 / 0.047 / 0.054 / 0.059 | 1430 / 543 / 172 | 1.003 to 1.015 |
| … `waveMixing yes` | 0.037 / 0.048 / 0.055 / 0.061 | 1483 / 566 / 180 | 1.04 to 1.08 |
| pick-up function, as the module was | | 326 / 129 / 42 | |
| … `waveMixingCoeff 0` | | 331 / 131 / 43 | 1.015 to 1.04 |
| … `waveMixing yes` | | 729 / 300 / 104 | 2.2 to 2.8 |

With the coefficient at zero the cells above the bottom cell keep the
concentrations of the module as it was within 1.5% at 40 depths (4%
with the pick-up function). The bottom cell holds the mean of its
profile above a, 0.43 times the value at its centre with the reference
level at 5 mm and 2.1 times with the pick-up at 2 d₅₀. Nearer the start
of the loose bed the concentrations are higher than before (8 to 75%
at 4 depths, 0.7 to 6.5% at 20 depths), since the exchange of the
module as it was divides the net flux by the ratio of the profile
between a and the cell centre, and the new one does not. The transport
above 5 mm, as the sum over the cells, is within 4% of that of the
module as it was, integrated from the profile between the cell centres.
This test found
two faults of the first version. The damping of the mixing took the
mean of the bottom cell where it had taken the value at its centre
(7% in the cells above), and the molecular diffusivity was added to
the mixing of the profile down to the level a (13 to 15% with the
pick-up at 2 d₅₀).

With the option as it is the running amplitude of the velocity of the
bottom cell is 0.9 cm/s at the end of the run, 2.5% of that velocity
(36 cm/s). It is what the start of the flow left, and the running
values read it as a wave of 2 s, with a mixing of 2.5·10⁻⁵ m²/s over
0.1 m. At 5 mm the mixing of the current is κ u* a = 10·10⁻⁵ m²/s, and
the concentrations rise by 4 to 5%. At 2 d₅₀ the mixing of the current
is 0.9·10⁻⁵ m²/s, and the concentrations are 2.2 to 2.4 times higher.

**On Ting & Kirby's beach.** The runs of 6.46 with `skinFriction wave`
were repeated with the reference concentration at 1 cm and the option,
with van Rijn's limits of δ_s and with δ_s = 2 δ_w, on five and ten
layers (60 s, the means of the last ten waves). The flow is that of
6.46, and so is the bedload. With van Rijn's limits δ_s is 10 cm up to
the breaking point and half the depth from there. The table has δ_s of
the two settings, the mean suspended load on five and ten layers, the
load of 6.46 (the pick-up function at 2 d₅₀ without the option), and
the mean suspended transport with van Rijn's limits next to the mean
bedload.

| x [m] | δ_s [cm], limits / 2 δ_w | load, limits, 5 / 10 layers [10⁻⁶ m] | load, 2 δ_w, 5 / 10 layers | load of 6.46, 5 / 10 layers | suspended transport, limits, 5 / 10 layers [10⁻⁶ m²/s] | bedload |
|---|---|---|---|---|---|---|
| −2 | 10.0 / 1.6 | 6.34 / 6.20 | 0.82 / 0.79 | 0.13 / 0.07 | 0.09 / 0.12 | 0.57 |
| 2 | 10.0 / 1.8 | 13.0 / 13.3 | 1.95 / 1.95 | 0.19 / 0.10 | 0.30 / 0.34 | 1.47 |
| 4 | 10.0 / 1.8 | 16.5 / 16.7 | 2.40 / 2.50 | 0.21 / 0.10 | 0.39 / 0.46 | 2.53 |
| 5 | 10.0 / 1.9 | 22.4 / 21.0 | 3.51 / 3.39 | 0.25 / 0.11 | 0.31 / 0.42 | 3.54 |
| 5.945 | 10.0 / 1.8 | 28.8 / 34.5 | 3.54 / 4.85 | 0.36 / 0.17 | −0.21 / −0.30 | 3.32 |
| 6.2 | 10.0 / 1.8 | 21.3 / 25.2 | 3.36 / 5.59 | 0.20 / 0.10 | −1.05 / −1.23 | 1.77 |
| 6.4 | 9.7 / 1.9 | 23.3 / 22.6 | 5.18 / 6.31 | 0.19 / 0.09 | −0.45 / −0.65 | 4.29 |
| 6.665 | 9.3 / 2.0 | 27.4 / 24.9 | 5.95 / 7.12 | 0.21 / 0.09 | 0.12 / −0.03 | 4.47 |
| 7.275 | 8.5 / 1.9 | 27.6 / 29.6 | 6.07 / 9.84 | 0.22 / 0.10 | −0.26 / −0.21 | 0.61 |
| 7.885 | 7.8 / 1.7 | 17.5 / 19.9 | 5.02 / 9.29 | 0.14 / 0.07 | −0.35 / −0.34 | −0.94 |
| 8.495 | 7.1 / 1.6 | 10.5 / 12.0 | 3.20 / 5.61 | 0.08 / 0.04 | −0.15 / −0.14 | −0.73 |
| 9.11 | 6.3 / 1.5 | 6.20 / 6.92 | 2.03 / 3.17 | 0.05 / 0.02 | −0.07 / −0.07 | −0.61 |
| 9.725 | 5.6 / 1.3 | 3.00 / 3.21 | 0.96 / 1.37 | 0.03 / 0.01 | −0.01 / −0.02 | −0.28 |

![suspended load under waves with the near-bed mixing](doc/figures/wave_mixing_load.png)

*(a, b) Suspended load over two waves at 12 m of the flat flume with
the reference concentration at 1 cm and the option, for van Rijn's
limits of the mixing layer and for δ_s = 2 δ_w, on five to 30 layers
and in the resolved column. (c) Mean load of the flume against the
number of layers for the five settings. (d) Mean load along Ting &
Kirby's beach on five and ten layers, with the runs of 6.46.
(e) Mean suspended transport and bedload on the beach. (f) Steady flume
of van Rijn (1986) at 40 depths, with the reference concentration at
5 mm: concentration at the cell centres, and the mean of the bottom
cell of the runs with the option (open symbols).*

With van Rijn's limits the load is 3 to 29·10⁻⁶ m on five layers, 48 to
133 times the load of 6.46. Ten layers have 0.96 to 1.03 times the load
of five up to 4 m, 0.89 and 0.93 at 5.5 and 5 m, 1.20 and 1.18 around
the breaking point (5.945 and 6.2 m), where the flows of the two meshes
differ, 0.97 and 0.91 at 6.4 and 6.665 m, and 1.07 to 1.14 from 7.3 m
shoreward. In 6.46 it was 0.41 to 0.51 everywhere. Up to 5 m the load
is 1.00 to 1.11 times that of the resolved column on five layers and
0.99 to 1.09 times on ten. From 5.5 m it is up to 1.9 and 2.3 times.
There the turbulence of the breaking waves lifts sand above the mixing
layer and the flow carries it along the beach, and the column has
neither.

With δ_s = 2 δ_w the load is 0.8 to 6·10⁻⁶ m on five layers, and ten
layers agree with five within 4% up to 5.5 m. From the breaking point
ten layers carry 1.2 to 1.85 times the load of five. The mixing layer
is 1.3 to 2 cm thick there and the bottom cells are 2 to 4 cm (five
layers) and 1 to 2 cm (ten), so the sand that passes from the thin
layer to the turbulence above it depends on the cells.

The mean suspended transport with van Rijn's limits is onshore before
breaking, 0.09 to 0.46·10⁻⁶ m²/s or 4 to 26% of the bedload, and
offshore from the breaking point, with −1.05 and −1.23·10⁻⁶ m²/s at
6.2 m.
Its two parts each agree within 17% between five and ten layers. The
mean load with the mean of its velocity is offshore everywhere (−0.09
to −2.2·10⁻⁶ m²/s on five layers) and the rest is onshore (0.12 to
2.35). Their difference, the net transport, differs by up to a factor
of two before breaking (0.14 and 0.29·10⁻⁶ m²/s at 5.5 m) and changes
sign at 6.665 m.

**What this settles, and what it does not.** With `waveMixing yes` and
the reference concentration the mean suspended load under waves no
longer follows the height of the bottom cell. In the flat flume five to
40 layers agree within 3%, where the module had a factor of 17 between
five and 20 layers, and the load is that of a column that resolves the
profile within 1%. On the beach ten layers have 0.89 to 1.20 times the
load of five, where they had half. In a steady current the new bottom
cell keeps the concentrations above it within 1.5%.

The size of the load was not checked against measurements. It rests on
van Rijn's coefficients, which belong to mean profiles, with a
reference concentration from the mean stress where this model takes
each time step (2.1 times more in the flume). In 0.4 m of water his
lower limit of the mixing layer is a quarter of the depth, and without
it the load is an eighth, with a surf zone that depends on the layers
again. His factor for breaking waves and his mixing of the
upper half of the depth are left out, so above δ_s the sand is carried
by the turbulence of the model and by the flow alone. β_w was at its
bound of 1.5 in all the runs. The net suspended transport of waves
stays sensitive to the layers, since it is the difference of two larger
parts and one of them hangs on the phase of the load. The
load of the bottom cell moves with the velocity of that cell. The
running amplitude reads any unsteadiness as waves of the given period
(4 to 5% more concentration for a residual of 2.5% of a steady
current). The pick-up function at 2 d₅₀ does not go with the option.
Where the bottom cell is thinner than 1.25 a the level of the exchange
is lowered, which is the case near the shoreline, where a is a fifth
of the depth. A cell that reaches above δ_s from below is filled up to
its centre. No beach profile was run.

The regression case `sedmix` (the case `sedwave` of 6.46 with the
reference concentration at 1 cm and the option) keeps the record of the
suspended load at three gauges. Its restart gives the continuous run
(no difference in the load, 4·10⁻¹³ in the concentration), its parallel
run the serial one (6·10⁻⁷ of the largest load), and a check of the
suite compares the mean load of the last two periods at the first
gauge with the resolved column (1.07 after six periods) and tests the
integral of the bottom cell on the Rouse and the exponential profile.
`validation/wave_mixing.py` builds the runs of this section, prints the
tables and draws the figure.

### 6.48 Suspended sand under irregular waves against measurements

Section 6.47 left a suspended load that no longer followed the layers
but had not been compared with measured concentrations. This section
compares the concentrations of `waveMixing` with measurements that
XBeach and Delft3D were tested on, for irregular waves over a flat bed
that do not break.

**Which benchmarks.** The skill tests of XBeach (its skillbed, report of
March 2012) compare a measured concentration in one test only, Deltaflume
2006 T01, a dune eroded by breaking waves, as a depth-averaged
concentration. XBeach carries a depth-averaged concentration that
relaxes to an equilibrium value, so it has no profile to compare. Its
LIP11D tests compare the waves, the flow and the bed. The measurements
of LIP11D lie in the data repository of Deltares (svn.oss.deltares.nl),
which the network of this workspace does not reach, and its surf zone
needs the factor for breaking waves and the
mixing of the upper half of the depth that the option leaves out
(6.47). Lesser et al. (2004) validated the sediment of DELFT3D against
one case with waves and measured profiles, a wave and current flume of
Delft University (45 m long, the experiment that they attribute to
Dekker & Jacobs 2000): random waves of H_s = 15 cm over sand of 165 μm,
without a current and with currents of 0.26 and 0.40 m/s, measured 14 m
from the start of the sand bed, with the k–ε model on 20 layers and the
default settings. Their Fig. 16 has the waves alone. Van Rijn (2007),
whose near-bed mixing the option takes, lists the concentration at the
lowest sampling point of laboratory and field cases in his Table 5. Its
laboratory cases without a current are eight Delta Flume tests of 1987
and 1997, with waves of 0.3 to 1.6 m on 2.1 to 4.55 m of water over sand
of 160 to 330 μm. These two sets are compared here. The data reports of
the experiments were not found online in a form that could be read.

**The measurements.** The concentrations of Lesser et al. come from
their figure, a bitmap 806 pixels wide in which one pixel is 3.2 mm in
height and 4% in concentration, with the axes fitted to the grid lines.
Three series of markers overlap at ten heights from 1.3 to 26 cm (the
paper does not say what the series are), and the tables take the centre
of each cluster. The paper gives neither the depth nor the period. The
runs take 0.5 m of water over the sand and a peak period of 2.5 s, the
depth and the period of the irregular waves of van Rijn et al. (1993) in
a flume of Delft University of the same length, and the depth that the
sketch of the flume (their Fig. 15) shows.
Table 5 of van Rijn (2007) was read from the text of the paper. Its
headings came out scrambled, so the column of the sampling height was
told from the values, and two readings gave the same numbers. The
lowest samples were 3 to 6.5 cm above the bed. The values bear the
reading out. The column taken as the height has one value within a
series of tests, 0.065 m in the five tests of 1997 and 0.1 m in the
field cases of 1998, as a sampler fixed to a frame would have. The
column taken as the concentration grows with the wave height within a
series, from 1.2 to 1.55 kg/m³ in 1A and 1B (330 μm) and from 0.8 to
1.47 kg/m³ in 1C to 1E (160 μm). With the two columns swapped, the
concentration would not change with the waves. Chung et al. (2001) plot
the mean concentration of a 1997 test with 160 μm sand and H_s = 1.0 m,
the conditions of 1C, on an axis from 0 to 1.2 kg/m³ up to 0.5 m above
the bed, which suits about 1 kg/m³ near the bed.

**The runs** (`validation/wave_concentration.py`). Each test has a flat
flume of five peak wavelengths with its depth, JONSWAP waves (γ = 3.3,
100 components) from the boundary wavemaker with active absorption, a
sponge over the last one and a half wavelengths and the gauge two and a
half wavelengths from the wavemaker. A peak wavelength has 55 to 59
columns, the steps are about half the Courant limit of the long waves
(0.02 s in the flume of Lesser et al., 0.04 s in the Delta Flume), the
schemes are `nhCrankNicolson` and the blended convection scheme, and
there is no turbulence model. A run lasts 110 peak periods, and the
tables have the means of the last 100. The wavemaker is given 1.05 H_s,
which put H_m0 at the gauge at 0.99 to 1.01 of H_s (0.93 in test 1E).
The amplitude 2 rms of the velocity of the bottom cell was 0.90 to 0.95
of the amplitude of the significant wave in linear theory (0.84 in 1E).
The waves of these tests do not break as a rule. The largest waves of
1E (H_s = 0.36 h) stopped a run without a breaking model, so 1E has the
breaking model, and 3% of its steps had breaking columns. The sand does
not change the bed and has `skinFriction wave` with k_s = 2.5 d₅₀,
`pickup reference` and `waveMixing yes`, in two settings, with five
layers and with ten for two of the tests.

- **a**, the module as it stands for a flat bed: the reference
  concentration at 1 cm, the wave boundary layer of the grain roughness,
  which put δ_s at its lower limit of 0.1 m, U_w = √2 rms and the
  settling velocity of d₅₀.
- **b**, the inputs of van Rijn's model for irregular waves over
  ripples: U_w the amplitude of the significant wave
  (`waveMixingAmplitude significant`, new, 2 rms), the ripple roughness
  k_s,w,r of van Rijn (2007, Part I) for the wave boundary layer
  (`waveRoughness`; 150 d₅₀ up to a mobility number ψ = U²/((s − 1) g d₅₀)
  of 50, 20 d₅₀ from 250, linear between, with U the amplitude of H_s),
  the reference level a = max(k_s,w,r/2, 1 cm) (`referenceHeight`), and
  the settling velocity of his suspended size where d₁₀ is known,
  d_s = [1 + 0.0006 (d₅₀/d₁₀ − 1)(ψ − 550)] d₅₀ and at least
  (d₁₀ + d₅₀)/2 (`settlingVelocity`). The signs of the conditions of that
  formula did not survive the extraction of the text. The reading here
  makes d_s smaller than d₅₀ for weak waves and graded sand, as the text
  around it says.

| test | h [m] | H_s [m] | T_p [s] | d₅₀ [μm] | ψ | k_s,w,r [cm] | a [cm] | d_s [μm] | w_s of d_s / of d₅₀ [cm/s] |
|---|---|---|---|---|---|---|---|---|---|
| Lesser et al. | 0.5 | 0.15 | 2.5 | 165 | 33 | 2.48 | 1.24 | 165 | 1.93 / 1.93 |
| 1997 1A | 4.55 | 1.0 | 5.0 | 330 | 57 | 4.79 | 2.40 | 232 | 3.16 / 4.88 |
| 1997 1B | 4.55 | 1.25 | 5.0 | 330 | 89 | 4.10 | 2.05 | 232 | 3.16 / 4.88 |
| 1997 1C | 4.5 | 1.0 | 5.0 | 160 | 120 | 1.67 | 1.00 | 124 | 1.12 / 1.77 |
| 1997 1D | 4.5 | 1.25 | 5.0 | 160 | 188 | 0.96 | 1.00 | 129 | 1.22 / 1.77 |
| 1997 1E | 4.5 | 1.6 | 5.0 | 160 | 307 | 0.32 | 1.00 | 139 | 1.39 / 1.77 |
| 1987 2B | 2.1 | 0.3 | 5.1 | 210 | 25 | 3.15 | 1.57 | 187 | 1.79 / 2.19 |
| 1987 2C | 2.1 | 0.4 | 5.1 | 210 | 44 | 3.15 | 1.57 | 187 | 1.81 / 2.19 |
| 1987 2E | 2.1 | 0.75 | 5.1 | 210 | 153 | 1.73 | 1.00 | 192 | 1.89 / 2.19 |

**The record.** `gaugeConcentrationHeights` (in `NHFOAMProperties`)
writes the concentration at given heights above the bed at the gauge
columns to `postProcessing/gauges/<t0>/sedConc.dat`. A sample a few
centimetres above the bed lies in the bottom cell of these meshes (5 to
90 cm thick), where the record is the profile that the cell
carries.

**The flume of Lesser et al.** The table has the mean concentration in
kg/m³ at the heights of the samples.

| z [cm] | measured | a, 5 layers | a, 10 layers | b, 5 layers | b, 10 layers |
|---|---|---|---|---|---|
| 1.3 | 1.3 | 0.315 | 0.312 | 0.278 | 0.276 |
| 2.5 | 0.85 | 0.211 | 0.208 | 0.209 | 0.207 |
| 3.5 | 0.58 | 0.152 | 0.149 | 0.166 | 0.163 |
| 4.8 | 0.30 | 0.100 | 0.095 | 0.123 | 0.117 |
| 7.3 | 0.092 | 0.045 | 0.046 | 0.069 | 0.069 |
| 10.4 | 0.022 | 0.0074 | 0.017 | 0.015 | 0.032 |
| 14.0 | 0.0037 | 0.0022 | 0.0045 | 0.0055 | 0.0094 |
| 17.3 | 0.0016 | 0.0021 | 0.0010 | 0.0055 | 0.0022 |
| 20.9 | 0.0017 | 0.0010 | 0.0002 | 0.0026 | 0.0005 |
| 26.1 | 0.0014 | 0.0003 | 0.00003 | 0.0008 | 0.00006 |

Below 5 cm the runs had 0.21 to 0.41 of the measured concentration,
with either setting, and 0.49 to 0.75 at 7.3 cm. Ten layers had the
concentrations of five within 7% up to 7.3 cm. Above the mixing layer
(10 cm) they differed by factors of 0.04 to 2.4. These runs have no
turbulence model, so above δ_s only the flow under the waves carries
sand up, and that flow depends on the layers. The measurements stay at
0.0014 to 0.0037 kg/m³ from 14 to 26 cm, where van Rijn's distribution
has its mixing of the upper half of the depth, 0.035 h H_s/T_p, which
the option leaves out (6.47). The line of DELFT3D in the same figure
runs through the cluster of markers below 7 cm and lies 1.9 to 5 times
above them from 7 to 17 cm.

**The Delta Flume.** The table has the concentration at the lowest
sample over the measured one, for the two settings and for an estimate
with the time-averaged stress of van Rijn (below), with ψ of the
amplitude 2 rms of the runs.

| test | ψ | z [cm] | measured [kg/m³] | a | b | estimate |
|---|---|---|---|---|---|---|
| Lesser et al. | 28 | 1.3 | 1.3 | 0.24 | 0.21 | 0.54 |
| 1997 1A | 48 | 6.5 | 1.2 | 0.15 | 0.43 | 0.61 |
| 1997 1B | 74 | 6.5 | 1.55 | 0.32 | 0.77 | 0.93 |
| 1997 1C | 101 | 6.5 | 0.8 | 0.53 | 0.93 | 1.39 |
| 1997 1D | 155 | 6.5 | 1.3 | 0.68 | 1.05 | 1.16 |
| 1997 1E | 217 | 6.5 | 1.47 | 0.98 | 1.30 | 0.89 |
| 1987 2B | 22 | 3.5 | 0.42 | 0.16 | 0.18 | 0.17 |
| 1987 2C | 39 | 3.0 | 1.1 | 0.20 | 0.18 | 0.31 |
| 1987 2E | 123 | 5.0 | 1.8 | 0.58 | 0.86 | 1.04 |

With the inputs of van Rijn (b) five of the eight tests were within a
factor of two of the measured concentration (1B to 1E and 2E, 0.77 to
1.30), and 1A had 0.43. Van Rijn (2007) found about 70% of 54 computed
reference concentrations within a factor of two of the measured ones.
The settling velocity of the suspended size, the ripple roughness and
the amplitude of the significant wave raised the concentration at the
lowest sample 1.3 to 2.9 times over setting a in the six tests with ψ
above 45, and changed it by −12 to +11% under the weakest waves. Under
the weak waves (ψ
below 50: Lesser's flume, 1A, 2B and 2C) the two settings had 0.15 to 0.43
of the measured concentration, and the ratio grew with ψ (figure,
panel c). Ten layers had 0.96 to 0.97 of the concentrations of five in
test 1C at all heights up to 10 cm, with either setting.

![suspended sand under irregular waves against measurements](doc/figures/wave_concentration.png)

*(a) Mean concentration in the flume of Lesser et al. (2004) without a
current: the measurements and the line of DELFT3D read from their
figure, and the runs with the two settings on five and ten layers.
(b) Computed against measured concentration at the sampling heights:
the lowest sample of the eight Delta Flume tests of van Rijn (2007) and
the samples below 11 cm in the flume of Lesser et al. (c) The ratio at
the lowest sample against the mobility number of the waves, with the
estimate from the time-averaged stress of van Rijn (open circles).*

**The reference concentration of weak waves.** The module takes the
excess Shields number T of each time step from the skin friction of the
grains (6.46) and averages T^1.5 over the waves. Van Rijn takes T of the
time-averaged effective stress, the wave part μ_w τ_w with
τ_w = ¼ ρ f_w U², the friction factor of his ripple roughness,
f_w = exp(−6 + 5.2 (A_w/k_s,w,r)^−0.19) with A_w = U T_p/2π the peak
orbital excursion (his notes, 6.49), and the efficiency μ_w = 0.7/D*
between 0.14 and 0.35 (Part II), with the critical Shields number of
Part I. The estimate in the table takes his reference concentration
with that stress, for U the amplitude 2 rms of the runs, and the
exponential profile of the mixing of setting b. It was computed from the
records (6.49 runs it). It had 0.54 to 0.91 of the measured
concentration below 5 cm in the flume of Lesser et al. (2.5 times the
mean reference concentration of setting b) and 0.17 to 1.39 in the Delta
Flume, with six of the eight tests within a factor of two. It lay above
setting b in seven of the nine tests, level with it in 2B and below it
in 1E. So the time-averaged stress raises the concentrations of the weak
waves. Its wave part takes the friction factor of the ripple roughness
times the efficiency μ_w, and near the threshold of motion a small rise
of the stress raises T^1.5 several times. Under the weak waves the mean
skin friction of the runs stays below the threshold or just above it,
and only the crests of the larger waves pick up sand. Under the strong
waves the mean of T^1.5 of the runs was 2.2 to 4.4 times T^1.5 of the
mean skin friction. An earlier version of this section took the peak
orbital diameter U T_p/π for A_w, as the text of Part I came out of the
extraction of the paper, and its estimate had 0.12 to 0.21 in the flume
of Lesser et al. and 0.00 to 0.61 in the Delta Flume. Tests 2B and 2C
stayed lowest in every setting, and why was not found. The lowest samples of these two lay 3
to 3.5 cm above the bed, about the ripple roughness of Part I for these
waves (3.15 cm).

Within the mixing layer the mean concentration of the runs was that of
the exponential profile of the mean reference concentration at the
reference level and 1.1 to 2.2 times it at 10 cm. The wave-averaged
profile has no vertical flow, and the runs have the flow under the
waves.

**What this settles, and what it does not.** Under irregular waves that
do not break, the option with the inputs of van Rijn had the measured
concentration at the lowest sample within a factor of two in five of
eight Delta Flume tests, and five and ten layers agreed within 7% below
the top of the mixing layer. The module as it stands for a flat bed (a)
was low by 1.5 to 7 times in eight of the nine tests. The ripple roughness, the
reference level and the suspended size have to be given for each case,
and the amplitude of the significant wave is an option. Under the weak
waves the concentrations were a fifth to two fifths of the measured
ones, and the time-averaged stress of van Rijn raised them to 0.29 to
0.73 (6.49). Above the mixing layer
the runs depend on the layers and lack the mixing of the upper half of
the depth. The cases with a current, the surf zone (LIP11D) and the
transport were not compared. The measurements came from a figure and
from a table read from the text of a paper (its columns checked against
the values and against Chung et al. 2001), the depth and the period of
the flume of Lesser et al. were taken from van Rijn et al. (1993), and
the beds of the Delta Flume tests were taken flat with the depth of the
table.

The regression case `sedirr` (twelve peak periods of the flume of Lesser
et al. with setting b and five layers; setting c since 6.49, which gives
its numbers since then) keeps the record of the concentration at the
heights. Its restart gives the continuous run (no
difference in the record). Its parallel run gives the serial one to
3.5·10⁻⁶ m at the gauge after 30 s, 1.5·10⁻⁵ of the largest load and
7·10⁻⁶ of the largest concentration. The parallel runs of NHFOAM differ
from the serial ones by about 10⁻⁷ m at the processor boundary, here
next to the gauge, and the difference grows over the 30 s of irregular
waves, so the check allows 10⁻⁵ m for this case (10⁻⁶ m for the others).
A check of the suite compares the record in the bottom cell with the
profile that the cell carries (to 1.2·10⁻⁵) and the growth of the load
with the pick-up less the deposition at the reference level (within
1.6% of the pick-up).
`validation/wave_concentration.py` builds the runs, prints the tables
and draws the figure.

### 6.49 The reference concentration of van Rijn's time-averaged stress

Section 6.48 left the concentrations under weak waves at a fifth to two
fifths of the measured ones. This section adds the time-averaged
effective stress of van Rijn (2007) as an option for the reference
concentration and runs the benchmarks of 6.48 with it.

**The option** (`referenceStress timeAveraged` in the `sediment`
dictionary, with `pickup reference` and `skinFriction wave`). The
default takes T^1.5 of the skin friction of each time step. The option
takes the excess Shields number T of

```
τ'/ρ = (κ |⟨u_b⟩| / L₁)² + μ_w f_w U_w²/4,     f_w = exp(−6 + 5.2 (A_w/k_sw)^−0.19),     A_w = U_w T_p/2π,
```

with ⟨u_b⟩ and U_w the running mean and amplitude of the velocity of the
bottom cell (√2 rms, or 2 rms with `waveMixingAmplitude significant`),
L₁ = ln(30 z₁/k_s) of the cell centre, k_sw = `waveRoughness`, f_w at
most `waveFrictionMax`, and μ_w = `waveEfficiency` (default 0.7/D*
between 0.14 and 0.35). Van Rijn sums a current part and the wave part
μ_w τ_w (Part II). His notes on simple transport formulae and on his
TSAND model give τ_w = ¼ ρ f_w U_w², the mean of the quadratic stress
over a sinusoid, and A_w = U_w T_p/2π, the peak orbital excursion (van
Rijn, n.d.; 2023). The text of Part I, as it came out of the
extraction of the paper, calls A_w the peak orbital diameter, U_w T_p/π,
and the first version of the option took that reading. The two notes,
read online, agree with each other and with the excursion that
`waveMixing` takes for the thickness of the wave boundary layer (6.47),
so the option now takes the excursion. His current part has an
efficiency and an interaction factor with the waves. Here it is the log
law of the grain roughness at the cell centre, and the interaction
factor is 1. T^1.5 is the same over a wave, and the bedload keeps the
skin friction of each time step. The first runs stopped with a
floating-point exception: over still water the amplitude is tiny and
the exponential overflowed. The exponent is now capped at that of
`waveFrictionMax`.

**A steady current.** The pick-up flume of van Rijn (1986) of 6.24
(reference concentration at 5 mm, 20 layers, 90 s) ran with
`skinFriction wave` and without and with the option. With the option
the concentrations above the bottom cell were 1.089 to 1.104 times
those without, from 6 m on, with A_w the excursion as with the diameter.
Its Shields number at the end (0.214 at 6 m) was within 1% of the log
law of the velocity of the bottom cell (0.212), and that of
`skinFriction wave` alone was 4% lower (0.203). The velocity of the
bottom cell was still falling at 90 s and lay 1.7 mm/s below its running
mean over 10 s. `skinFriction wave` reads that departure as a wave
velocity at the edge of the boundary layer and weights it by L₁/L_δ, 5
here. So the option keeps the log law in a steady current, and the skin
friction of 6.46 is sensitive to a current that still changes.

**The benchmarks** (setting c, setting b of 6.48 with the option; five
layers, ten for the flume of Lesser et al. and test 1C). The table has
the mean reference concentration of b and c at the reference level of
each test, the concentration at the lowest sample over the measured one
for b, for c, for the first runs of c (with the diameter) and for the
estimate of 6.48.

| test | ψ | ⟨c_a⟩ b / c [kg/m³] | b | c | c, diameter | estimate |
|---|---|---|---|---|---|---|
| Lesser et al. | 28 | 0.284 / 0.820 | 0.21 | 0.62 | 0.18 | 0.54 |
| 1997 1A | 48 | 0.804 / 1.395 | 0.43 | 0.73 | 0.30 | 0.61 |
| 1997 1B | 74 | 1.672 / 2.403 | 0.77 | 1.07 | 0.50 | 0.93 |
| 1997 1C | 101 | 1.001 / 1.700 | 0.93 | 1.52 | 0.73 | 1.39 |
| 1997 1D | 155 | 1.766 / 1.889 | 1.05 | 1.08 | 0.58 | 1.16 |
| 1997 1E | 217 | 2.648 / 1.306 | 1.30 | 0.63 | 0.38 | 0.89 |
| 1987 2B | 22 | 0.111 / 0.176 | 0.18 | 0.29 | 0.05 | 0.17 |
| 1987 2C | 39 | 0.244 / 0.522 | 0.18 | 0.40 | 0.12 | 0.31 |
| 1987 2E | 123 | 1.969 / 2.460 | 0.86 | 1.08 | 0.54 | 1.04 |

The option raised the mean reference concentration in eight of the nine
tests, to 1.07 to 2.89 times that of setting b, and lowered it in 1E
(0.49). The concentration at the lowest sample was 0.29 to 1.52 of the
measured one. Six of the eight Delta Flume tests were within a factor of
two (1A to 1E and 2E, 0.63 to 1.52), where setting b had five. Under the
weak waves (the flume of Lesser et al., 1A, 2B and 2C) it had 0.29 to
0.73, against 0.18 to 0.43 with setting b. In the flume of Lesser et al.
it had 0.62 to 1.17 of the measured concentration below 5 cm and 2.1 at
7.3 and 10.4 cm. Ten layers had 0.97 to 0.99 of the concentrations of
five up to 7.3 cm there and 0.96 to 0.97 in 1C up to 10 cm. The mean
current gave 0.05 to 2.4% of the mean stress. With the diameter, the first runs
of c had 0.05 to 0.73, three of the eight tests within a factor of two.

The runs had 0.93 to 1.20 times the estimate in six tests. Under the
weakest waves (2C and 2B) they had 1.29 and 1.75 times it, since the
running amplitude rises and falls with the wave groups and T^1.5 weighs
the larger values. In 1E they had 0.71 times it, since the runs take the
ripple roughness of the linear amplitude (0.32 cm) and the estimate that
of the runs (0.66 cm). In the runs the friction factor of the option was
0.016 to 0.20, largest under the weak waves over the rough ripples of
the flume of Lesser et al., and that of the estimate was 0.022 to 0.126.
With the diameter the estimate had 0.017 to 0.078.

![the reference concentration of van Rijn's time-averaged stress](doc/figures/wave_concentration_mean.png)

*(a) The flume of Lesser et al. (2004): measured, DELFT3D (read from
their figure), setting b and setting c on five and ten layers.
(b) Computed against measured concentration at the sampling heights for
b and c. (c) The ratio at the lowest sample against the mobility number
for the three settings.*

**What this settles, and what it does not.** With van Rijn's
time-averaged effective stress, and A_w the peak orbital excursion of
his notes, the concentrations under irregular waves came closer to the
measurements than with the skin friction of each time step. Six of the
eight Delta Flume tests were within a factor of two, and the weak waves
rose from a fifth to two fifths of the measured concentration to 0.29 to
0.73. Tests 2B and 2C stayed low (0.29 and 0.40), and 1E fell to 0.63.
So part of the low concentrations under weak waves of 6.48 came from the
skin friction of the grains in the reference concentration, where van
Rijn takes the friction factor of the ripples with his efficiency. The
option gives the reference concentration that van Rijn fitted his
constants to, and that reference concentration needs his ripple
roughness, reference level and suspended size of setting b. The option
stays off by default, as the other sections ran without it, and setting
c is the closer setting for irregular waves over ripples that do not
break. In a steady current it gives the log law of the mean velocity,
where the skin friction of 6.46 is sensitive to a flow that still
changes. The definition of A_w rests on van Rijn's notes, since the
published Part I was read only as extracted text.

The regression case `sedirr` of 6.48 has the option (setting c). Its
restart gives the continuous run (no difference in the record), and its
parallel run the serial one to 3.5·10⁻⁶ m at the gauge, 3·10⁻⁶ of the
largest load and 1.3·10⁻⁵ of the largest concentration. The check of the
balance replays the time-averaged stress from the recorded velocity of
the bottom cell (`sediment.mean_reference_stress`) and closes within 2%
of the pick-up. Over the 275 s of the run of the flume of Lesser et al.
it closes within 0.7%, and with the reference concentration of each time
step in its place it would miss by 1.5 times the pick-up.
`validation/wave_concentration.py` builds the runs of setting c with the
others, `table` prints the numbers above and `plotmean` draws the
figure.

### 6.50 Gauges between the columns, and the landslide against NHWAVE at two resolutions

Section 6.29 found the trough above Enet & Grilli's slide 20% deeper than
measured and the trailing waves too large, while NHWAVE was closer to the
measurements. This section finds that most of the excess at the trough came
from where the gauge was read, and that NHWAVE's closer agreement comes from
its horizontal resolution.

**Gauges between the columns** (`gaugeInterpolation linear` in
`NHFOAMProperties`). The gauges take the elevation of the nearest column.
Gauge 1 of the benchmark lies above the top of the slide at x = 0.551 m, and
its nearest column was centred 1.15 cm downslope, where the surface fell by
about 1.6 mm per cm at the time of the trough. With `gaugeInterpolation
linear` the solver interpolates the elevation at the gauge. The column whose
surface face contains the point is split into triangles of its centre and
two neighbouring face points, and the elevation is the barycentric
combination of the column value and of the values at the two points. These
are the inverse-distance averages of the columns around each point, as the
mesh motion takes them. A linear surface on a uniform grid is reproduced
exactly. The triangle and its weights are found once, since the columns move
only vertically. A gauge that lies in no column keeps the nearest one, with
a warning. The default stays `nearest`, so the records of the earlier
sections are unchanged, and the records of velocity, stress and
concentration keep the nearest column.

*Checks.* A standing wave (kh = 1, 32 columns per wavelength, 5 layers,
three periods) was recorded between the columns. The largest elevation at
three gauges was 0.634, 0.0995 and 0.472 mm with the nearest column and
0.662, 0.0799 and 0.538 mm with the interpolation, against a|cos kx| =
0.664, 0.0785 and 0.540 mm (0.996 mm with both at a column centre, against
0.995). The regression case `gaugelin` is a closed basin of 1.2 m by 0.6 m,
0.3 m deep, with an oblique standing wave on columns of two widths in x (4.8
and 5.1 cm) and graded in y. Its seven gauges lie inside a column, on the
line between the two blocks, on the wall y = 0, at a corner of the basin, on
the processor boundary of the parallel check, at a column centre and outside
the basin. The suite replays the interpolation from the elevation written at
the end and the mesh, and the records agree with it to 6·10⁻¹³ m. The
parallel run gives the serial one to 1·10⁻⁷ m. Its restart gives the
continuous run to 10⁻¹⁰ m on v1912 and to 1.8·10⁻⁶ m on v2412. The
difference on v2412 is in the field as much as at the gauges, so it does not
come from them. It appears with the backward time scheme and not with Euler
steps, and it is the first restart of a three-dimensional case with side
walls in the suite. Its cause was not found, and the check allows 10⁻⁵ m for
this case.

**The landslide with the gauges interpolated**
(`validation/landslide_resolution.py`; the runs of 6.29 repeated with
`gaugeInterpolation linear`: domain of 7 m with the wall at 0.2 m,
Δx = 2.5 cm, `limitedLinearV`). The first trough at g1 and the first three
crests at g2 and g3 [mm]; the measured trough is the running mean over
10 ms (−12.9 mm over the 50 ms of 6.29):

| | g1 | g2 | g3 |
|---|---|---|---|
| measured | −13.1 | 14.9, 9.0, 3.2 | 22.0, 11.2, 3.3 |
| NHFOAM, 3 layers | −13.7 | 15.3, 10.4, 5.3 | 20.2, 13.0, 7.3 |
| NHFOAM, 5 layers | −13.9 | 16.8, 12.9, 7.0 | 23.3, 15.2, 8.4 |
| NHFOAM, 10 layers | −13.9 | | |
| NHFOAM, 5 layers, `filteredLinear2V` | −13.8 | | |
| NHFOAM, 5 layers, a₀ = 1.197 m/s² | −14.7 | | |
| NHFOAM, 5 layers, `filteredLinear2V`, beach (6.5) | −13.4 | | |
| NHWAVE, Δx = 2 cm, 3 layers | −11.5 | 16.3, 8.3, 1.1 | 20.5, 12.9, 2.5 |
| NHWAVE, Δx = 1 cm, 3 layers | −13.3 | 16.5, 11.2, 4.2 | 19.7, 15.2 |

The rows with g1 alone ran for 0.8 s. With the gauges interpolated the
trough above the slide is −13.4 to −13.9 mm against −13.1 mm measured, 3 to
7% deeper, where the nearest column gave −15.5 to −15.8 mm. With the
initial acceleration of the kinematics file it is −14.7 mm, 13% deeper. The early
lag of 6.29 is gone as well: at 0.2 s and 0.3 s the runs have −1.2 and
−4.7 mm, against −1.2 and −5.5 mm measured (the nearest column had −0.45
and −3.7 mm). The crests at g2 are 0.4 to 0.8 mm lower than at the nearest
column, which lies 0.65 cm downslope and 1.25 cm off the gauge, and the
excess of the trailing waves stays: the third crest at g2 is 1.7 times
(3 layers) and 2.2 times (5 layers) the measured one.

**NHWAVE at two resolutions.** NHWAVE ran on its benchmark set-up
(Δx = 2 cm, 3 layers, the full beach) and on Δx = 1 cm (domain shortened to
5 m with a sponge over the last metre, and 3.2 s; for 0.6 s and a domain of
4 m by 1.2 m at d = 120 mm). Its gauges are the cells that contain them, at
most 0.7 cm from the gauge. At d = 61 mm the trough above the slide went
from −11.5 to −13.3 mm on the finer grid, and the second and third crests
at g2 from 8.3 and 1.1 mm to 11.2 and 4.2 mm, which is about where NHFOAM
is with three layers. At d = 120 mm the trough went from −5.3 to −5.7 mm
(measured −5.1). So NHWAVE's closer agreement with the measured decay of 5.5
and 6.29 comes from the damping of its scheme on the grid of the example,
as on the flat bed of 6.29 (0.73 to 0.97 of the tail of linear theory). Its
leading wave at g1 moves towards NHFOAM's when the grid is refined.

**What else was ruled out.** NHWAVE takes the bed acceleration into its
pressure through the bottom condition ∂p/∂σ = ρ D ∂²h/∂t² (its
`generate_coef_rhs`), which leaves out the advective part of the
acceleration of the moving bed. NHFOAM prescribes the flux through the
moving bottom face instead. In a copy of NHWAVE the term was set to zero, or
replaced by −ρ D Dw_b/Dt with w_b = −h_t − u h_x − v h_y: the trough at g1
was −11.7 and −11.6 mm against −11.5 mm, so the bottom condition does not
matter here. The two models also place the slide differently: NHFOAM
measures the thickness normal to the slope and the length along it, and
NHWAVE takes the thickness vertical and the length horizontal, so that the
top of NHWAVE's slide lies 2.9 mm deeper. With the other model's slide the
trough changed by 4% (NHFOAM, −13.2 mm against −13.7 mm) and 3% (NHWAVE,
−11.8 mm against −11.5 mm). In NHFOAM, half the time step changed the
trough by 0.02% (d = 61 mm, 3 layers), and at d = 120 mm (3 layers, 0.8 s)
five correctors with four non-orthogonal ones changed it by less than
0.01%, Δx = 2 cm by 0.4% and the beach by 0.4%. At d = 61 mm the beach
made it 2% shallower (5 layers, `filteredLinear2V`).

**The deeper slide** (d = 120 mm, 5 layers, 4 s; its g1 lies 0.07 cm from a
column centre, so the gauges change little: −6.4 mm at g1 against −6.5 mm
at the nearest column; the measured troughs and crests at g2 and g4 are
running means over 50 ms, as in 6.29):

| | g1 trough | g2: trough, crests | g4: trough, crests |
|---|---|---|---|
| measured | −5.1 | −9.2; 6.6, 3.1, 0.8 | −6.6; 6.8, 4.1, 3.0 |
| NHFOAM | −6.4 | −10.4; 8.2, 4.8, 1.0 | −8.1; 8.1, 5.1, 3.0 |
| NHFOAM, 3 layers (0.8 s) | −6.2 | | |
| NHWAVE, Δx = 2 cm (0.8 s) | −5.3 | | |
| NHWAVE, Δx = 1 cm (0.6 s) | −5.7 | | |

![the landslide against NHWAVE at two resolutions](doc/figures/landslide_resolution.png)

*(a) Gauge 1 above the slide, d = 61 mm, with the gauges interpolated;
(b) gauge 1, d = 120 mm; (c) gauge 2, d = 61 mm: the measured records
(running means over 10 ms at g1 and 50 ms at g2), NHFOAM with 3 and 5
layers and NHWAVE with Δx = 2 and 1 cm.*

**What this settles, and what it does not.** At d = 61 mm the trough above
the slide is within 3 to 7% of the measurement once the gauge is read
where it is, and NHWAVE on a grid of 1 cm agrees with NHFOAM. The two models
agree on the trailing waves too, at the same resolution: both are too large,
and NHWAVE's smaller trailing waves on the grid of its example come from
the damping of its scheme. At d = 120 mm the trough is 20 to 25% deeper than
measured, and NHWAVE moves from 4% to 12% when refined. What remains is
common to the two inviscid models: the motion of the real slide in its first
second, the water that passes through the 4 mm gap under it, and losses in
the flow around the body (separation behind it), as 6.29 listed. Neither
model has slides that deform. NHWAVE has three such models (a two-layer
granular slide after Ma et al. 2015, a viscous fluid slide and a deformable
granular slide), and NHFOAM has only prescribed rigid slides and uplift
(6.51 adds a bed motion read from files, for the slides of other models).
`landslide_resolution.py` builds the NHFOAM runs (`build`), writes the
inputs of the NHWAVE runs from its example (`nhwave`), prints the numbers
(`table`) and draws the figure (`plot`).

### 6.51 A bed motion read from files, for the slides of other models

Section 6.50 ended with what NHFOAM lacks for landslides, slides that
deform. With `bottomMotion { type file; }` the displacement of the bed is
read from files, so that the slide of a granular or viscous model (the
thickness of the slide of sedInterFoam, for example) drives the waves of
NHFOAM, which carries them into the far field.

**The files.** A folder (`constant/bottomMotion` by default, relative to
the case) holds plain text: `x` (nx increasing values), an optional `y`,
`times`, and one record per time named `0`, `1`, ... with nx·ny values, x
running fastest. The displacement is vertical and is added to the bottom of
the mesh, as for the uplift and the rigid slide, so a slide is given by its
vertical thickness above the bed of the mesh. The solver interpolates the
records bilinearly in x and y, and in time with the piecewise cubic Hermite
polynomials of pchip (the slopes of Fritsch & Butland 1984 and one-sided end
slopes, as SciPy's `PchipInterpolator` computes them), which keep the bed
velocity continuous and the displacement within the values of the records.
`timeInterpolation linear` interpolates linearly. The first record holds
before its time and the last one after it. Outside the grid the
displacement is zero, and a record that does not go to zero at the edge of
its grid gives a warning. The records are read when the time reaches them
and released behind it, so that a long record of a three-dimensional slide
does not have to fit in memory. `validation/bed_file.py` writes and reads
the files and interpolates them as the solver does.

**Checks.** The regression case `bedfile` is the basin of `gaugelin` with a
mound that grows and moves, on a grid of seven by five uneven points with five
records at uneven times. At five written times, between the records and
after the last one, the bottom of the mesh agreed with the interpolation of
the files in Python to 5·10⁻¹⁷ m. The bottom of the parallel run was the
serial one exactly, and the surface agreed to 3·10⁻⁷ m. An uplift read from
files gave its serial run to 7.4·10⁻⁸ m in parallel, as the uplift of the
solver did, and the largest elevations of the two at the gauges differed
by 0.4 µm in 1.18 mm. The restart gave the continuous run to 10⁻¹⁶ m on v1912 and to
1.3·10⁻⁵ m on v2412. The three-dimensional restart of v2412 (6.50) is larger
with a moving bottom, and two-dimensional runs with a bottom read from files
restart on v2412 to 5·10⁻¹³ m.

The thin body of 6.29 (5 mm thick, over a flat bed in 0.3 m of water, three
layers, Δx = 2.5 cm, 4 s) was written to files on a grid of 1 cm and read
back (`validation/bed_file.py`):

| records | difference from the solver's body at the four gauges |
|---|---|
| every 0.01 s, pchip | 0.009 mm (0.09% of the range) |
| every 0.02 s, pchip | 0.018 mm (0.18%) |
| every 0.05 s, pchip | 0.057 mm (0.57%) |
| every 0.02 s, linear | 0.018 mm (0.18%) |

Linear interpolation in time gave the records of pchip to 0.013 mm. Neither
added short waves: the records less their running mean over 0.05 s have the
same rms in the four runs (5 to 10 µm, depending on the gauge).

A body that spreads as it moves tests a bed that deforms. Its length grows as
1 + t/τ (τ = 1 s) and its thickness falls in proportion, with the law of
motion of 6.29, and its records are 0.02 s apart. Linear potential theory
for the same bed motion (`slide_theory.py`) gave:

| run | rms of the difference (share of the range) | largest crest, NHFOAM / theory | rms of the tail / theory |
|---|---|---|---|
| spreading body, 3 layers | 0.006–0.012 | 0.96–1.00 | 0.96–0.98 |
| spreading body, 5 layers | 0.005–0.009 | 0.98–1.01 | 0.97–1.01 |
| rigid body of the solver, 3 layers | 0.008–0.020 | 0.90–1.01 | 0.92–0.97 |

![bed file](doc/figures/bed_file.png)

*(a) The rigid body of 6.29 at x = 4 and 6 m: linear theory, the body of
the solver and its records every 0.02 s with pchip and linear interpolation
in time; (b) the spreading body, read from files, with three and five
layers, against linear theory.*

**From sedInterFoam.** `validation/slide_from_sedinterfoam.py` turns the
solid fraction of a two-dimensional sedInterFoam (or sedFoam) case into
these files. At each written time the fraction is interpolated linearly on
the Delaunay triangles of the cell centres onto vertical lines a distance
dx apart. The top of the slide is the highest crossing of an iso-value (0.3
by default) on each line, and the thickness is its height above the rigid
bed, which is given as a piecewise-linear profile. The script reads ascii
and binary fields, compressed or not, and decomposed cases, and the cell
centres come from `postProcess -func writeCellCentres -time 0`. A synthetic
case checks it (`slide_from_sedinterfoam.py selftest <dir>`): a mound that
slides and spreads on the slope of Grilli et al. (2017), on scattered cell
centres 2.5 mm apart with an interface 1.5 mm thick, written in binary and
ascii, and once in two processor directories. The thickness came back to
0.2–0.5 mm rms over the mound, 2 mm at most at its thin edges, and its area
to 0.3%.

**The granular slide of Grilli et al. (2017).** `validation/grilli2017.py`
builds the flume of their Test 17 for NHFOAM: a 35° slope down to the flume
bottom at x = 1.08 m, still water 0.330 m deep, a dry beach with wetting and
drying from x = 0.5 m, a wall at x = 6 m and the gauges WG1 to WG4 at x =
1.4, 2.4, 3.4 and 4.4 m, with the slide from the files of a sedInterFoam
run. The set-up was run with a rigid copy of the initial wedge sliding down
the slope (`grilli2017.py wedge`). The wedge tests the geometry, the dry
beach and the face of the slide (0.1 m high over one column) on the
σ-mesh, and it is not a model of the slide. The run was stable, and its
waves reached the four gauges at the measured times, two to three times as
high as measured. The comparison with the measured records needs the solid fraction
of the sedInterFoam run, which is not in this repository.

## 7. Limitations (this version)

- **Wetting and drying** has been tested in 2DV, on triangulated strips,
  around a conical island (6.9) and in the Monai valley (6.11, 6.12).
  The film acts as a wet bed (in NHWAVE too), so thin swash flows run slower
  than over a truly dry bed, and puddles of a few millimetres above the film
  stay on the beach in the backwash; on triangles the run-up is 8% lower
  than on the structured mesh and the backwash slower (5.8). A narrow cell
  at the shoreline raises the errors, and so does a valley only a few cells
  wide: at the head of the Monai valley the run-up is 17% below the
  measured mean on the benchmark grid and 27% on a grid twice as coarse.
  It takes 0.7 cm cells in the valley, on a mesh refined there, to bring it
  into the measured range, and it still rises with 0.35 cm cells (6.12).
  The film thickness is not the limit there. It needs the interface
  pressure.
- **Breaking.** The default set (the whole broken wave hydrostatic, a
  mixing length of the depth, SWASH's cap; 6.14, 6.17) with the onset
  α = 0.6 (0.5 with two layers) breaks Ting & Kirby's (on the measured
  bed) and Hansen & Svendsen's spilling breakers where they were measured
  to break with two and three layers, and gives the surf-zone heights of
  Ting & Kirby to 0.3–0.5 cm rms without a bias with 2 to 10 layers
  (6.31). It gives the three flume tests with irregular waves to 0.5–1.2
  cm rms with one or two layers and the short waves over the Petten
  foreshore to 0.2–0.4 m. One layer keeps the onset of those flume tests
  (0.35), with which these regular spilling breakers break 1 to 2 m
  early; with 0.5 they break at the measured point but the flume tests
  are 0.4 to 1.5 cm worse. With five and ten layers the onset of 0.6
  broke the waves 0.1 to 0.8 m early, since their fronts steepen
  further before they break; the default now grows with the layers (0.7
  with five, 1.0 with ten), which puts the breaking point of both beaches
  where it was measured and keeps the crest to it (6.38). Open with it:
  the crests of five and ten layers follow the shoaling of an inviscid
  wave and reach 18.1 and 18.9 cm before they break on Ting & Kirby's
  beach (measured 16.5 cm), since the flume waves lost energy before
  breaking, which the model has no term for (an eddy viscosity before
  the onset, `alphaVisc`, gives the measured plateau but delays the
  onset by 0.5 m; 6.38); with three layers the crest falls at once at
  the breaking point where the measured one keeps its height for 0.1 to
  0.3 m (a hydrostatic front that grows after the onset kept 1.3 cm of
  it, 6.33; keeping the rising front non-hydrostatic, `hydrostaticDelay
  2`, off by default, keeps most of it on both beaches with three to ten
  layers and leaves the inner surf zone up to 0.2 cm high, 6.39); with
  five and ten layers the default undertow is twice the measured one,
  since nothing mixes the mean flow between the layers (6.31). The
  eddy viscosity that grows after breaking and the roller stress
  (`verticalViscosity 0.01; rollerStress 1;`, off by default) give its
  profile to 0.035–0.038 √(gh) rms and keep the breaking point and the
  heights with two and three layers, but with five and ten layers they
  still move the breaking point 0.1 to 0.3 m seawards and lower the surf
  zone of Ting & Kirby by 0.3 to 0.5 cm, and from 8.5 m on the undertow
  is half the measured one, since the roller's mass flux is missing
  (6.32), and carrying the water above the trough at the wave speed
  damped the waves (6.33). The mass flux of the roller (`rollerFlux 0.9`)
  brings the undertow to its measured strength at 7.3 to 7.9 m and to
  0.48 to 0.76 of it from 8.5 m on without changing the heights, but
  makes that of the transition region (6.67 m) 1.7 to 1.9 times the
  measured one (6.34).
  The momentum flux of the roller (`rollerMomentum 1`) brings that to 1.5
  times with three and ten layers and the breaking heights of three layers
  within 0.4 cm of the measured ones, but delays the set-up, and the
  inner surf zone is still a third weaker than measured; twice the term
  fits the undertow and moves the breaking point (6.36). With random
  waves on the 1/20 beach of Okayasu & Katayama (1992) the momentum flux
  gives 0.98 to 1.14 of the measured undertow on five of six lines, but
  just after the breaking point the undertow is 1.4 times the measured
  one with regular and random waves, with the wrong profile there for
  regular waves (6.37). That excess is not caused by the crest falling at
  once, nor by the shear frozen in the hydrostatic columns, and relaxing
  the shear gives the measured profile but lets the breaking point
  wander (6.39);
  the onset needs
  Δx = 5 cm and Δt = 0.01 s for 1 s waves over a 6 cm deep bar (6.16); and
  without the cap runs at prototype scale stop at the front of the largest
  bores, for a reason that is removed, not explained (6.17). The front
  alone (`persistence threshold` or `crest`) leaves the surf zone 6–7 cm
  too high on Ting & Kirby's beach, where SWASH is reported to need two
  layers (6.13). The kinematic onset with B_k ≈ 0.7–0.8 is promising but
  tested on the two 2DV beaches only; its crest-speed estimate does not
  look across processor boundaries.
- **Turbulence closure.** `kOmegaLF` gives the undertow its measured
  strength (0.93 to 1.02 of it on the measured bed of Ting & Kirby's
  beach) but alone not the measured turbulent kinetic energy, which it
  puts at the breaking point where the measured one grows into the inner
  surf zone. With the flux of k through the surface of the breaking fronts
  (`kSurfaceFlux 0.1`) the turbulence below the trough is 0.8 to 1.4 times
  the measured one from 7.9 m on and twice it at 7.3 m, and the undertow
  then needs the mass flux and the stress of the roller (6.42); the
  shares (0.1 with the closure alone, 0.05 with the roller) were set on
  that beach alone. On the 1/20 slope of Okayasu & Katayama the set with
  the roller gave the best undertow of random waves (1.63 cm/s rms) but
  not of regular waves, where three layers with a constant vertical
  viscosity stay 0.8 cm/s closer (6.43). The closure does not replace the
  breaking eddy viscosity. With wall functions on a no-slip bed and bottom
  cells 2 to 4 cm thick the waves break 0.2 to 0.5 m early on Ting &
  Kirby's beach and, with ten layers, 0.2 to 0.3 m late on Hansen &
  Svendsen's, and the undertow before breaking is too strong at the bed.
  The wall functions have a fifth of the bed shear stress there. A slip
  bed with the quadratic friction has the stress of the laminar boundary
  layer of the flume waves at the crest (C_d = 0.006 for waves of 2 s)
  and brings the undertow of regular waves on Okayasu & Katayama's slope
  to 3.76 cm/s and of random waves to 1.55 cm/s. The breaking point of
  the closure follows the bed friction (0.6 m between none and
  C_d = 0.012 with five layers on Ting & Kirby's beach), and with the
  friction the closure with ten layers still has its largest height
  0.3 m shoreward of the measured one on Hansen & Svendsen's beach
  (6.7, 6.31, 6.32, 6.42–6.45).
- **Longshore current** (test 4.7) has been run on a grid three to four
  times coarser alongshore than Ma et al.'s. There both NHFOAM and NHWAVE
  give two thirds of the measured current, at about the right place
  (`longshore.visser(..., dx=0.0343, ny=128, nproc=8)` writes the fine grid).
  With the present default the current is the same and the wave heights
  are 0.3 cm rms further from the measured ones than with the default of
  6.17, since the onset of five layers (0.7) comes late on 4 cm columns
  (6.41).
- **Wave generation** is linear unless `secondOrder yes` adds the bound
  long waves of irregular waves (5.10); the bound superharmonics are not
  added, and with the option the long waves over the Petten foreshore are
  further from the measured ones than without. Measured records enter with a depth-uniform
  long-wave velocity; under very steep pulses (H/h ≈ 0.6–0.7) the boundary
  column falls behind the crest (14% in case C of 6.10) and the absorption
  makes up the volume. The absorbing boundary is uniform over the depth
  and reflects 9–13% at kh ≈ 1.7. The wavemaker takes the velocity at the
  face centres unless `layerAverage yes` is set, which costs 2–5% of the
  wave height with one or two layers (6.13); the wave zones always take
  it at the cell centres. Short-crested waves have been tested on a flat bottom
  against their target and behind a shoal against measurements, where
  the pattern of two directional seas is right and their level 5 to 11%
  low through the loss of the short components on the way (6.26). With the TVD scheme irregular waves
  lose height on the way (SWASH's tutorial 3, kd = 1.7, 9% of the peak
  band in eight wavelengths with two layers and 6% with five). The
  limiter is the cause, and the blended scheme `localBlended` brings the
  loss to 5.4% (6.18). The backward time scheme takes a further 390
  (Δt/T)³ c/c_g per wavelength, which damps the tail of a spectrum unless
  the time step suits it; the scheme `nhCrankNicolson 1 1` does not have
  this damping and brings the loss of tutorial 3 to 4.5% and the
  directional seas behind a shoal from 5–11% to 1–8% below the measured
  heights (6.40). It overshoots the run-up of a bore on a dry beach by a
  quarter, so it is an option, and the validation cases and all tutorials
  but `irregularWaves` still run with the TVD scheme and backward. What
  is left is lost at the boundary wavemaker and within some metres of it,
  2–4% of the height, and is not explained.
- **Structures.** The discharge over a crest and the pressure force on
  walls are outputs now (5.11, 6.19). Overtopping and run-up have been
  set against design formulas only, not against measurements, in 2DV, on
  a 1 m grid and without friction, and the run-up of long waves on the
  Petten dike is 13–20% below the formulas (6.41). The force has no friction
  part and has been tested for waves that do not break at the wall.
  Impact pressures of breaking waves are outside a model with a
  single-valued surface. Walls are boundaries of the mesh, so a structure
  inside the domain needs a mesh built around it (5.8).
- **Currents and nesting** (5.14, 6.22, 6.23). The current of a wave
  boundary is uniform or logarithmic over the depth and steady, and
  `streamFunction` waves and the second-order long waves do not take one.
  On the strong opposing current of Chawla & Kirby (2002) the growth of
  the waves and the blocking of small waves are right, but the breaking
  of steep waves on the current is too weak and the shift to longer
  periods is absent (6.25). Breaking that is limited by steepness has an
  onset by the front slope with two numbers set on that flume, not a
  closure. A nested boundary takes the parent's records as
  they are: depth-uniform velocities, or the cosh profile of one period,
  so short waves from a Boussinesq parent lose their vertical structure
  and the nest hands on the parent's errors (6.23). The nesting is one-way.
  SWAN spectra are read and turned into components, but no case has been
  run from a SWAN computation. In the wake of the island the period is 15%
  short on the grid that two cores allow.
- **Sediment** (5.15, 6.24). One grain size. No effect of the bed slope on
  the critical Shields number, no bedform roughness. The default skin
  friction is the log law of a current at the centre of the bottom cell:
  under waves it gives 0.3 to 0.5 of the wave skin friction on cells of
  2 to 4 cm (6.45, 6.46). `skinFriction wave` takes the log law at the
  edge of the wave boundary layer in its place (6.46). It was checked
  against its limits and not against measured transport, it has no phase
  lead, no acceleration effect and one wave period given by the user, and
  it overstates the peaks of weak waves on a strong current. Under waves
  the suspended load follows the height of the bottom cell on layers of
  centimetres unless `waveMixing` is on (6.46, 6.47). With it and the
  reference concentration the mean load is that of a resolved column
  within 1% in a flat flume with five to 40 layers, and ten layers have
  0.89 to 1.20 times the load of five on Ting & Kirby's beach. The size
  of that load was not checked against measurements: it rests on van
  Rijn's coefficients for mean profiles, on his lower limit of 0.1 m for
  the mixing layer (without it the load of a flume of 0.4 m is an
  eighth) and on a reference concentration taken at each time step. The
  mixing of the upper half of the depth and his factor for breaking are
  left out. The net suspended transport of waves stays sensitive to the
  layers, the running amplitude reads any unsteadiness as waves, and the
  pick-up function at 2 d₅₀ does not go with the option (6.47). Against
  measured concentrations under irregular waves that do not break (6.48)
  the option with van Rijn's inputs for ripples (his ripple roughness,
  reference level and suspended size, which the user gives, and
  `waveMixingAmplitude significant`) had the lowest sample of five of
  eight Delta Flume tests within a factor of two, but a fifth to two
  fifths of the measured concentration under weak waves, and the inputs
  of a flat bed were low by 1.5 to 7 times. Van Rijn's time-averaged
  effective stress (`referenceStress timeAveraged`, 6.49) had six of the
  eight within a factor of two and 0.29 to 0.73 of the measured
  concentration under weak waves. Tests 2B and 2C stayed low (0.29 and
  0.40), and the definition of A_w in its friction factor rests on van
  Rijn's notes. The option is off by default. No case with a current or a surf
  zone was compared. In a current that still changes, `skinFriction wave`
  weights the departure of the velocity from its running mean by
  L₁/L_δ (a Shields number 4% low in van Rijn's pick-up flume at 90 s,
  6.49). No beach
  profile has been run. The damping of the
  mixing by the suspension is van Rijn's algebraic one, not a buoyancy
  term of the turbulence model. A pick-up placed in the bottom cell
  (`pickupHeight 0`) acts on its height; with `pickupHeight` or the
  reference concentration the exchange does not depend on the layers with
  the channel mixing, and by 7% between 12 and 20 layers with k–ω. Bed
  changes are first order in time and explicit. Against van Rijn's flume
  experiments (6.24), with the closures he used, the suspended load over a
  loose bed is 1.27 times the measured one at 40 depths and adjusts faster
  than in the flume, and the trenches get their deepest point within 6 to
  20% but a depression downstream of it that is too short (rms 23 to 36 mm
  for depths of 80 to 100 mm); the infill hangs on the suspended feed.
  The avalanching and the cohesive pick-up have not been tested at all.
  The erosion of a dune by a tsunami bore (6.30) has a Brier skill of
  0.86 to 0.90 on sloping land with one set of options, but the scour
  behind the dune is 0.5 to 0.7 of the measured depth, and the result
  rests on the damping of the pick-up at high Shields numbers and on
  its level at the bed. Hindered settling is an option.
- **Vegetation and porous structures** (5.12, 6.20, 6.35). Stems are
  rigid, the convective term in rubble is not divided by n², and the drag
  coefficient has to be given. The turbulence of stems needs C_fε = 1.85
  with OpenFOAM's linear models (1.8 to 1.92 fitted the two channel runs,
  and the result changes fast with it), and the channel runs needed 1.4
  to 1.8 times the reported slope. k–ε blew up under waves breaking over
  a submerged breakwater; k–ω (`kOmegaLF`) ran. Behind that breakwater
  the waves come out 0.59 H_i with the default breaking set against a
  measured 0.75 H_i, 0.65 with `persistence crest` and ten layers, and
  0.74 with twenty layers, which break too late on the crest. Behind the
  3D porous block the highest crests come out 10–19% high, and gauge 15
  of that test is placed from its arrival time. Steep irregular waves
  need the blended or the TVD convection scheme. A dam break of 0.35 m
  onto 2 cm of water fails with ten layers on 5 mm columns. Not compared:
  the vortex shed from a block of spheres (Wu & Hsiao 2013).
- **Stratified flows** (5.13, 6.21). The equation of state is linear in
  one scalar, the Boussinesq approximation is used, and the scalar is
  explicit in the pressure step (solved after it). The channel
  run of 6.21 has a prescribed outflow and an inflow raised over a seiche
  period; the boundary that lets a current out and absorbs the surface
  waves (5.14) came later and has not been used for it. The LES of Zhou et al. (2017) has been run in a vertical
  plane only. OpenFOAM's function objects (probes) fail in the build used
  here, so the tests read written fields.
- **Trailing waves of the landslide** are up to three times the measured
  ones (5.5, 6.5). The beach, the late motion of the slide, breaking and
  the vertical resolution are not the cause (6.29), and NHWAVE on a grid
  of 1 cm has them too (6.50). Read at the gauge, the trough above the
  slide is 3 to 7% deeper than measured at d = 61 mm and 20 to 25% at
  d = 120 mm (6.50).
- **3D restarts on v2412.** With the backward time scheme the restart of
  the three-dimensional basin `gaugelin` differs from the continuous run
  by 1.8·10⁻⁶ m on v2412 (10⁻¹⁰ m on v1912, none with Euler steps), and
  the basin `bedfile`, with a moving bottom, by 1.3·10⁻⁵ m (10⁻¹⁶ m on
  v1912). Two-dimensional cases restart exactly on v2412. The cause was not
  found (6.50, 6.51).
- **Slides from files** (6.51). The displacement is vertical and
  single-valued, so a slide is given by its vertical thickness, and the
  σ-layers follow a bed as steep as the face of the slide (0.1 m over one
  column for the wedge of Grilli et al. 2017). `slide_from_sedinterfoam.py`
  reads two-dimensional cases only.
- **Phase over the submerged bar.** With 3 layers, NHFOAM and NHWAVE both
  have the waves behind the bar up to 0.08 s early (6.3), and with 10 layers
  all three models are 0.1–0.18 s early in case C (5.7).
- **OpenFOAM version.** Built and tested with v1912 and v2412 (section
  2). The releases after v2412 (v2506, v2512) have not been tried, and
  the conda-forge package of v2412 needs three settings that it does not
  make itself.

## 8. Roadmap

Done since the first version: prescribed seabed motion (uplift, rigid
slides), the hydrostatic front approximation, central convection,
surface-refined layers, velocity-only sponges, the pressure on the layer
interfaces (NHWAVE's arrangement) with a column preconditioner, and, from
the tests of Ma et al. (2012), second-order time integration (extrapolated
convecting flux) and filtered central convection for non-breaking waves.

Then wetting and drying (thin-film mask after NHWAVE, conservative
positivity limiter, upwind/TVD face depths, supercritical upwind fluxes),
quadratic bottom friction and stream-function wave generation, with the
run-up of test 4.5 and the surf zone of Ting & Kirby (6.6). Then the
breaking age and breaking eddy viscosity (Kennedy et al. 2000) with the
kinematic onset option, periodic lateral boundaries, log-law friction and
time averaging, with Ting & Kirby's undertow (6.7) and the longshore current
of test 4.7 (6.8). Then breaking across processor boundaries, exact
restarts, the crest-speed estimate of the kinematic onset, fractional
vertical mixing, the stabilised k–ω closure and the sensitivity study
(6.7); the boundary wavemaker with active absorption, the return current
and irregular waves (5.7); triangulated meshes with breaking, wetting and
drying and diffraction (5.8); the landslide with its beach (6.5); and the
regression suite (5.9). Then the record of the highest water level
(`etaMax`) and the solitary waves on a conical island, the first 3D test of
wetting and drying (6.9). Then measured records as wave input
(`theory timeSeries`: gauge and paddle records, 5.7) with the composite
beach of NTHMP benchmark 5 (6.10). Then free-surface snapshots at listed
times (`surfaceSnapshots`) with the tsunami run-up in the Monai valley of
NTHMP benchmark 7 (6.11), and that valley on quadrilateral meshes refined
around it, with the adaptive time step (6.12). Then the tutorials of SWASH
and its laboratory cases with one and two layers (6.13), with two options
that came out of them: SWASH's persistence rule for breaking columns
(`persistence crest`) and a wavemaker that integrates the velocity profile
over each layer (`layerAverage`). Then the flume tests of irregular
breaking waves that SWASH's paper uses, with their measurements read from
its figures, and from them a breaking set for one and two layers: the
whole broken wave hydrostatic (`persistence wave`) with the mixing length
of SWASH's `BREAK` command (`viscosity depth`) (6.14). Then the
viscosity caps (`nuLimit`, `nuMax`), second-order wave generation (5.10),
and that breaking set as the default, with the onset for one layer (6.17).

Next:

1. Breaking: the undertow of the transition region, still 1.4 to 1.5
   times the measured one with the momentum flux of the roller on Ting &
   Kirby's beach and with regular and random waves on a 1/20 slope (6.36,
   6.37), and that of the inner surf zone (6.32–6.36), neither of which
   the turbulence through the surface of the fronts removes (6.42), with
   the roller on Hansen & Svendsen's beach; the turbulence of the first
   metre after breaking, 1.5 times the measured one, which a length scale
   at the surface lowers only at the cost of the undertow (6.44); the
   breaking point of the closure, which follows the bed friction and is
   late on Hansen & Svendsen's beach with it (6.45); the energy the flume waves lose before
   they break, which leaves the crests of five and ten layers 1.5 to
   2.5 cm high before the breaking point on Ting & Kirby's beach (6.38),
   and the onset of more than ten layers; the front that stays non-hydrostatic
   (`hydrostaticDelay`, 6.39), which keeps the crest at the breaking
   point, as a default, once the surf zone it leaves 0.1 to 0.2 cm high
   is dealt with; an onset of one layer that fits both the
   flumes with irregular waves (0.35) and Haller's basin with regular
   waves (0.45 or 0.6; 0.45 is 0.15 to 0.95 cm rms worse on the flumes,
   6.41); the onset of five layers
   on coarse columns, which left the waves of the longshore test 0.5 cm
   high, and that of two layers for long swell on the Petten foreshore
   (6.41); the vegetation and breakwater tests of 6.20 and 6.35 with the
   present default (6.41);
   what
   makes alternating breaking columns at a large bore front grow without
   the cap; the kinematic onset (B_k ≈ 0.7–0.8) on more beaches, as an
   onset that does not need 5 cm and 0.01 s for 1 s waves; the rip
   channels of 6.16 on SWASH's 5 cm grid for the 1638 s of the test.
2. The 2 to 4% of the height that irregular waves lose at the boundary
   wavemaker and within some metres of it (6.18, 6.40), which is most of
   what the directional seas behind the shoal of Vincent & Briggs (1989)
   are still low by, and the outer lobes of the regular wave there, 0.2
   to 0.35 H₀ too high (6.26); `layerAverage` as the default, also in the
   wave zones, with new references for the regression suite; the blended
   convection scheme (6.18) and the time scheme `nhCrankNicolson` (6.40)
   as the schemes of the breaking tests and the tutorials, which needs
   the reruns of those tests, and a way to keep `nhCrankNicolson` from
   overshooting where a bore runs over dry land.
3. Sediment: the depression downstream of van Rijn's trenches (6.24),
   where the bed comes back too soon, and the adjustment of the pick-up
   flume, faster than measured; under waves the skin friction of 6.46
   against measured transport (a phase lead and the roughness of a
   mobile bed with it, the mixing layer at small scale, the net transport
   of waves, which still depends on the layers); for the suspension under
   waves (6.48, 6.49) the low concentrations of tests 2B and 2C, whether
   the time-averaged stress should be the default, van Rijn's ripple
   roughness and suspended size from the waves
   in place of user inputs, the mixing of the upper half of the depth,
   and the cases with a current of Lesser et al. and the surf zone of
   LIP11D; and a beach profile; a dam break over a
   mobile bed, graded sediment and a slope
   effect on the threshold. For the dune of 6.30: the scour
   at the lee foot, the measured concentrations, a sheet-flow layer, and
   thin fast flows that stop a run.
4. Breaking limited by steepness (deep water, opposing currents): a
   dissipation that fits the steep tests of 6.25, the full flume length
   with the sideband instability, and the random-wave tests of that paper.
   A nested case from a SWAN computation.
5. Stratified flows: a 3D LES of a stratified shear layer on a cluster
   (Zhou et al. 2017); an equation of state for sea water in place of the
   linear and quadratic terms, heat exchange through the surface, and a
   measured case with temperature (5.16 and 6.28 have exact answers and a
   comparison of two runs only).
6. Vegetation and porous structures (6.35): the fall of the waves over a
   submerged breakwater and the height behind it with one set (the
   persistence of breaking over a crest and the loss of ten layers behind
   it), the crests behind the 3D porous block, the convective term
   divided by n², flexible stems, and the vortex test of Wu & Hsiao
   (2013).
7. Overtopping and run-up against measurements (Van Gent's Petten tests,
   Saville's regular waves, the EurOtop data), and forces of bores on
   walls against flume tests.
8. The landslide: the measured motion of the slide in its first second in
   place of the fitted law, the gap under the slide and the flow around it
   (6.29, 6.50), the granular slide of Grilli et al. (2017) from the solid
   fraction of its sedInterFoam run (6.51), and the restart of 3D cases on
   v2412 (6.50, 6.51).
9. A build and the regression suite with the releases after v2412
   (v1912 and v2412 are done, section 2).
10. Depth-integrated granular slides on a finite-area mesh for landslide
   tsunamis (NTHMP benchmarks 4–5), as the two-layer granular, viscous and
   deformable slides of NHWAVE (6.50).
11. One-way, then two-way, coupling to interFoam/sedInterFoam relaxation
   zones.
12. Hybrid meshes: a fixed body-fitted region around structures, with σ-layers
   only near the surface; porous media (Darcy–Forchheimer fvModel).

## 9. References

- Longuet-Higgins, M.S., Stewart, R.W. (1962). Radiation stress and mass
  transport in gravity waves, with application to 'surf beats'. *J. Fluid
  Mech.* 13, 481–504.
- Ma, G., Shi, F., Kirby, J.T. (2012). Shock-capturing non-hydrostatic model
  for fully dispersive surface wave processes. *Ocean Modelling* 43–44, 22–35.
- Ma, G., Kirby, J.T., Hsu, T.-J., Shi, F. (2015). A two-layer granular
  landslide model for tsunami wave generation: Theory and computation.
  *Ocean Modelling* 93, 40–55. doi:10.1016/j.ocemod.2015.07.012
- Grilli, S.T., Shelby, M., Kimmoun, O., Dupont, G., Nicolsky, D., Ma, G.,
  Kirby, J.T., Shi, F. (2017). Modeling coastal tsunami hazard from
  submarine mass failures: effect of slide rheology, experimental
  validation, and case studies off the US East Coast. *Natural Hazards*
  86, 353–391. doi:10.1007/s11069-016-2692-3
- Fritsch, F.N., Butland, J. (1984). A method for constructing local
  monotone piecewise cubic interpolants. *SIAM Journal on Scientific and
  Statistical Computing* 5, 300–304. doi:10.1137/0905021
- Stelling, G., Zijlema, M. (2003). An accurate and efficient finite-difference
  algorithm for non-hydrostatic free-surface flow with application to wave
  propagation. *IJNMF* 43, 1–23.
- Zijlema, M., Stelling, G.S. (2005). Further experiences with computing
  non-hydrostatic free-surface flows involving water waves. *IJNMF* 48,
  169–197.
- Battjes, J.A., Janssen, J.P.F.M. (1978). Energy loss and set-up due to
  breaking of random waves. *Proc. 16th Int. Conf. Coastal Eng.*, ASCE,
  569–587.
- Boers, M. (1996). *Simulation of a surf zone with a barred beach. Report
  1: wave heights and wave breaking.* Communications on Hydraulic and
  Geotechnical Engineering 96-5, Delft University of Technology.
- De Rouck, J., Troch, P., De Ronde, J., Frigaard, P., Van Gent, M.R.A.
  (2001). Wave run-up on sloping coastal structures: prototype versus scale
  model results. *Proc. Coastal Structures 2001*, London.
- Van Gent, M.R.A., Doorn, N. (2000). *Numerical model investigations on
  coastal structures with shallow foreshores: validation of numerical models
  based on physical model tests on the Petten sea-defence.* WL | Delft
  Hydraulics, Delft.
- Haller, M.C., Dalrymple, R.A., Svendsen, I.A. (2002). Experimental study
  of nearshore dynamics on a barred beach with rip channels. *J. Geophys.
  Res.* 107(C6), 3061.
- Zijlema, M., Stelling, G., Smit, P. (2011). SWASH: an operational public
  domain code for simulating wave fields and rapidly varied flows in coastal
  waters. *Coastal Engineering* 58, 992–1012.
- Rijnsdorp, D.P., Smit, P.B., Zijlema, M. (2014). Non-hydrostatic
  modelling of infragravity waves under laboratory conditions. *Coastal
  Engineering* 85, 30–42.
- Smit, P., Zijlema, M., Stelling, G. (2013). Depth-induced wave breaking in a
  non-hydrostatic, near-shore wave model. *Coastal Engineering* 76, 1–16.
- Svendsen, I.A., Putrevu, U. (1990). Nearshore circulation with 3-D
  profiles. *Proc. 22nd ICCE*, ASCE (ν_t of order 0.01 h√(gh) for the
  cross-shore circulation).
- Svendsen, I.A. (1984a). Wave heights and set-up in a surf zone. *Coastal
  Engineering* 8(4), 303–329. doi:10.1016/0378-3839(84)90028-0
- Svendsen, I.A. (1984b). Mass flux and undertow in a surf zone. *Coastal
  Engineering* 8(4), 347–365. doi:10.1016/0378-3839(84)90030-9
- Deigaard, R., Fredsøe, J. (1989). Shear stress distribution in
  dissipative water waves. *Coastal Engineering* 13(4), 357–378.
  doi:10.1016/0378-3839(89)90042-2
- Okayasu, A., Katayama, H. (1992). Distribution of undertow and
  long-wave component velocity due to random waves. *Proc. 23rd Int. Conf.
  Coastal Eng.*, ASCE, 883–893 (Fig. 2: the undertow of cases 1 and 2).
- Papoutsellis, C.E., Yates, M.L., Simon, B., Benoit, M. (2019). Modelling
  of depth-induced wave breaking in a fully nonlinear free-surface
  potential flow model. *Coastal Engineering* 154, 103579.
- Schäffer, H.A., Madsen, P.A., Deigaard, R. (1993). A Boussinesq model
  for waves breaking in shallow water. *Coastal Engineering* 20(3–4),
  185–202. doi:10.1016/0378-3839(93)90001-O
- Babenko, K.I. (1987). Some remarks on the theory of surface waves of
  finite amplitude. *Soviet Math. Dokl.* 35, 599–603.
- Clamond, D., Dutykh, D. (2013). Fast accurate computation of the fully
  nonlinear solitary surface gravity waves. *Computers & Fluids* 84, 35–38.
- Berkhoff, J.C.W., Booy, N., Radder, A.C. (1982). Verification of numerical
  wave propagation models for simple harmonic linear water waves. *Coastal
  Engineering* 6, 255–279.
- Synolakis, C.E. (1987). The runup of solitary waves. *JFM* 185, 523–545.
- Synolakis, C.E., Bernard, E.N., Titov, V.V., Kânoğlu, U., González, F.I.
  (2008). Validation and verification of tsunami numerical models. *Pure and
  Applied Geophysics* 165, 2197–2228.
- Ting, F.C.K., Kirby, J.T. (1994). Observation of undertow and turbulence in
  a laboratory surf zone. *Coastal Engineering* 24, 51–80.
- Thornton, E.B., Guza, R.T. (1982). Energy saturation and phase speeds
  measured on a natural beach. *J. Geophys. Res.* 87(C12), 9499–9508.
- Thacker, W.C. (1981). Some exact solutions to the nonlinear shallow-water
  wave equations. *JFM* 107, 499–508.
- Dalrymple, R.A., Kirby, J.T., Hwang, P.A. (1984). Wave diffraction due to
  areas of energy dissipation. *J. Waterway, Port, Coastal, Ocean Eng.*
  110(1), 67–79.
- Asano, T., Tsutsui, S., Sakai, T. (1988). Wave damping characteristics due
  to seaweed. *Proc. 35th Coastal Eng. Conf. in Japan*, 138–142.
- Sollitt, C.K., Cross, R.H. (1972). Wave transmission through permeable
  breakwaters. *Proc. 13th Int. Conf. Coastal Eng.*, 1827–1846.
- Madsen, O.S. (1974). Wave transmission through porous structures. *J.
  Waterways, Harbors, Coastal Eng. Div.* 100(3), 169–188.
- Van Gent, M.R.A. (1995). *Wave interaction with permeable coastal
  structures.* PhD thesis, Delft University of Technology.
- Dubi, A., Tørum, A. (1997). Wave energy dissipation in kelp vegetation.
  *Proc. 25th Int. Conf. Coastal Eng.*, 2626–2639.
- Løvås, S.M., Tørum, A. (2001). Effect of the kelp Laminaria hyperborea
  upon sand dune erosion and water particle velocities. *Coastal Eng.* 44,
  37–63.
- Hieu, P.D., Tanimoto, K. (2006). Verification of a VOF-based two-phase
  flow model for wave breaking and wave–structure interactions. *Ocean
  Eng.* 33, 1565–1588.
- Liu, P.L.-F., Lin, P., Chang, K.-A., Sakakiyama, T. (1999). Numerical
  modeling of wave interaction with porous structures. *J. Waterway, Port,
  Coastal, Ocean Eng.* 125(6), 322–330.
- Ma, G., Kirby, J.T., Su, S.-F., Figlus, J., Shi, F. (2013). Numerical study
  of turbulence and wave damping induced by vegetation canopies. *Coastal
  Eng.* 80, 68–78.
- Ma, G., Shi, F., Hsiao, S.-C., Wu, Y.-T. (2014). Non-hydrostatic modeling
  of wave interactions with porous structures. *Coastal Eng.* 91, 84–98.
- Shimizu, Y., Tsujimoto, T. (1994). Numerical analysis of turbulent
  open-channel flow over a vegetation layer using a k–ε turbulence model.
  *J. Hydrosci. Hydraul. Eng.* 11(2), 57–67.
- López, F., García, M.H. (2001). Mean flow and turbulence structure of
  open-channel flow through non-emergent vegetation. *J. Hydraul. Eng.*
  127(5), 392–402. doi:10.1061/(ASCE)0733-9429(2001)127:5(392)
- Lin, P., Liu, P.L.-F. (1998). A numerical study of breaking waves in the
  surf zone. *J. Fluid Mech.* 359, 239–264. doi:10.1017/S002211209700846X
- Nakayama, A., Kuwahara, F. (1999). A macroscopic turbulence model for
  flow in a porous medium. *J. Fluids Eng.* 121(2), 427–433.
  doi:10.1115/1.2822227
- Hsu, T.-J., Sakakiyama, T., Liu, P.L.-F. (2002). A numerical model for
  wave motions and turbulence flows in front of a composite breakwater.
  *Coastal Eng.* 46(1), 25–50. doi:10.1016/S0378-3839(02)00045-5
- Lara, J.L., del Jesus, M., Losada, I.J. (2012). Three-dimensional
  interaction of waves and porous coastal structures. Part II: Experimental
  validation. *Coastal Eng.* 64, 26–46. doi:10.1016/j.coastaleng.2012.01.009
- Higuera, P., Lara, J.L., Losada, I.J. (2014). Three-dimensional
  interaction of waves and porous coastal structures using OpenFOAM. Part
  II: Application. *Coastal Eng.* 83, 259–270.
  doi:10.1016/j.coastaleng.2013.09.002
- Benjamin, T.B. (1968). Gravity currents and related phenomena. *J. Fluid
  Mech.* 31, 209–248.
- Lesser, G.R., Roelvink, J.A., van Kester, J.A.T.M., Stelling, G.S. (2004).
  Development and validation of a three-dimensional morphological model.
  *Coastal Engineering* 51, 883–915. doi:10.1016/j.coastaleng.2004.07.014
- Lloyd, P.M., Stansby, P.K. (1997). Shallow-water flow around model conical
  islands of small side slope. II: Submerged. *J. Hydraul. Eng.* 123,
  1068–1077.
- Mase, H., Kirby, J.T. (1992). Hybrid frequency-domain KdV equation for
  random wave transformation. *Proc. 23rd Int. Conf. Coastal Eng.*, 474–487.
- Zhang, C., Tehranirad, B., Kirby, J.T., Derakhti, M., Nemati, F., Grilli,
  S., Ma, G., Shi, F. (2017). Tsunami benchmark results for the
  non-hydrostatic wave model NHWAVE, version 3.0. Research Report
  CACR-17-03, University of Delaware.
- Shi, F., Kirby, J.T., Harris, J.C., Geiman, J.D., Grilli, S.T. (2012). A
  high-order adaptive time-stepping TVD solver for Boussinesq modeling of
  breaking waves and coastal inundation. *Ocean Modelling* 43–44, 36–51.
- Chawla, A., Kirby, J.T. (2002). Monochromatic and random wave breaking at
  blocking points. *J. Geophys. Res.* 107 (C7), 3067.
- Nwogu, O.G., Demirbilek, Z. (2001). *BOUSS-2D: A Boussinesq wave model
  for coastal regions and harbors. Report 1, Theoretical background and
  user's manual.* ERDC/CHL TR-01-25, US Army Engineer Research and
  Development Center, Vicksburg (Figs. 15–18: the transects of N1 and B1).
- Demirbilek, Z., Panchang, V. (1998). *CGWAVE: A coastal surface water
  wave model of the mild slope equation.* Technical Report CHL-98-26, US
  Army Engineer Waterways Experiment Station, Vicksburg (Table 2: the
  parameters of N1 and B1).
- Vincent, C.L., Briggs, M.J. (1989). Refraction–diffraction of irregular
  waves over a mound. *J. Waterway, Port, Coastal, Ocean Eng.* 115 (2),
  269–284.
- Sharma, J.N., Dean, R.G. (1981). Second-order directional seas and
  associated wave forces. *Soc. Pet. Eng. J.* 21 (1), 129–140.
- Miles, M.D., Funke, E.R. (1989). A comparison of methods for synthesis of
  directional seas. *J. Offshore Mech. Arct. Eng.* 111 (1), 43–48.
- Bretherton, F.P., Garrett, C.J.R. (1968). Wavetrains in inhomogeneous
  moving media. *Proc. R. Soc. Lond. A* 302, 529–554.
- van Rijn, L.C. (1984). Sediment transport, part I: bed load transport;
  part II: suspended load transport. *J. Hydraul. Eng.* 110, 1431–1456,
  1613–1641. Sediment pick-up functions. *J. Hydraul. Eng.* 110, 1494–1502.
- van Rijn, L.C., Bisschop, R., van Rhee, C. (2019). Modified sediment
  pick-up function. *J. Hydraul. Eng.* 145(1), 06018017.
- Richardson, J.F., Zaki, W.N. (1954). Sedimentation and fluidisation:
  part I. *Trans. Inst. Chem. Eng.* 32, 35–53.
- Yoshii, T., Tanaka, S., Matsuyama, M. (2017). Tsunami deposits in a
  super-large wave flume. *Marine Geology* 391, 98–107.
- Yoshii, T., Tanaka, S., Matsuyama, M. (2018). Tsunami inundation,
  sediment transport, and deposition process of tsunami deposits on
  coastal lowland inferred from the Tsunami Sand Transport Laboratory
  Experiment (TSTLE). *Marine Geology* 400, 107–118.
- Malone, C.J., Kirby, J.T., Shi, F. Simulation of tsunami-induced
  sediment transport and coastal morphology change (presentation,
  University of Delaware; FUNWAVE-TVD on the cases of Yoshii et al.).
- van Rijn, L.C. (1986). Mathematical modeling of suspended sediment in
  nonuniform flows. *J. Hydraul. Eng.* 112, 433–455. Applications of sediment
  pick-up function. *J. Hydraul. Eng.* 112, 867–874.
- van Rijn, L.C., Nieuwjaar, M.W.C., van der Kaay, T., Nap, E., van Kampen,
  A. (1993). Transport of fine sands by currents and waves. *J. Waterw.
  Port Coast. Ocean Eng.* 119 (2), 123–143.
  doi:10.1061/(ASCE)0733-950X(1993)119:2(123)
- van Rijn, L.C. (1987). Mathematical modelling of morphological processes in
  the case of suspended sediment transport. Delft Hydraulics Communication
  382.
- Allen, D.N. de G., Southwell, R.V. (1955). Relaxation methods applied to
  determine the motion, in two dimensions, of a viscous fluid past a fixed
  cylinder. *Q. J. Mech. Appl. Math.* 8 (2), 129–145.
- Roberts, S., Nielsen, O., Gray, D., Sexton, J., Davies, G. (2015). *ANUGA
  User Manual*. Geoscience Australia; validation tests at
  github.com/anuga-community/anuga_core.
- Meyer-Peter, E., Müller, R. (1948). Formulas for bed-load transport.
  *Proc. 2nd IAHR Congress*, Stockholm, 39–64.
- Soulsby, R.L. (1997). *Dynamics of Marine Sands*. Thomas Telford.
- Soulsby, R.L., Clarke, S. (2005). Bed shear-stresses under combined
  waves and currents on smooth and rough beds. Report TR 137, HR
  Wallingford.
- Jensen, B.L., Sumer, B.M., Fredsøe, J. (1989). Turbulent oscillatory
  boundary layers at high Reynolds numbers. *J. Fluid Mech.* 206,
  265–297.
- van der A, D.A., Ribberink, J.S., van der Werf, J.J., O'Donoghue, T.,
  Buijsrogge, R.H., Kranenburg, W.M. (2013). Practical sand transport
  formula for non-breaking waves and currents. *Coastal Engineering* 76,
  26–42. doi:10.1016/j.coastaleng.2013.01.007
- van Rijn, L.C. (2007). Unified view of sediment transport by currents
  and waves. I: Initiation of motion, bed roughness, and bed-load
  transport. *J. Hydraul. Eng.* 133 (6), 649–667.
  doi:10.1061/(ASCE)0733-9429(2007)133:6(649)
- van Rijn, L.C. (2007). Unified view of sediment transport by currents
  and waves. II: Suspended transport. *J. Hydraul. Eng.* 133 (6), 668–689.
  doi:10.1061/(ASCE)0733-9429(2007)133:6(668)
- van Rijn, L.C. (n.d.). Simple general formulae for sand transport in
  rivers, estuaries and coastal waters. Note,
  www.leovanrijn-sediment.com (papers/Formulaesandtransport.pdf), read
  December 2026.
- van Rijn, L.C. (2023). Sand transport in tidal flow. Note: TSAND-model,
  December 2023, www.leovanrijn-sediment.com
  (papers/Tsandmodel2015.pdf), read December 2026.
- Chung, D.H., Grasmeijer, B.T., van Rijn, L.C. (2001). Wave-related
  suspended sand transport in the ripple regime. *Coastal Engineering
  2000*, ASCE, 2836–2839. doi:10.1061/40549(276)221
- Grass, A.J. (1981). Sediment transport by waves and currents. SERC London
  Centre for Marine Technology, Report FL29.
- The SWAN team (2024). *SWAN User Manual*, appendix D: spectrum files.
  Delft University of Technology.
- Zhou, Z., Yu, X., Hsu, T.-J., Shi, F., Geyer, W.R., Kirby, J.T. (2017). On
  nonhydrostatic coastal model simulations of shear instabilities in a
  stratified shear flow at high Reynolds number. *J. Geophys. Res. Oceans*
  122, 3081–3105.
- Su, C.H., Mirie, R.M. (1980). On head-on collisions between two solitary
  waves. *J. Fluid Mech.* 98, 509–525.
- Van Gent, M.R.A. (2001). Wave runup on dikes with shallow foreshores.
  *J. Waterway, Port, Coastal, Ocean Eng.* 127(5), 254–262.
- EurOtop (2018). *Manual on wave overtopping of sea defences and related
  structures.* Van der Meer, J.W., Allsop, N.W.H., Bruce, T., De Rouck, J.,
  Kortenhaus, A., Pullen, T., Schüttrumpf, H., Troch, P., Zanuttigh, B.
  www.overtopping-manual.com.
- Ritter, A. (1892). Die Fortpflanzung der Wasserwellen. *Zeitschrift des
  Vereines Deutscher Ingenieure* 36, 947–954.
- Stoker, J.J. (1957). *Water Waves.* Interscience, New York.
- Stelling, G.S., Duinmeijer, S.P.A. (2003). A staggered conservative scheme
  for every Froude number in rapidly varied shallow water flows. *IJNMF* 43,
  1329–1354.
- Fenton, J.D. (1988). The numerical solution of steady water wave problems.
  *Computers & Geosciences* 14, 357–368.
- Visser, P.J. (1991). Laboratory measurements of uniform longshore currents.
  *Coastal Engineering* 15, 563–593.
- Beji, S., Battjes, J.A. (1993). Experimental investigation of wave
  propagation over a bar. *Coastal Engineering* 19, 151–162.
- Luth, H.R., Klopman, G., Kitou, N. (1994). Kinematics of waves breaking
  partially on an offshore bar. Delft Hydraulics report H1573.
- Hammack, J.L. (1973). A note on tsunamis: their generation and propagation
  in an ocean of uniform depth. *JFM* 60, 769–799.
- Grilli, S.T., Watts, P. (2005). Tsunami generation by submarine mass failure.
  I: Modeling, experimental validation, and sensitivity analyses. *J. Waterway,
  Port, Coastal, Ocean Eng.* 131, 283–297.
- Enet, F., Grilli, S.T. (2007). Experimental study of tsunami generation by
  three-dimensional rigid underwater landslides. *J. Waterway, Port, Coastal,
  Ocean Eng.* 133, 442–454.
- Hansen, J.B., Svendsen, I.A. (1979). Regular waves in shoaling water:
  experimental data. Series Paper 21, ISVA, Technical University of
  Denmark.
- Jacobsen, N.G., Fuhrman, D.R., Fredsøe, J. (2012). A wave generation toolbox
  for the open-source CFD library: OpenFoam. *IJNMF* 70, 1073–1088.
- Larsen, B.E., Fuhrman, D.R. (2018). On the over-production of turbulence
  beneath surface waves in Reynolds-averaged Navier–Stokes models. *JFM* 853,
  419–460.
- Kennedy, A.B., Chen, Q., Kirby, J.T., Dalrymple, R.A. (2000). Boussinesq
  modeling of wave transformation, breaking, and runup. I: 1D. *J. Waterway,
  Port, Coastal, Ocean Eng.* 126, 39–47.
- Barthelemy, X., Banner, M.L., Peirson, W.L., Fedele, F., Allis, M., Dias,
  F. (2018). On a unified breaking onset threshold for gravity waves in deep
  and intermediate depth water. *JFM* 841, 463–488.
- Kraus, N.C., Larson, M. (1991). NMLONG: Numerical model for simulating the
  longshore current. Report 1: Model development and tests. Technical Report
  DRP-91-1, US Army Engineer Waterways Experiment Station.
- Chen, Q., Kirby, J.T., Dalrymple, R.A., Shi, F., Thornton, E.B. (2003).
  Boussinesq modeling of longshore currents. *JGR* 108(C11), 3362.
- Wilcox, D.C. (2006). *Turbulence Modeling for CFD*, 3rd ed. DCW
  Industries.
- Schäffer, H.A., Klopman, G. (2000). Review of multidirectional active wave
  absorption methods. *J. Waterway, Port, Coastal, Ocean Eng.* 126, 88–97.
- Higuera, P., Lara, J.L., Losada, I.J. (2013). Realistic wave generation
  and active wave absorption for Navier–Stokes models: application to
  OpenFOAM. *Coastal Engineering* 71, 102–118.
- Hasselmann, K. (1962). On the non-linear energy transfer in a
  gravity-wave spectrum. Part 1: general theory. *J. Fluid Mech.* 12,
  481–500.
- Hasselmann, K. et al. (1973). Measurements of wind-wave growth and swell
  decay during the Joint North Sea Wave Project (JONSWAP). *Ergänzungsheft
  zur Deutschen Hydrographischen Zeitschrift*, Reihe A, 8(12).
- Zelt, J.A., Skjelbreia, J.E. (1992). Estimating incident and reflected wave
  fields using an arbitrary number of wave gauges. *Proc. 23rd ICCE*,
  777–789.
- MacCamy, R.C., Fuchs, R.A. (1954). Wave forces on piles: a diffraction
  theory. Technical Memorandum 69, Beach Erosion Board, US Army Corps of
  Engineers.
- Briggs, M.J., Synolakis, C.E., Harkins, G.S., Green, D.R. (1995). Laboratory
  experiments of tsunami runup on a circular island. *Pure and Applied
  Geophysics* 144, 569–593.
- Yeh, H., Liu, P.L.-F., Synolakis, C.E. (eds.) (1996). *Long-Wave Runup
  Models.* World Scientific, Singapore (benchmark problem 3: runup of
  solitary waves on a vertical wall, the Revere Beach model).
- Kânoğlu, U., Synolakis, C.E. (1998). Long wave runup on piecewise linear
  topographies. *JFM* 374, 1–28.
- Tehranirad, B., Kirby, J.T., Ma, G., Shi, F. (2012). Tsunami benchmark
  results for non-hydrostatic wave model NHWAVE (version 1.1). Research
  Report CACR-12-03, Center for Applied Coastal Research, University of
  Delaware.
- Matsuyama, M., Tanaka, H. (2001). An experimental study of the highest
  run-up height in the 1993 Hokkaido Nansei-Oki earthquake tsunami. *Proc.
  International Tsunami Symposium 2001*, Seattle, 879–889.
- Liu, P.L.-F., Yeh, H., Synolakis, C. (eds.) (2008). *Advanced Numerical
  Models for Simulating Tsunami Waves and Runup.* Advances in Coastal and
  Ocean Engineering 10, World Scientific, Singapore (benchmark problem 2:
  tsunami run-up onto a complex three-dimensional beach, Monai valley).
- Derakhti, M., Kirby, J.T., Shi, F., Ma, G. (2016a). NHWAVE: Consistent
  boundary conditions and turbulence modeling. *Ocean Modelling* 106,
  121–130. doi:10.1016/j.ocemod.2016.09.002
- Derakhti, M., Kirby, J.T., Shi, F., Ma, G. (2016b). Wave breaking in the
  surf zone and deep-water in a non-hydrostatic RANS model. Part 2:
  Turbulence and mean circulation. *Ocean Modelling* 107, 139–150.
  doi:10.1016/j.ocemod.2016.09.011
- Feddersen, F., Trowbridge, J.H. (2005). The effect of wave breaking on
  surf-zone turbulence and alongshore currents: A modeling study.
  *J. Phys. Oceanogr.* 35, 2187–2203. doi:10.1175/JPO2800.1

## License

GPL-3.0-or-later, as OpenFOAM.
