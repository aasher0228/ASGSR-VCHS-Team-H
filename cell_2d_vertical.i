# cell_2d_vertical.i
# Phase 5: 2D finite-volume cell with buoyancy-driven convection.
# VERTICAL electrodes: the gap is along x (cathode at x = 0, anode at x = L),
# the electrodes are Hc tall in y, and gravity points along -y.
# Depleted (lighter) fluid at the cathode rises; enriched (heavier) fluid at the
# anode sinks, so a recirculating flow develops.
#
# Model: incompressible Navier-Stokes with Boussinesq buoyancy
#   rho0 Du/Dt = -grad p + mu laplacian(u) + (rho(c) - rho0) g,   rho(c) - rho0 = drho_dc (c - c0)
#   dc/dt + div(u c) = div(D grad c)
# Salt flux at the electrodes is the same as in the 1D files:
#   cathode: -t- J_c / (zF) (salt leaves), anode: +t- J_a / (zF).
# 2D assumes the electrodes face each other over the same in-plane height Hc;
# the depth Wc/Wa and the anode height Ha only enter through the current densities.
#
# Run (always check first):  ./chazaviel-opt -i cell_2d_vertical.i --check-input
#   g_scale = 0     -> no flow; must reproduce the 1D diffusion result (verification)
#   g_scale = 1e-3, 1e-2, 1e-1, 1 -> increasing gravity (override: g_scale=0.01)
# At full gravity the problem is very stiff (see notes in the chat): refine the
# mesh and reduce the time step before trusting numbers.

# ---------------- User parameters ----------------
L   = 0.01        # inter-electrode gap [m]
Hc  = 0.01        # cathode height [m] (in-plane extent, sets the domain size) (PLACEHOLDER: Hc*Wc = 0.5 cm^2)
Wc  = 0.005       # cathode width/depth [m]
Ha  = 0.01        # anode height [m] (only through J_a)
Wa  = 0.005       # anode width/depth [m]
I   = 0.005       # total applied current [A] (5 mA -> J = 100 A/m^2)

c0  = 250         # bulk CuSO4 concentration [mol/m^3] (0.25 M, planned cell)
tp  = 0.36        # cation transference number t+ (old model, properties.py); 0 = excess supporting electrolyte
anode_frac = 1    # 1 = anode on the opposite wall as before; 0 = no anode flux (counter electrode outside the cell, e.g. Bard 1961)
z   = 2           # cation charge number (Cu2+)
F   = 96485.33    # Faraday constant [C/mol]

# Salt diffusivity. The old model uses a concentration-dependent D(c); in this finite-volume
# file D is a single effective value. Sand's time scales linearly with D, and the variable-D
# result is 1.158 times the constant-D(c0) result for every current (checked with a 1D solver),
# so D = 1.158 * D(c0) reproduces the poster's diffusion-only Sand's times
# (269 / 67 / 17 s at 5 / 10 / 20 mA). It is an approximation for the convection part.
D250    = 5.2e-10   # D(c0) from the old table [m^2/s]
D_ratio = 1.158     # effective-D factor, see above
D       = ${fparse D250 * D_ratio}

# Old model (properties.py): rho = 997 + 0.156 c ;  mu = mu_water (1 + 0.53 cM + 0.30 cM^2)
rho0   = 1036     # density at c0 [kg/m^3]
mu     = 1.025e-3 # viscosity at c0 [Pa s] (constant here; the old model lets it vary with c)
drho_dc = 0.156   # d(rho)/dc [kg/m^3 per mol/m^3]

g_scale = 0       # gravity as a fraction of 9.81 m/s^2 (0 = microgravity limit)
g       = ${fparse 9.81 * g_scale}

c_interp = vanleer   # advection scheme for the salt: vanleer (less numerical diffusion) or upwind

nx   = 40         # cells across the gap
ny   = 40         # cells along the electrode
bias = 1.08       # cell growth ratio away from the cathode in x (must be > 1)
nsteps_per_tau = 1000   # reference time resolution: dt = tau / nsteps_per_tau
t_end_factor   = 1.2    # run to this multiple of the diffusion-only tau
                        # (with convection Sand's time is later or absent: increase this)

# ---------------- Derived quantities ----------------
tm    = ${fparse 1 - tp}
J_c   = ${fparse I / (Hc * Wc)}
J_a   = ${fparse I / (Ha * Wa)}
tau   = ${fparse 3.141592653589793 * D * (z * c0 * F / (2 * J_c * tm))^2}   # diffusion-only Sand's time
t_end = ${fparse t_end_factor * tau}
dt    = ${fparse tau / nsteps_per_tau}
h0    = ${fparse L * (bias - 1) / (bias^nx - 1)}   # width of the first cell at the cathode

# ---------------- Mesh ----------------
[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 2
    nx = ${nx}
    ny = ${ny}
    xmin = 0
    xmax = ${L}
    ymin = 0
    ymax = ${Hc}
    bias_x = ${bias}
  []
  # Label the column of cells touching the cathode, to report the lowest
  # concentration next to it (cell-centre value, not the wall value).
  [strip]
    type = SubdomainBoundingBoxGenerator
    input = gen
    block_id = 1
    block_name = cathode_strip
    bottom_left = '0 0 0'
    top_right = '${fparse 1.01 * h0} ${Hc} 0'
  []
[]

# Boundaries: left = cathode, right = anode, top and bottom = insulating walls.

[GlobalParams]
  rhie_chow_user_object = 'rc'
  velocity_interp_method = 'rc'
  advected_interp_method = 'upwind'
[]

[UserObjects]
  [rc]
    type = INSFVRhieChowInterpolator
    u = vel_x
    v = vel_y
    pressure = pressure
  []
[]

# ---------------- Variables ----------------
[Variables]
  [vel_x]
    type = INSFVVelocityVariable
    initial_condition = 1e-6
  []
  [vel_y]
    type = INSFVVelocityVariable
    initial_condition = 1e-6
  []
  [pressure]
    type = INSFVPressureVariable
    initial_condition = 0
  []
  [c]
    type = INSFVScalarFieldVariable
    initial_condition = ${c0}
  []
  [lambda]
    family = SCALAR
    order = FIRST
  []
[]

# ---------------- Material properties (functors) ----------------
[FunctorMaterials]
  [constants]
    type = ADGenericFunctorMaterial
    prop_names = 'rho mu D rho_ref'
    prop_values = '${rho0} ${mu} ${D} ${fparse drho_dc * c0}'
  []
[]

# ---------------- Finite-volume kernels ----------------
[FVKernels]
  # Continuity
  [mass]
    type = INSFVMassAdvection
    variable = pressure
    rho = rho
  []
  # Closed box: pin the pressure level (average pressure = 0)
  [mean_zero_pressure]
    type = FVIntegralValueConstraint
    variable = pressure
    lambda = lambda
    phi0 = 0
  []

  # x momentum
  [u_time]
    type = INSFVMomentumTimeDerivative
    variable = vel_x
    rho = rho
    momentum_component = 'x'
  []
  [u_advection]
    type = INSFVMomentumAdvection
    variable = vel_x
    rho = rho
    momentum_component = 'x'
  []
  [u_viscosity]
    type = INSFVMomentumDiffusion
    variable = vel_x
    mu = mu
    momentum_component = 'x'
  []
  [u_pressure]
    type = INSFVMomentumPressure
    variable = vel_x
    momentum_component = 'x'
    pressure = pressure
  []

  # y momentum
  [v_time]
    type = INSFVMomentumTimeDerivative
    variable = vel_y
    rho = rho
    momentum_component = 'y'
  []
  [v_advection]
    type = INSFVMomentumAdvection
    variable = vel_y
    rho = rho
    momentum_component = 'y'
  []
  [v_viscosity]
    type = INSFVMomentumDiffusion
    variable = vel_y
    mu = mu
    momentum_component = 'y'
  []
  [v_pressure]
    type = INSFVMomentumPressure
    variable = vel_y
    momentum_component = 'y'
    pressure = pressure
  []
  # Boussinesq buoyancy (rho - rho0) g = drho_dc (c - c0) g, with g pointing along -y,
  # written as two body forces so that no parsed material is needed:
  #   (-drho_dc g) * c   +   (+g) * (drho_dc c0)   =   -drho_dc g (c - c0)
  [v_buoyancy]
    type = INSFVMomentumGravity
    variable = vel_y
    momentum_component = 'y'
    gravity = '0 ${fparse -drho_dc * g} 0'
    rho = c
  []
  [v_buoyancy_reference]
    type = INSFVMomentumGravity
    variable = vel_y
    momentum_component = 'y'
    gravity = '0 ${g} 0'
    rho = rho_ref
  []

  # Salt transport: dc/dt + div(u c) = div(D grad c)
  [c_time]
    type = FVTimeKernel
    variable = c
  []
  [c_advection]
    type = INSFVScalarFieldAdvection
    variable = c
    advected_interp_method = ${c_interp}   # vanleer: less numerical diffusion; upwind: first order, more robust
  []
  [c_diffusion]
    type = FVDiffusion
    variable = c
    coeff = D
  []
[]

# ---------------- Boundary conditions ----------------
[FVBCs]
  [noslip_x]
    type = INSFVNoSlipWallBC
    variable = vel_x
    boundary = 'left right top bottom'
    function = 0
  []
  [noslip_y]
    type = INSFVNoSlipWallBC
    variable = vel_y
    boundary = 'left right top bottom'
    function = 0
  []
  # Salt flux INTO the domain (positive = into the fluid), same values as the 1D files.
  # Walls with no BC listed are zero-flux.
  [cathode_flux]
    type = FVNeumannBC
    variable = c
    boundary = left
    value = ${fparse -tm * J_c / (z * F)}
  []
  [anode_flux]
    type = FVNeumannBC
    variable = c
    boundary = right
    value = ${fparse anode_frac * tm * J_a / (z * F)}
  []
[]

# ---------------- Postprocessors ----------------
[Postprocessors]
  # Cathode concentration averaged over the electrode (wall value, extrapolated)
  [c_cathode_avg]
    type = SideAverageValue
    variable = c
    boundary = left
    execute_on = 'initial timestep_end'
  []
  [c_anode_avg]
    type = SideAverageValue
    variable = c
    boundary = right
    execute_on = 'initial timestep_end'
  []
  # Lowest concentration in the first cell column next to the cathode: marks the
  # most depleted spot along the electrode (cell-centre value).
  [c_first_column_min]
    type = ElementExtremeValue
    variable = c
    block = cathode_strip
    value_type = min
    execute_on = 'initial timestep_end'
  []
  # Total salt in the domain: constant if J_c == J_a
  [total_c]
    type = ElementIntegralVariablePostprocessor
    variable = c
    execute_on = 'initial timestep_end'
  []
  # Diffusion-only analytic cathode concentration (semi-infinite)
  [c_cathode_analytic]
    type = ParsedPostprocessor
    expression = 'c0 - 2 * tm * Jc / (z * F) * sqrt(t / (pi * D))'
    constant_names = 'c0 tm Jc z F D pi'
    constant_expressions = '${c0} ${tm} ${J_c} ${z} ${F} ${D} 3.141592653589793'
    use_t = true
    execute_on = 'initial timestep_end'
  []
  # Flow speeds (m/s)
  [vel_x_max]
    type = ElementExtremeValue
    variable = vel_x
    value_type = max
    execute_on = 'initial timestep_end'
  []
  [vel_x_min]
    type = ElementExtremeValue
    variable = vel_x
    value_type = min
    execute_on = 'initial timestep_end'
  []
  [vel_y_max]
    type = ElementExtremeValue
    variable = vel_y
    value_type = max
    execute_on = 'initial timestep_end'
  []
  [vel_y_min]
    type = ElementExtremeValue
    variable = vel_y
    value_type = min
    execute_on = 'initial timestep_end'
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

# ---------------- Executioner ----------------
[Executioner]
  type = Transient
  solve_type = NEWTON
  petsc_options_iname = '-pc_type -pc_factor_shift_type'
  petsc_options_value = 'lu NONZERO'
  automatic_scaling = true
  nl_rel_tol = 1e-8
  nl_abs_tol = 1e-8
  nl_max_its = 25
  # End half a step early so the final step is shortened to land exactly on end_time;
  # ending exactly on a multiple of dt can leave a ~1e-10 s sliver step that cannot converge.
  end_time = ${fparse t_end - 0.5 * dt}
  dtmax = ${dt}
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = ${dt}
    optimal_iterations = 6
    growth_factor = 2
    cutback_factor = 0.5
  []
[]

[Outputs]
  csv = true        # writes cell_2d_vertical_out.csv
  exodus = true
[]
