# cell_1d_cuso4.i
# 1D Sand's-time simulation of the planned copper cell (0.25 M CuSO4), using the old
# model's property data (properties.py): concentration-dependent salt diffusivity D(c)
# and t+ = 0.36. Reproduces the orbit row of the poster's Table 1:
#     5 mA -> 269 s,   10 mA -> 67 s,   20 mA -> 17 s.
# Cathode at x = 0, anode at x = L. Constant current, no convection (orbit / stable ground).
#
# Run one current:   ./chazaviel-opt -i cell_1d_cuso4.i I=0.005
# Run all three and print the table for the poster:   python run_poster_table.py
#
# D(c) is the old table, interpolated linearly in sqrt(c) exactly as properties.py does,
# written as a sum of hinge functions (an exact piecewise-linear interpolation).
# It uses a smooth positive sqrt(c) (eps) so that c slightly below zero after Sand's time
# does not break the square root. Nothing after Sand's time is physical.

# ---------------- User parameters ----------------
L   = 0.01        # inter-electrode gap [m]       (PLACEHOLDER: the poster does not give it)
Hc  = 0.01        # cathode height [m]            (PLACEHOLDER: Hc*Wc = 0.5 cm^2 from 5 mA <-> 100 A/m^2)
Wc  = 0.005       # cathode width [m]
Ha  = 0.01        # anode height [m]
Wa  = 0.005       # anode width [m]
I   = 0.005       # total applied current [A]     (5 mA -> J = 100 A/m^2)

c0  = 250         # bulk CuSO4 concentration [mol/m^3] (0.25 M)
tp  = 0.36        # cation transference number t+ (properties.py)
z   = 2           # cation charge number (Cu2+)
F   = 96485.332   # Faraday constant [C/mol]
D_scale = 1.0     # multiplies the whole D(c) curve (for sensitivity / calibration)
eps = 0.5         # smoothing of sqrt(c) near zero [mol/m^3]

# Reference Sand's time, only used to set the time step and run length:
D250     = 5.2e-10   # D at c0 from the table [m^2/s]
D_ratio  = 1.158     # variable-D Sand's time / constant-D Sand's time (same for all J)

nx   = 300        # number of elements
bias = 1.01       # element growth ratio away from the cathode (>1 = finer at x=0)
nsteps_per_tau = 2000   # dt = tau_ref / nsteps_per_tau
t_end_factor   = 1.3    # run to this multiple of tau_ref

# ---------------- Derived quantities ----------------
tm     = ${fparse 1 - tp}
J_c    = ${fparse I / (Hc * Wc)}          # cathode current density [A/m^2]
J_a    = ${fparse I / (Ha * Wa)}          # anode current density [A/m^2]
tau_ref = ${fparse D_ratio * 3.141592653589793 * D250 * (z * c0 * F / (2 * J_c * tm))^2}
n_steps = ${fparse floor(t_end_factor * nsteps_per_tau + 0.5)}
dt      = ${fparse tau_ref / nsteps_per_tau}

# ---------------- Mesh ----------------
[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 1
    nx = ${nx}
    xmin = 0
    xmax = ${L}
    bias_x = ${bias}
  []
[]

[Variables]
  [c]
    initial_condition = ${c0}
  []
[]

[Kernels]
  [time]
    type = TimeDerivative
    variable = c
  []
  [diffusion]
    type = ADMatDiffusion
    variable = c
    diffusivity = D
  []
[]

[Materials]
  # D(c): old model's CuSO4 table, linear in sqrt(c) (exact piecewise-linear interpolation)
  [salt_diffusivity]
    type = ADParsedMaterial
    property_name = D
    coupled_variables = 'c'
    expression = 'D_scale * (8.550000e-10 + -4.901530e-11 * sqrt(0.5 * (c + sqrt(c^2 + eps^2))) + 2.854861e-11 * if(sqrt(0.5 * (c + sqrt(c^2 + eps^2))) > 3.162278, sqrt(0.5 * (c + sqrt(c^2 + eps^2))) - 3.162278, 0) + 6.809837e-12 * if(sqrt(0.5 * (c + sqrt(c^2 + eps^2))) > 7.071068, sqrt(0.5 * (c + sqrt(c^2 + eps^2))) - 7.071068, 0) + 3.332299e-12 * if(sqrt(0.5 * (c + sqrt(c^2 + eps^2))) > 10.000000, sqrt(0.5 * (c + sqrt(c^2 + eps^2))) - 10.000000, 0) + 2.690142e-12 * if(sqrt(0.5 * (c + sqrt(c^2 + eps^2))) > 15.811388, sqrt(0.5 * (c + sqrt(c^2 + eps^2))) - 15.811388, 0) + 2.236068e-12 * if(sqrt(0.5 * (c + sqrt(c^2 + eps^2))) > 22.360680, sqrt(0.5 * (c + sqrt(c^2 + eps^2))) - 22.360680, 0) + -1.505589e-12 * if(sqrt(0.5 * (c + sqrt(c^2 + eps^2))) > 31.622777, sqrt(0.5 * (c + sqrt(c^2 + eps^2))) - 31.622777, 0))'
    constant_names = 'D_scale eps'
    constant_expressions = '${D_scale} ${eps}'
  []
[]

# Salt flux (independent of D): NeumannBC applies D dc/dn with n outward.
# Cathode (left): -t- J_c/(zF) (salt leaves); anode (right): +t- J_a/(zF).
[BCs]
  [cathode]
    type = NeumannBC
    variable = c
    boundary = left
    value = ${fparse -tm * J_c / (z * F)}
  []
  [anode]
    type = NeumannBC
    variable = c
    boundary = right
    value = ${fparse tm * J_a / (z * F)}
  []
[]

[Postprocessors]
  [c_cathode]
    type = SideAverageValue
    variable = c
    boundary = left
    execute_on = 'initial timestep_end'
  []
  [c_anode]
    type = SideAverageValue
    variable = c
    boundary = right
    execute_on = 'initial timestep_end'
  []
  [total_c]
    type = ElementIntegralVariablePostprocessor
    variable = c
    execute_on = 'initial timestep_end'
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  scheme = bdf2
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  automatic_scaling = true
  nl_abs_tol = 1e-10
  dt = ${dt}
  num_steps = ${n_steps}   # fixed step count avoids a tiny leftover final step
[]

[Outputs]
  csv = true        # writes cell_1d_cuso4_out.csv (time, c_cathode, ...)
  exodus = true
[]
