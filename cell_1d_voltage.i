# cell_1d_voltage.i
# Phase 4: cell_1d.i (diffusion benchmark) plus electrolyte potential and cell voltage.
# Cathode at x = 0, anode at x = L. Constant current, no convection.
#
# Run:  ./chazaviel-opt -i cell_1d_voltage.i
#       python analyze_voltage.py --csv cell_1d_voltage_out.csv
#
# MODEL (ideal binary z:z electrolyte, constant D and t+):
#   kappa(c) = sigma0 * c,   sigma0 = z^2 F^2 D / (2 t+ t- R T)
#   Current density in the electrolyte, measured with Cu (cation-reversible) electrodes:
#       i = -kappa grad(phi) + beta kappa grad(ln c),   beta = 2 t- R T / (z F)
#   Define phi_t = phi - beta ln c. Then i = -kappa grad(phi_t), and
#   current conservation (div i = 0) becomes  div(kappa grad phi_t) = 0.
#   Cell voltage = ohmic part + concentration part:
#       V_ohm  = phi_t(L) - phi_t(0)          (= integral of J / kappa dx)
#       V_conc = beta ln( c(L) / c(0) )
#       V_cell = V_ohm + V_conc
#   No electrode kinetics (Butler-Volmer) yet, so V is the electrolyte-only voltage.
#   kappa and ln c use c_eff = c_floor + 0.5*((c - c_floor) + sqrt((c - c_floor)^2 + c_floor^2)),
#   a smooth function that equals c for c >> c_floor and tends to c_floor as c -> 0
#   or below (c goes negative after Sand's time), so everything stays finite.
#   The voltage rise near tau is therefore capped; the peak HEIGHT depends on
#   c_floor and the mesh near the cathode and is not meaningful. Nothing after
#   Sand's time (space charge, dendrites) is modelled.

# ---------------- User parameters ----------------
L   = 0.01        # inter-electrode gap [m]
Hc  = 0.02        # cathode height [m]
Wc  = 0.02        # cathode width/depth [m]
Ha  = 0.02        # anode height [m]
Wa  = 0.02        # anode width/depth [m]
I   = 0.02        # total applied current [A]

c0  = 500         # bulk CuSO4 concentration [mol/m^3]
D   = 5e-10       # salt diffusivity [m^2/s]        (placeholder: calibrate)
tp  = 0.36        # cation transference number t+   (placeholder: calibrate)
z   = 2           # cation charge number (Cu2+)
F   = 96485.33    # Faraday constant [C/mol]
R   = 8.314462618 # gas constant [J/(mol K)]
Temp = 298.15     # temperature [K]

c_floor = 5.0     # floor for kappa and ln c [mol/m^3] (1% of c0); only affects the last ~2% before tau

nx   = 300        # number of elements
bias = 1.01       # element growth ratio away from the cathode (>1 = finer at x=0)
nsteps_per_tau = 2000   # time resolution: dt = tau / nsteps_per_tau
t_end_factor   = 1.1    # run to this multiple of tau

# ---------------- Derived quantities ----------------
tm     = ${fparse 1 - tp}                 # anion transference number t-
J_c    = ${fparse I / (Hc * Wc)}          # cathode current density [A/m^2]
J_a    = ${fparse I / (Ha * Wa)}          # anode current density [A/m^2]
# Sand's time: tau = pi * D * (z c0 F / (2 J t-))^2
tau    = ${fparse 3.141592653589793 * D * (z * c0 * F / (2 * J_c * tm))^2}
n_steps = ${fparse floor(t_end_factor * nsteps_per_tau + 0.5)}
dt     = ${fparse tau / nsteps_per_tau}
sigma0 = ${fparse z^2 * F^2 * D / (2 * tp * tm * R * Temp)}   # kappa = sigma0 * c [S/m]
beta   = ${fparse 2 * tm * R * Temp / (z * F)}                # concentration-voltage scale [V]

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

# ---------------- Variables ----------------
[Variables]
  [c]
    initial_condition = ${c0}
  []
  # phi_t = phi - beta ln c  (potential with the concentration term removed)
  [phi_t]
  []
[]

# Start phi_t from the uniform-concentration solution kappa0 * dphi_t/dx = J,
# so the t = 0 row of the output already has the correct voltage.
[ICs]
  [phi_t_ic]
    type = FunctionIC
    variable = phi_t
    function = '${fparse J_a / (sigma0 * c0)} * x'
  []
[]

# ---------------- Kernels ----------------
[Kernels]
  [time]
    type = TimeDerivative
    variable = c
  []
  [diffusion]
    type = MatDiffusion
    variable = c
    diffusivity = D
  []
  # div( kappa(c) grad phi_t ) = 0
  [potential]
    type = ADMatDiffusion
    variable = phi_t
    diffusivity = kappa
  []
[]

[Materials]
  [props]
    type = GenericConstantMaterial
    prop_names = 'D'
    prop_values = '${D}'
  []
  # kappa = sigma0 * c_eff, with c_eff = eps + ((c - eps) + sqrt((c - eps)^2 + eps^2)) / 2
  [conductivity]
    type = ADParsedMaterial
    property_name = kappa
    coupled_variables = 'c'
    expression = 'sigma0 * (eps + 0.5 * ((c - eps) + sqrt((c - eps)^2 + eps^2)))'
    constant_names = 'sigma0 eps'
    constant_expressions = '${sigma0} ${c_floor}'
  []
[]

# ---------------- Boundary conditions ----------------
# Salt flux: NeumannBC applies value = D dc/dn with n the OUTWARD normal.
#   D dc/dx = t- J / (z F) at both electrodes.
# Potential: ground phi_t at the cathode; at the anode, kappa dphi_t/dx = J
# (current flows in -x, so i = -kappa dphi_t/dx = -J).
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
  [phi_ground]
    type = DirichletBC
    variable = phi_t
    boundary = left
    value = 0
  []
  [phi_current]
    type = NeumannBC
    variable = phi_t
    boundary = right
    value = ${J_a}
  []
[]

# ---------------- Postprocessors ----------------
[Postprocessors]
  [c_cathode]
    type = SideAverageValue
    execute_on = 'initial timestep_end'
    variable = c
    boundary = left
  []
  [c_anode]
    type = SideAverageValue
    execute_on = 'initial timestep_end'
    variable = c
    boundary = right
  []
  [total_c]
    type = ElementIntegralVariablePostprocessor
    execute_on = 'initial timestep_end'
    variable = c
  []
  [c_cathode_analytic]
    type = ParsedPostprocessor
    execute_on = 'initial timestep_end'
    expression = 'c0 - 2 * tm * Jc / (z * F) * sqrt(t / (pi * D))'
    constant_names = 'c0 tm Jc z F D pi'
    constant_expressions = '${c0} ${tm} ${J_c} ${z} ${F} ${D} 3.141592653589793'
    use_t = true
  []
  # Ohmic part: phi_t(L) - phi_t(0), with phi_t(0) = 0
  [V_ohm]
    type = SideAverageValue
    execute_on = 'initial timestep_end'
    variable = phi_t
    boundary = right
  []
  # Concentration part: beta * ln(c_eff(anode) / c_eff(cathode)), using the floor above
  [V_conc]
    type = ParsedPostprocessor
    execute_on = 'initial timestep_end'
    expression = 'beta * log( (eps + 0.5 * ((c_anode - eps) + sqrt((c_anode - eps)^2 + eps^2))) / (eps + 0.5 * ((c_cathode - eps) + sqrt((c_cathode - eps)^2 + eps^2))) )'
    pp_names = 'c_anode c_cathode'
    constant_names = 'beta eps'
    constant_expressions = '${beta} ${c_floor}'
  []
  [V_cell]
    type = ParsedPostprocessor
    execute_on = 'initial timestep_end'
    expression = 'V_ohm + V_conc'
    pp_names = 'V_ohm V_conc'
  []
[]

# Full Jacobian so the potential equation sees its dependence on c.
[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

# ---------------- Executioner ----------------
[Executioner]
  type = Transient
  scheme = bdf2
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  # The potential equation has entries ~1e6 (kappa/h at the cathode) while the
  # concentration equation has entries ~1e-4. Scaling each equation by its own
  # Jacobian diagonal puts both near 1 so the residual can reach the tolerance.
  automatic_scaling = true
  nl_abs_tol = 1e-8
  dt = ${dt}
  num_steps = ${n_steps}   # fixed step count avoids a tiny leftover final step
[]

[Outputs]
  csv = true        # writes cell_1d_voltage_out.csv
  exodus = true
[]
