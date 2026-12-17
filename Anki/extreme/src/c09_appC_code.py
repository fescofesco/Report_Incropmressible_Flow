from _common import card, code

CC = "AppC-MATLAB-Source-Code"


def listing(fname, page, what, s=None, e=None):
    """Card that asks to reproduce a (part of a) listing, code on the back."""
    return card(CC, "Appendix C, p. %s" % page, r"""
Reproduce the MATLAB source of %s.""" % what, code(fname, s, e))


def snip(fname, page, front, prose, s, e):
    """Card about a few specific lines: prose explanation plus the lines themselves."""
    return card(CC, "Appendix C, p. %s" % page, front, prose + code(fname, s, e))


CARDS = [
    # ------------------------------------------------------------------ C.1
    listing("constants.m", 49, "<code>constants.m</code> (all physical and numerical parameters)"),
    snip("constants.m", 49, r"""
In <code>constants.m</code>, which convergence tolerances and relaxation factor are set?""", r"""
All three tolerances are <b>\(10^{-6}\)</b>; the pressure under-relaxation is <code>alpha_p = 0.7</code>.""", 22, 25),
    listing("initialise_fields.m", 49, "<code>initialise_fields.m</code> (allocation and initial conditions)"),
    snip("initialise_fields.m", 49, r"""
Which array sizes does the staggered layout give \(u\), \(w\), \(p\) and \(T\) in the MATLAB code?""", r"""
\(u\): <b>\((n_r+1)\times n_z\)</b> (radial faces), \(w\): <b>\(n_r\times(n_z+1)\)</b> (axial faces), \(p\) and \(T\): \(n_r\times n_z\) (cell centres).""", 11, 14),

    # ------------------------------------------------------------------ C.2 main.m in coherent units
    listing("main.m", 50, "the parameter-loading section of the driver script", 1, 20),
    listing("main.m", 50, "the grid and CFL-check section of the driver script", 21, 32),
    snip("main.m", 50, r"""
How does the driver script compute the convective CFL number, and how does that compare with the report text?""".replace(", and how does that compare with the report text", ""), r"""
As <code>max(dt/dr, dt/dz)</code> for unit velocity, i.e. <b>0.2</b> (from \(\Delta t/\Delta r\)); the report quotes \(\Delta t/\Delta z = 0.01\), the axial value. The viscous number is <code>dt*(1/Re)*(1/dr^2+1/dz^2)</code> \(\approx 0.2\), warned above 0.5.
<div class="nb">Both convective values are below 1, but the code's printed number differs from the one in the text.</div>""", 24, 31),
    listing("main.m", 50, "the initialisation and Poisson-factorisation section of the driver script", 33, 50),
    listing("main.m", 50, "the time loop of the driver script", 51, 106),
    snip("main.m", 51, r"""
What does the driver script do when the maximum number of steps is reached without convergence?""", r"""
It sets <code>converged_step = n_steps</code> and issues a <b>warning</b> that the tolerances were not all met.""", 96, 99),
    listing("main.m", 51, "the post-processing set-up of the driver script (cell-centre mapping and output directory)", 107, 116),
    snip("main.m", 51, r"""
How does the driver script map the face velocities to the cell centres for plotting?""", r"""
By the <b>average of the two faces</b> bounding each cell: \(w_{cc} = \tfrac12(w_j + w_{j+1})\), \(u_{cc} = \tfrac12(u_i + u_{i+1})\).""", 108, 109),
    listing("main.m", 51, "the axial-velocity contour plot (with velocity arrows) in the driver script", 117, 162),
    snip("main.m", 52, r"""
In the axial-velocity plot, why is the radial arrow component multiplied by the axis aspect ratio?""", r"""
The axes are stretched about <b>100:1</b> (\(z\) spans 50, \(r\) spans 0.5); scaling \(u\) by \(r_{\mathrm{span}}/z_{\mathrm{span}}\) makes the on-screen arrow angle equal the true \(\arctan(u/w)\).""", 141, 155),
    listing("main.m", 52, "the radial-velocity contour plot in the driver script", 163, 187),
    snip("main.m", 52, r"""
Why does the radial-velocity plot use a symmetric colour limit at the 98th percentile of \(|u|\)?""", r"""
\(u\) is near zero almost everywhere except a strong entrance-corner feature; a <b>robust symmetric limit</b> on a diverging colormap keeps contrast in the near-zero bulk instead of letting the corner wash it out.""", 172, 182),
    listing("main.m", 53, "the temperature contour and the profile plots in the driver script", 188, 229),
    listing("main.m", 53, "the convergence-history and analytical-comparison plots in the driver script", 230, 264),
    listing("main.m", 54, "the final save step of the driver script", 265, 274),

    # ------------------------------------------------------------------ C.3 grid
    listing("make_grid.m", 55, "<code>make_grid.m</code> (staggered grid generation)"),
    snip("make_grid.m", 55, r"""
How are the radial cell centres derived from the faces in <code>make_grid.m</code>?""", r"""
Faces <code>r_f</code> are equally spaced from 0 to 0.5; each centre is the <b>midpoint</b> of its two faces.""", 17, 18),

    # ------------------------------------------------------------------ C.4 BCs
    listing("apply_all_bc.m", 55, "<code>apply_all_bc.m</code>"),
    listing("apply_bc_w.m", 56, "<code>apply_bc_w.m</code> (axial-velocity boundary conditions)"),
    listing("apply_bc_u.m", 56, "<code>apply_bc_u.m</code> (radial-velocity boundary conditions)"),
    snip("apply_bc_u.m", 56, r"""
Why does <code>apply_bc_u.m</code> not set \(u = 0\) in the first column?""", r"""
<code>u(:,1)</code> lies at the first <b>cell-centre</b> station \(z_c(1)\), not on the inlet face; the inlet condition \(u = 0\) is imposed through the <b>ghost cell</b> in the predictor.""", 7, 8),
    listing("apply_bc_T.m", 56, "<code>apply_bc_T.m</code>"),
    snip("apply_bc_T.m", 56, r"""
Why are the inlet and outlet cell temperatures not overwritten directly in the MATLAB code?""", r"""
<code>T(:,1)</code> and <code>T(:,end)</code> are cell centres <b>half a cell away</b> from the inlet/outlet faces; clamping them would over-constrain the PDE. The conditions are applied through ghost cells inside <code>compute_rhs_T</code>.""", 4, 12),

    # ------------------------------------------------------------------ C.5 momentum
    listing("upwind2_face.m", 57, "<code>upwind2_face.m</code> (LUD face value)"),
    snip("upwind2_face.m", 57, r"""
How does <code>upwind2_face.m</code> select the upstream side without an <code>if</code> statement?""", r"""
By multiplying each one-sided extrapolation with a <b>logical mask</b>, <code>(vel &gt; 0)</code> or <code>(vel &lt;= 0)</code>, so it works element-wise on whole arrays.""", 16, 17),
    listing("compute_rhs_w.m", 57, "<code>compute_rhs_w.m</code> up to the axial face values", 1, 65),
    listing("compute_rhs_w.m", 58, "the flux assembly at the end of <code>compute_rhs_w.m</code>", 66, 86),
    snip("compute_rhs_w.m", 57, r"""
Which ghost values does <code>compute_rhs_w.m</code> use for \(w\) at the axis and the wall?""", r"""
Axis: <code>w(1,:)</code> (<b>symmetry</b>); wall: <code>-w(end,:)</code> (<b>no-slip</b>, zero average on the wall face).""", 22, 24),
    snip("compute_rhs_w.m", 57, r"""
In <code>compute_rhs_w.m</code>, why is a second ghost layer needed in \(r\)?""", r"""
The <b>LUD stencil</b> reaches two cells upstream of a face, so the first face inside the boundary needs a value two cells out.""", 27, 30),
    listing("compute_rhs_u.m", 59, "<code>compute_rhs_u.m</code> up to the axial convection stencils", 1, 59),
    listing("compute_rhs_u.m", 60, "the flux assembly at the end of <code>compute_rhs_u.m</code>", 60, 78),
    snip("compute_rhs_u.m", 60, r"""
Where does the hoop-stress term appear in <code>compute_rhs_u.m</code>?""", r"""
In the radial diffusion as <code>- u_int ./ rf_int.^2</code>, i.e. <b>\(-u/r^2\)</b> evaluated at the radial faces, divided by \(\mathrm{Re}\).""", 72, 73),
    listing("ab2_step.m", 61, "<code>ab2_step.m</code> (one AB2 step with pressure correction)"),
    snip("ab2_step.m", 61, r"""
How does <code>ab2_step.m</code> switch between forward Euler and AB2?""", r"""
If the stored old RHS is <b>empty</b> (first step) it uses the current RHS alone (Euler); otherwise <code>1.5*rhs - 0.5*rhs_old</code> (AB2).""", 11, 19),
    snip("ab2_step.m", 61, r"""
In <code>ab2_step.m</code>, which line makes the pressure correction incremental?""", r"""
The predictor subtracts the <b>old pressure gradient</b> <code>grad_p_r</code> / <code>grad_p_z</code>, so the Poisson unknown is only the correction \(p'\).""", 21, 30),
    snip("ab2_step.m", 61, r"""
With which velocity is the temperature advanced in <code>ab2_step.m</code>?""", r"""
With the <b>old</b> velocity of the step (the RHS is evaluated before the correction): <code>T_new = T + dt*explicit_T</code>.""", 41, 42),

    # ------------------------------------------------------------------ C.6 Poisson
    listing("lu_factor.m", 61, "<code>lu_factor.m</code> (Doolittle LU with partial pivoting)"),
    snip("lu_factor.m", 62, r"""
How does <code>lu_factor.m</code> store the factors \(\mathbf{L}\) and \(\mathbf{U}\)?""", r"""
<b>Packed in one matrix</b>: the multipliers of \(\mathbf{L}\) (unit diagonal implied) in the strict lower triangle, \(\mathbf{U}\) on and above the diagonal; <code>piv</code> records the row swaps.""", 42, 44),
    snip("lu_factor.m", 62, r"""
What does <code>lu_factor.m</code> do when a column has only zero pivots?""", r"""
It raises the error <code>lu_factor:singular</code> — the matrix is <b>singular</b>.""", 30, 36),
    listing("lu_solve.m", 62, "<code>lu_solve.m</code> (forward and back substitution)"),
    snip("lu_solve.m", 63, r"""
In which order does <code>lu_solve.m</code> process a right-hand side?""", r"""
Apply the recorded <b>row interchanges</b>, then forward substitution with the unit lower triangle, then back substitution with \(\mathbf{U}\).""", 21, 38),
    listing("factorize_poisson.m", 63, "the documentation header of <code>factorize_poisson.m</code>", 1, 54),
    listing("factorize_poisson.m", 64, "the executable part of <code>factorize_poisson.m</code>", 55, 85),
    snip("factorize_poisson.m", 64, r"""
How does <code>factorize_poisson.m</code> build the inlet and interior diagonal blocks?""", r"""
Both are tridiagonal from <code>e</code> and <code>w</code>; the inlet block carries <code>az</code> <b>once</b>, the interior blocks <b>twice</b> (no south neighbour at the inlet).""", 62, 66),
    snip("factorize_poisson.m", 64, r"""
Which loop in <code>factorize_poisson.m</code> forms the Schur complements?""", r"""
For \(j = 2, \dots, n_z-1\): factorise <code>D_int - az^2*Minv(:,:,j-1)</code> and invert it against the identity; the outlet block is <b>the identity</b>.""", 75, 82),
    listing("solve_poisson.m", 65, "<code>solve_poisson.m</code> (the two block-Thomas sweeps)"),
    snip("solve_poisson.m", 65, r"""
How does <code>solve_poisson.m</code> form the right-hand side of the Poisson equation?""", r"""
As the discrete <b>divergence of the predictor</b> divided by \(\Delta t\), with the outlet column set to <b>zero</b> for the Dirichlet row.""", 26, 40),
    listing("build_poisson_matrix.m", 66, "<code>build_poisson_matrix.m</code> (sparse reference operator)"),
    snip("build_poisson_matrix.m", 67, r"""
Which flat index does <code>build_poisson_matrix.m</code> use, and how do the boundary conditions enter?""".replace(", and how do the boundary conditions enter", ""), r"""
\(k = (i-1)\,n_z + j\). The wall and inlet Neumann conditions set <code>coeff_E</code>/<code>coeff_S</code> to zero, and outlet rows become the identity row \(p' = 0\).""", 31, 56),
    listing("verify_poisson_solver.m", 68, "the set-up and LU-kernel test of <code>verify_poisson_solver.m</code>", 1, 42),
    listing("verify_poisson_solver.m", 69, "the factorise-and-solve test of <code>verify_poisson_solver.m</code>", 43, 77),
    listing("verify_poisson_solver.m", 69, "the reference comparison, boundary check and verdict of <code>verify_poisson_solver.m</code>", 78, 102),
    snip("verify_poisson_solver.m", 69, r"""
What pass criterion does <code>verify_poisson_solver.m</code> apply?""", r"""
<b>PASS</b> if the relative residual of the hand-written solution is below <code>1e-10</code>.""", 95, 102),
    listing("compute_divergence.m", 70, "<code>compute_divergence.m</code>"),
    listing("correct_velocity.m", 71, "<code>correct_velocity.m</code>"),
    snip("correct_velocity.m", 71, r"""
Why does <code>correct_velocity.m</code> correct only rows <code>2:end-1</code> of \(u\) and columns <code>2:end-1</code> of \(w\)?""", r"""
Those are the <b>interior faces</b>; the boundary faces (axis, wall, inlet, outlet) carry prescribed values that the correction must not change.""", 11, 17),
    listing("update_pressure.m", 71, "<code>update_pressure.m</code>"),

    # ------------------------------------------------------------------ C.7 temperature
    listing("compute_rhs_T.m", 71, "<code>compute_rhs_T.m</code> up to the ghost layers", 1, 44),
    listing("compute_rhs_T.m", 72, "the convective and diffusive fluxes of <code>compute_rhs_T.m</code>", 45, 94),
    snip("compute_rhs_T.m", 72, r"""
How does <code>compute_rhs_T.m</code> extend the temperature beyond the wall?""", r"""
Ghost layers <code>T(end,:) + dr*RePr</code> and <code>T(end,:) + 2*dr*RePr</code>: a <b>linear continuation</b> with the prescribed wall gradient \(\mathrm{Re}\,\mathrm{Pr}\).""", 28, 40),
    snip("compute_rhs_T.m", 72, r"""
Which value does <code>compute_rhs_T.m</code> use for the convected temperature at the inlet face?""", r"""
The prescribed <b>\(\theta = 0\)</b> wherever the flow enters, not a LUD reconstruction; the odd ghost values are kept only for the axial diffusion stencil.""", 78, 82),

    # ------------------------------------------------------------------ C.8 convergence
    listing("compute_residuals.m", 73, "<code>compute_residuals.m</code>"),
    listing("check_convergence.m", 74, "<code>check_convergence.m</code>"),
    snip("check_convergence.m", 74, r"""
Does <code>check_convergence.m</code> require one residual or all residuals below tolerance?""", r"""
<b>All three</b>: continuity, momentum and temperature, combined with logical AND.""", 4, 6),

    # ------------------------------------------------------------------ C.9 analytical
    listing("analytical_velocity.m", 74, "<code>analytical_velocity.m</code>"),
    listing("analytical_temperature.m", 74, "<code>analytical_temperature.m</code>"),
    snip("analytical_temperature.m", 75, r"""
Which variable does <code>analytical_temperature.m</code> use for \(2r^*\)?""", r"""
<code>eta = 2.0 * r_star</code> — the same coordinate as \(s\), so the bracket is <b>\(0.5\eta^2 - 0.125\eta^4 - 7/48\)</b>.""", 13, 14),

    # ------------------------------------------------------------------ C.10 plotting
    listing("diverging_bwr.m", 75, "<code>diverging_bwr.m</code> (blue–white–red colormap)"),
    snip("diverging_bwr.m", 75, r"""
For which kind of field is the blue–white–red colormap of <code>diverging_bwr.m</code> intended?""", r"""
For <b>signed</b> fields such as the radial velocity, plotted with a symmetric colour axis centred on <b>zero</b>.""", 4, 7),
]
