from _common import card, img

C4 = "Ch04-Implementation"
C5 = "Ch05-Analytical-Solution"
C6 = "Ch06-Results"
C7 = "Ch07-Conclusion"

T4 = "Section 4.1, p. 26"
T4b = "Section 4.1, p. 27"


def fn(name, role, src=T4, extra=""):
    return card(C4, src, r"""
What is the role of the MATLAB function <code>%s</code> in the pipe-flow solver?""" % name, role + extra)


CARDS = [
    # ------------------------------------------------------------------ 4.1 code structure (one card per table row)
    card(C4, T4, r"""
In which language is the pipe-flow solver implemented?""", r"""
In <b>MATLAB</b>, as one function per task plus the driver script <code>main.m</code>.""" + img("Ch04_Table_04a.png")),
    fn("constants.m", r"Returns a struct with the physical parameters (\(\mathrm{Re}\), \(\mathrm{Pr}\)), grid sizes, time step and <b>tolerances</b> — the single place where parameters are set."),
    fn("make_grid.m", r"Generates the <b>staggered grid</b>: cell-centre and face coordinates \(r_c, r_f, z_c, z_f\) and the spacings \(\Delta r, \Delta z\)."),
    fn("initialise_fields.m", r"Allocates the fields \(u, w, p, \theta\) with <b>uniform initial conditions</b> (\(u = 0\), \(w = 1\), \(p = 0\), \(\theta = 0\))."),
    fn("apply_bc_w.m", r"Enforces the axial-velocity boundary conditions: <b>inlet Dirichlet</b> \(w = 1\) and outlet zero gradient."),
    fn("apply_bc_u.m", r"Enforces the radial-velocity boundary conditions: <b>\(u = 0\) on the axis and at the wall</b>."),
    fn("apply_bc_T.m", r"Listed as enforcing the temperature boundary conditions; in the code it is a <b>no-op</b> kept for a uniform interface, because the temperature BCs are applied entirely through ghost cells inside <code>compute_rhs_T.m</code>.",
       extra=r'<div class="nb">Potential correction: the module table describes this function as enforcing inlet Dirichlet and outlet zero-gradient conditions, but the listed source contains no statements.</div>'),
    fn("apply_all_bc.m", r"Dispatches to <code>apply_bc_u/w/T.m</code> in one call; used for the <b>initial-condition BCs</b> before the time loop."),
    fn("upwind2_face.m", r"The <b>second-order upwind (LUD)</b> face-value helper, shared by all three right-hand-side functions."),
    fn("compute_rhs_w.m", r"Explicit right-hand side of the <b>axial momentum</b> equation without pressure: LUD convection plus central diffusion."),
    fn("compute_rhs_u.m", r"Explicit right-hand side of the <b>radial momentum</b> equation without pressure: LUD convection plus central diffusion."),
    fn("compute_rhs_T.m", r"Explicit right-hand side of the <b>energy equation</b>: LUD convection plus central diffusion, with all temperature BCs via ghost cells."),
    fn("build_poisson_matrix.m", r"Assembles the same Poisson operator as a <b>sparse matrix</b>; used only by <code>verify_poisson_solver.m</code>."),
    fn("lu_factor.m", r"Hand-written <b>Doolittle LU with partial pivoting</b>, \(\mathbf{P}\mathbf{M} = \mathbf{L}\mathbf{U}\) — the elimination kernel."),
    fn("lu_solve.m", r"Forward and back <b>substitution</b> with the factors from <code>lu_factor.m</code>, to solve for one or several right-hand sides."),
    fn("factorize_poisson.m", r"<b>Block-Thomas factorisation</b> of the block-tridiagonal Poisson operator, called once."),
    fn("solve_poisson.m", r"Solves \(\mathbf{A}\,\mathbf{p}' = \mathbf{b}\) by the <b>two block-Thomas sweeps</b> — direct, without backslash."),
    fn("verify_poisson_solver.m", r"<b>Verifies</b> the hand-written solver against the independently assembled operator and a library reference."),
    fn("correct_velocity.m", r"Applies the <b>pressure-gradient correction</b> to the predicted velocities \(u^*\), \(w^*\), making them divergence-free.", src=T4),
    fn("update_pressure.m", r"Updates the pressure with <b>under-relaxation</b>: \(p^{n+1} = p^n + \alpha_p\,p'\)."),
    fn("ab2_step.m", r"Advances \((u, w, p, \theta)\) by one step with <b>AB2 and one incremental pressure correction</b>, and returns the current RHS for the next step."),
    fn("compute_divergence.m", r"Computes the <b>discrete divergence</b> of the velocity field (Poisson RHS and continuity residual)."),
    fn("compute_residuals.m", r"Computes the <b>convergence residuals</b> \(R_{\mathrm{cont}}\), \(R_{\mathrm{vel}}\), \(R_\theta\).", src=T4b),
    fn("check_convergence.m", r"Returns true when <b>all residuals</b> are below their tolerances.", src=T4b),
    fn("analytical_velocity.m", r"Evaluates the <b>Hagen–Poiseuille</b> velocity profile.", src=T4b),
    fn("analytical_temperature.m", r"Evaluates the <b>analytical temperature profile</b> for constant wall heat flux (fully developed).", src=T4b,
       extra=img("Ch04_Table_04b.png")),
    card(C4, T4b, r"""
Which MATLAB file drives the whole pipe-flow simulation?""", r"""
The script <code>main.m</code>: initialisation → <b>time stepping</b> → post-processing and plotting."""),

    # ------------------------------------------------------------------ 4.2 flowchart
    card(C4, "Section 4.2, p. 28", r"""
In the solver algorithm, which steps run once before the time loop?""", r"""
Generate the staggered grid → initialise \(u, w, p, \theta\) → <b>factorise the Poisson operator</b> (block Thomas, once) → apply boundary conditions.""" + img("Ch04_Fig_05.png")),

    card(C4, "Section 4.2, p. 28", r"""
In the solver algorithm, which steps form one pass of the time loop?""", r"""
AB2 predictor \(w^*, u^*\) (with \(\nabla p^n\)) → solve Poisson for \(p'\) → correct \(u, w, p\) → <b>advance \(\theta\)</b> → apply BCs → convergence check.""" + img("Ch04_Fig_05.png")),

    card(C4, "Section 4.2, p. 28", r"""
In the solver algorithm, what happens after the convergence check?""", r"""
<b>Not converged</b>: return to the AB2 predictor for the next step. Converged: generate the plots, save the results and end."""),

    card(C4, "Section 4.2, p. 28", r"""
In which order are velocity and temperature advanced within one time step of the solver?""", r"""
<b>Velocity first</b> (predictor, Poisson, correction), then the temperature. Because properties are constant, the flow does not depend on \(\theta\), so this one-way order is exact."""),

    # ------------------------------------------------------------------ 4.3 key details
    card(C4, "Section 4.3, p. 28", r"""
Which side effect of LUD does the implementation section point out?""", r"""
LUD is used for the convective fluxes of both momentum and energy; being unbounded, it can produce small local <b>overshoots</b> near sharp transients or boundaries."""),

    card(C4, "Section 4.3, p. 29", r"""
How are the stencil computations of the pipe-flow solver made efficient in MATLAB?""", r"""
They are <b>vectorised</b> array operations, avoiding explicit loops over grid cells."""),

    card(C4, "Section 4.3, p. 29", r"""
Which two practical advantages of the staggered grid does the implementation section state?""", r"""
It prevents <b>checkerboard</b> pressure oscillations, and it stores the velocity components at the faces where the <b>mass fluxes</b> are naturally evaluated."""),

    card(C4, "Section 4.3, p. 29", r"""
How many unknowns does the hand-written direct Poisson solver handle per time step, and at what cost structure?""", r"""
\(12{,}500\) unknowns (250 blocks of \(50\times50\)); the operator is factorised <b>once</b>, and each step costs only the <b>two sweeps</b>. No library linear solve is used."""),

    # ------------------------------------------------------------------ Ch 5
    card(C5, "Section 5, p. 30", r"""
For which part of the pipe do analytical solutions exist?""", r"""
For the <b>fully developed</b> region (large \(z\)), where the profiles no longer change their shape along the pipe."""),

    card(C5, "Section 5.1, p. 30", r"""
What is the fully developed (Hagen–Poiseuille) velocity profile in non-dimensional form?""", r"""
\[\frac{w}{W_{\mathrm{in}}} = 2\left[1 - (2r^*)^2\right]\]
a <b>parabola</b>, zero at the wall \(r^* = 0.5\)."""),

    card(C5, "Section 5.1, p. 30", r"""
What is the centreline velocity of fully developed laminar pipe flow, relative to the mean?""", r"""
\(w_{\max} = 2\,W_{\mathrm{in}}\) — <b>twice the mean</b> velocity."""),

    card(C5, "Section 5.1, p. 30", r"""
Which force balance produces the Hagen–Poiseuille profile?""", r"""
In fully developed flow nothing changes along \(z\) and there is no convection: the constant <b>pressure gradient</b> is balanced exactly by the <b>viscous shear</b>."""),

    card(C5, "Section 5.1, p. 30", r"""
How long is the hydrodynamic entry length of the simulated pipe?""", r"""
\(L_h \approx 0.05\,\mathrm{Re}\,D = \mathbf{5D}\)."""),

    card(C5, "Section 5.2, p. 30", r"""
What is the corrected fully developed temperature profile for constant wall heat flux?""", r"""
\[\theta = 4z^* + \mathrm{Re}\,\mathrm{Pr}\left[\tfrac12(2r^*)^2 - \tfrac18(2r^*)^4 - \tfrac{7}{48}\right]\]
a <b>linear rise</b> in \(z^*\) plus a fixed radial shape."""),

    card(C5, "Section 5.2, p. 30", r"""
From what is the fully developed temperature profile obtained?""", r"""
By <b>direct integration</b> of the non-dimensional energy equation in the fully developed regime, subject to the wall condition \(\lambda\,\partial T/\partial r|_{\mathrm{wall}} = q_w\) and the global energy balance \(\theta_{\mathrm{bulk}} = 4z^*\)."""),

    card(C5, "Section 5.2, p. 30", r"""
How long is the thermal entry length of the simulated pipe?""", r"""
\(L_t \approx 0.05\,\mathrm{Re}\,\mathrm{Pr}\,D = \mathbf{25D}\)."""),

    card(C5, "Section 5.3, p. 30", r"""
Which two logically separate claims does the fully developed temperature formula make?""", r"""
One about the cross-sectional <b>level</b> (the bulk value) and one about the <b>radial shape</b>; they hold over different ranges of \(z^*\) because they rest on different physics."""),

    card(C5, "Section 5.3, p. 30", r"""
What is the bulk (mixing-cup) temperature?""", r"""
The <b>flow-weighted</b> cross-sectional average
\[\theta_{\mathrm{bulk}}(z^*) = \frac{\int w^*\,\theta\,\mathrm{d}A}{\int w^*\,\mathrm{d}A},\]
the temperature obtained by mixing the stream passing a cross-section."""),

    card(C5, "Section 5.3, p. 30", r"""
Which energy balance on a thin pipe slice governs the bulk temperature?""", r"""
Enthalpy gained by the stream = heat entering through the wall:
\[\dot m\,c_v\,\frac{\partial T_{\mathrm{bulk}}}{\partial z} = q_w\,\pi D\]
\(\dot m\): mass flow rate; \(\pi D\): <b>wetted perimeter</b>."""),

    card(C5, "Section 5.3, p. 30", r"""
Why is the axial gradient of the bulk temperature constant along the whole pipe?""", r"""
In \(\dot m c_v\,\partial T_{\mathrm{bulk}}/\partial z = q_w\pi D\) every factor is <b>constant</b>: \(q_w\) is applied from \(z = 0\), the perimeter is fixed, and \(\dot m\), \(c_v\) are constant."""),

    card(C5, "Section 5.3, p. 30", r"""
What is the non-dimensional bulk temperature along the pipe?""", r"""
\(\partial\theta_{\mathrm{bulk}}/\partial z^* = 4\); integrating from \(\theta_{\mathrm{bulk}}(0) = 0\) gives <b>\(\theta_{\mathrm{bulk}}(z^*) = 4z^*\)</b> exactly, for all \(z^* \ge 0\)."""),

    card(C5, "Section 5.3, p. 30", r"""
Why is \(\theta_{\mathrm{bulk}} = 4z^*\) exact even in the thermal entrance region?""", r"""
The balance involves only <b>totals</b> (total wall heat input, total enthalpy flux) and never the shape of the radial profile, so the entrance region does not perturb it."""),

    card(C5, "Section 5.3, p. 30", r"""
Which neglected effect would break \(\theta_{\mathrm{bulk}} = 4z^*\) near the inlet?""", r"""
<b>Axial conduction</b> near the inlet — neglected here, as specified."""),

    card(C5, "Section 5.3, p. 31", r"""
What does "thermally fully developed" mean?""", r"""
The temperature profile is <b>self-similar in shape</b> and merely translates downstream: \(\partial(\theta - \theta_{\mathrm{bulk}})/\partial z^* = 0\), even though \(\theta\) itself keeps rising."""),

    card(C5, "Section 5.3, p. 31", r"""
Which step turns the energy PDE into an ODE in \(r^*\) for the fully developed profile?""", r"""
The thermally-developed assumption makes \(\partial\theta/\partial z^*\) the <b>\(r^*\)-independent constant 4</b>, which removes the \(z\)-dependence and collapses the PDE to an ODE in \(r^*\)."""),

    card(C5, "Section 5.3, p. 31", r"""
What is the temperature profile at the inlet \(z^* = 0\)?""", r"""
<b>Uniform</b>: \(\theta = 0\) everywhere (flat)."""),

    card(C5, "Section 5.3, p. 31", r"""
By how much is the wall hotter than the centreline in the fully developed temperature profile?""", r"""
By \(\tfrac{11}{48}\,\mathrm{Re}\,\mathrm{Pr}\), i.e. <b>about 115</b> for \(\mathrm{Re}\,\mathrm{Pr} = 500\)."""),

    card(C5, "Section 5.3, p. 31", r"""
How does the temperature profile evolve over the thermal entry length?""", r"""
A <b>thin heated layer grows inward</b> from the wall while the core stays at the inlet temperature, until the shape reaches the developed one around \(L_t \approx 25D\)."""),

    card(C5, "Section 5.3, p. 31", r"""
What does the fully developed temperature formula predict on the centreline near the inlet?""", r"""
\(4z^* - \tfrac{7}{48}\,\mathrm{Re}\,\mathrm{Pr} \approx 4z^* - 73\), <b>negative for \(z^* \lesssim 18\)</b> — a core colder than the inlet. The formula's radial shape is invalid before the profile is developed."""),

    card(C5, "Section 5.3, p. 31", r"""
How does the numerical centreline temperature behave compared with the developed formula?""", r"""
It stays <b>near \(\theta = 0\)</b> until the thermal layer reaches the axis (\(z^* \approx 25\)), then bends toward the analytical curve; the two nearly coincide by \(z^* = 50\)."""),

    card(C5, "Section 5.3, p. 31", r"""
Why does the velocity develop about five times sooner than the temperature?""", r"""
Momentum diffuses \(\mathrm{Pr} = 5\) times faster than heat: \(L_h \approx 5D\) versus \(L_t \approx 25D\), a ratio of <b>\(\mathrm{Pr}\)</b>."""),

    card(C5, "Section 5.3, p. 31", r"""
What fixes the constant \(-\tfrac{7}{48}\) in the fully developed temperature profile?""", r"""
Requiring the <b>flow-weighted average</b> of the radial bracket to vanish, so the formula is built to satisfy \(\theta_{\mathrm{bulk}} = 4z^*\)."""),

    card(C5, "Section 5.3, p. 31", r"""
Why can the developed temperature formula have the right level but the wrong shape near the inlet?""", r"""
Its <b>mean</b> is pinned to the correct value by construction, while its distribution about that mean is wrong — "<b>right integral, wrong shape</b>"."""),

    card(C5, "Section 5.3, p. 31", r"""
Which analogy does the report draw between the developed temperature profile and the Hagen–Poiseuille profile?""", r"""
Hagen–Poiseuille always carries the correct flow rate (mean \(w^* = 1\)) although the true inlet profile is <b>plug-like</b>, not parabolic — again right integral, wrong shape."""),

    card(C5, "Section 5.3, p. 31", r"""
How should the departure of the numerical temperature from the developed profile at small \(z^*\) be interpreted?""", r"""
As expected behaviour, not a defect: the developed profile is only the <b>\(z^* \to \infty\) reference</b>, and resolving the entrance region is the numerical solution's role."""),

    card(C5, "Section 5.4, p. 31", r"""
How is the Nusselt number defined for the heated pipe?""", r"""
\[\mathrm{Nu} = \frac{hD}{\lambda} = \frac{q_w D}{\lambda\,(T_{\mathrm{wall}} - T_{\mathrm{bulk}})}\]
\(h\): heat transfer coefficient — the <b>dimensionless wall heat transfer</b>, convective relative to conductive."""),

    card(C5, "Section 5.4, p. 31", r"""
How is the Nusselt number expressed in the non-dimensional temperature \(\theta\)?""", r"""
\[\mathrm{Nu} = \frac{\mathrm{Re}\,\mathrm{Pr}}{\theta_{\mathrm{wall}} - \theta_{\mathrm{bulk}}}\]
because \(T_{\mathrm{wall}} - T_{\mathrm{bulk}} = (\theta_{\mathrm{wall}} - \theta_{\mathrm{bulk}})\,q_w/(\rho c_v W_{\mathrm{in}})\)."""),

    card(C5, "Section 5.4, p. 31", r"""
What is the Nusselt number of fully developed laminar pipe flow with constant wall heat flux?""", r"""
\(\mathrm{Nu} = \mathbf{48/11} \approx 4.3636\) — an exact rational value, the standard textbook result for this thermal boundary condition."""),

    card(C5, "Section 5.4, p. 31", r"""
To which equation does the non-dimensional energy equation reduce in the fully developed region?""", r"""
\[w^*(r^*)\,\frac{\partial\theta}{\partial z^*} = \frac{1}{\mathrm{Re}\,\mathrm{Pr}}\,\frac{1}{r^*}\frac{\partial}{\partial r^*}\left(r^*\frac{\partial\theta}{\partial r^*}\right)\]
since <b>\(u^* = 0\)</b>, the profile translates rigidly, and axial conduction is negligible."""),

    card(C5, "Section 5.4, pp. 31-32", r"""
Integrating the fully developed energy equation twice, which radial form does \(\theta\) take before the constant is fixed?""", r"""
\[\theta = 4z^* + \mathrm{Re}\,\mathrm{Pr}\left[\tfrac12(2r^*)^2 - \tfrac18(2r^*)^4 + c\right]\]
using \(w^* = 2[1 - (2r^*)^2]\), \(\partial\theta/\partial z^* = 4\), <b>symmetry</b> at the axis and \(\mathrm{Re}\,\mathrm{Pr}\) at the wall."""),

    card(C5, "Section 5.4, p. 32", r"""
How does the value 48/11 follow from the fully developed temperature profile?""", r"""
Evaluating the bracket at the wall: \(\theta_{\mathrm{wall}} - \theta_{\mathrm{bulk}} = \tfrac{11}{48}\,\mathrm{Re}\,\mathrm{Pr}\), so \(\mathrm{Nu} = \mathrm{Re}\,\mathrm{Pr}/(\tfrac{11}{48}\mathrm{Re}\,\mathrm{Pr}) = \mathbf{48/11}\)."""),

    card(C5, "Section 5.4, p. 32", r"""
Why is the fully developed Nusselt number independent of Re, Pr, \(q_w\), the fluid properties and the grid?""", r"""
The fully developed energy equation with its BCs is a <b>linear problem with no free parameters</b>; these quantities only rescale \(\theta\), not the ratio defining Nu."""),

    card(C5, "Section 5.4, p. 32", r"""
Which Nusselt number follows from the assignment sheet's literal radial coefficients \((2r^*)^2 - \tfrac14(2r^*)^4 - \tfrac34\)?""", r"""
\(\theta_{\mathrm{wall}} - \theta_{\mathrm{bulk}} = \tfrac{11}{24}\mathrm{Re}\,\mathrm{Pr}\), hence \(\mathrm{Nu} = 24/11 \approx 2.18\) — <b>exactly half</b> of 48/11."""),

    card(C5, "Section 5.4, p. 32", r"""
Why is the assignment's literal temperature profile inconsistent with the problem's own boundary condition?""", r"""
Its wall gradient is <b>\(2\,\mathrm{Re}\,\mathrm{Pr}\)</b> instead of the prescribed \(\mathrm{Re}\,\mathrm{Pr}\), and its bulk temperature is not \(4z^*\)."""),

    card(C5, "Section 5.4, p. 32", r"""
Which wall condition does the CFD solver impose for the temperature?""", r"""
The physically consistent \(\partial\theta/\partial r^* = \mathrm{Re}\,\mathrm{Pr}\)."""),

    card(C5, "Section 5.4, p. 32", r"""
From which converged state are the CFD Nusselt numbers evaluated?""", r"""
From the converged field at <b>\(t^* = 139.728\)</b>, where \(R_\theta \lt 10^{-6}\)."""),

    card(C5, "Section 5.4, p. 32", r"""
How is the bulk temperature evaluated from the discrete CFD field?""", r"""
\[\theta_{\mathrm{bulk}} = \frac{\sum_i w_i\,\theta_i\,r_{c,i}}{\sum_i w_i\,r_{c,i}}\]
with \(w_i\) <b>interpolated to the cell centres</b>; the \(r_{c,i}\) weight is the ring area."""),

    card(C5, "Section 5.4, p. 32", r"""
Where is the wall temperature taken for the CFD Nusselt number?""", r"""
At the <b>wall face</b>, \(\theta_{\mathrm{wall}} = \theta_{n_r} + \tfrac12\Delta r\,\mathrm{Re}\,\mathrm{Pr}\), consistent with the ghost-cell boundary condition."""),

    card(C5, "Section 5.4, p. 32", r"""
Which analytical wall-to-bulk temperature difference corresponds to \(\mathrm{Re}\,\mathrm{Pr} = 500\)?""", r"""
\(\tfrac{11}{48}\times500 = \mathbf{114.58}\) and \(\mathrm{Nu} = 48/11 = 4.364\)."""),

    card(C5, "Section 5.4, p. 32", r"""
What does the CFD give at \(z^* = 29.9\) for the bulk temperature and Nusselt number?""", r"""
\(\theta_{\mathrm{bulk}} = 119.59\) (expected \(4z^* = 119.6\)), \(\theta_{\mathrm{wall}} - \theta_{\mathrm{bulk}} = 112.22\), \(\mathrm{Nu} = 4.455\): <b>+2.1 %</b> above 48/11.""" + img("Ch05_Table_Nusselt.png")),

    card(C5, "Section 5.4, p. 32", r"""
What does the CFD give at \(z^* = 39.9\) for the bulk temperature and Nusselt number?""", r"""
\(\theta_{\mathrm{bulk}} = 159.59\) (expected 159.6), \(\theta_{\mathrm{wall}} - \theta_{\mathrm{bulk}} = 113.72\), \(\mathrm{Nu} = 4.397\): <b>+0.8 %</b>."""),

    card(C5, "Section 5.4, p. 32", r"""
What does the CFD give at \(z^* = 48.9\) for the bulk temperature and Nusselt number?""", r"""
\(\theta_{\mathrm{bulk}} = 195.59\) (expected 195.6), \(\theta_{\mathrm{wall}} - \theta_{\mathrm{bulk}} = 114.22\), \(\mathrm{Nu} = 4.378\): <b>+0.3 %</b>."""),

    card(C5, "Section 5.4, p. 32", r"""
How accurately does the converged CFD satisfy the global energy balance \(\theta_{\mathrm{bulk}} = 4z^*\)?""", r"""
To <b>0.01 %</b> at all three stations, as required for a converged steady field."""),

    card(C5, "Section 5.4, p. 32", r"""
How does the CFD Nusselt number behave along the pipe?""", r"""
It <b>decreases monotonically</b> and approaches 48/11 <b>from above</b>, reaching +0.3 % at \(z^* = 48.9\)."""),

    card(C5, "Section 5.4, p. 32", r"""
Why is the CFD Nusselt number above 48/11 shortly after the thermal entry length?""", r"""
The heated layer near the wall is still <b>thinner</b> than in the developed state, so \(T_{\mathrm{wall}} - T_{\mathrm{bulk}}\) is <b>smaller</b> and Nu is higher — thermal entrance-region behaviour."""),

    card(C5, "Section 5.4, p. 32", r"""
What would change if \(\theta_{\mathrm{wall}}\) were evaluated at the last cell centre instead of the wall face?""", r"""
\(\theta_{\mathrm{wall}} - \theta_{\mathrm{bulk}}\) would be biased low by \(\tfrac12\Delta r\,\mathrm{Re}\,\mathrm{Pr} = 2.5\), giving <b>Nu = 4.48</b> at \(z^* = 48.9\)."""),

    card(C5, "Section 5.4, p. 32", r"""
What did an earlier, unconverged temperature snapshot at \(t^* = 60\) show?""", r"""
\(\theta_{\mathrm{bulk}}\) up to <b>7 % below \(4z^*\)</b> near the outlet: full thermal convergence, beyond the radial diffusion timescale \(\sim\mathrm{Re}\,\mathrm{Pr}\,R^{*2} \approx 125\), is needed for the comparison."""),

    card(C5, "Section 5.4, p. 32", r"""
Why is the CFD Nusselt check called a "model-free confirmation" of 48/11?""", r"""
It is built only from the <b>governing PDE and the wall BC</b>, without assuming any analytical profile — and it yields 48/11, not 2.18."""),

    # ------------------------------------------------------------------ Ch 6
    card(C6, "Section 6.1, p. 33", r"""
What maximum number of time steps does the simulation-parameter table list?""", r"""
\(n_{\mathrm{steps}} = 30{,}000\).""" + img("Ch06_Table_05.png") + r"""
<div class="nb">Potential correction: <code>constants.m</code> sets <code>n_steps = 100000</code>, and the reported run converges at step <b>69,864</b>, so the 30,000 in the table is inconsistent with both.</div>"""),

    card(C6, "Section 6.1, p. 33", r"""
How does the simulation-parameter table justify the convective scheme?""", r"""
2nd-order upwind (LUD): <b>stability for \(\mathrm{Pe} \gg 2\)</b>, formally second order on smooth, resolved fields."""),

    card(C6, "Section 6.1, p. 33", r"""
How does the simulation-parameter table describe the time integration?""", r"""
Explicit <b>Adams–Bashforth 2</b>: second order, with an Euler start-up step."""),

    card(C6, "Section 6.2, p. 33", r"""
Which tolerance must all residuals fall below for convergence?""", r"""
\(10^{-6}\) — for continuity, velocity and temperature <b>alike</b>."""),

    card(C6, "Section 6.2, p. 33", r"""
How is the continuity residual \(R_{\mathrm{cont}}\) defined?""", r"""
\(R_{\mathrm{cont}} = \max_{i,j}|\nabla\cdot\mathbf{u}|\): the largest <b>mass imbalance</b> of any cell."""),

    card(C6, "Section 6.2, p. 33", r"""
How is the velocity residual \(R_{\mathrm{vel}}\) defined?""", r"""
\[R_{\mathrm{vel}} = \frac{1}{\Delta t}\max\big(\max|u^{n+1} - u^n|,\,\max|w^{n+1} - w^n|\big)\]
the largest <b>rate of change</b> of the velocity — it measures steadiness."""),

    card(C6, "Section 6.2, p. 33", r"""
How is the temperature residual \(R_\theta\) defined?""", r"""
\(R_\theta = \max|\theta^{n+1} - \theta^n|/\Delta t\): the maximum <b>local rate of change</b> of the temperature."""),

    card(C6, "Section 6.2, p. 33", r"""
Why is the continuity residual flat at \(10^{-14}\)–\(10^{-15}\) from the very first step?""", r"""
The pressure correction re-solves the Poisson equation to <b>machine precision every step</b>, so \(\nabla\cdot\mathbf{u}\) is at its numerical floor by construction, whether or not the flow is steady.""" + img("Ch06_Fig_06.png")),

    card(C6, "Section 6.2, p. 34", r"""
How fast does the velocity residual decay in the convergence history?""", r"""
<b>Exponentially</b>, by roughly one decade every 1000 steps (\(\Delta t^* = 2\)), until it reaches the round-off floor at step \(\approx 15{,}000\) (\(t^* \approx 30\))."""),

    card(C6, "Section 6.2, p. 34", r"""
Why does the velocity residual end in a jagged plateau near \(10^{-13}\)?""", r"""
It is <b>round-off noise</b>: \(R_{\mathrm{vel}}\) divides an already near-machine-precision difference \(u^{n+1} - u^n\) by \(\Delta t = 0.002\), amplifying floating-point noise by \(1/\Delta t = 500\)."""),

    card(C6, "Section 6.2, p. 34", r"""
Which final continuity and velocity residuals does the converged run reach?""", r"""
\(R_{\mathrm{cont}} = 9.90\times10^{-15}\) and \(R_{\mathrm{vel}} = 2.78\times10^{-14}\) at the converged time <b>\(t^* = 139.728\)</b>."""),

    card(C6, "Section 6.2, p. 34", r"""
When does the temperature residual meet the convergence target?""", r"""
From about 101 at the first step to \(R_\theta = 9.99\times10^{-7}\) at step <b>69,864</b>, just below \(10^{-6}\)."""),

    card(C6, "Section 6.2, p. 34", r"""
Does the temperature residual measure the error against the analytical profile?""", r"""
<b>No</b>: it is the maximum local rate of change; the analytical profile remains a separate asymptotic reference for the radial shape."""),

    card(C6, "Section 6.2, p. 34", r"""
Why was the earlier non-monotone decrease of the temperature residual not a numerical failure?""", r"""
As the heated layer moved downstream and diffused inward, the <b>cell with the largest change moved</b> as well, so the maximum jumped between locations."""),

    card(C6, "Section 6.2, p. 34", r"""
Why does the temperature need far longer to converge than the velocity?""", r"""
Its dominant timescale is <b>thermal diffusion across the radius</b>, \(\mathrm{Re}\,\mathrm{Pr}\,R^{*2} \approx 125\), five times the momentum timescale (\(\mathrm{Pr} = 5\))."""),

    card(C6, "Section 6.3, p. 34", r"""
How does the axial velocity field evolve along the pipe?""", r"""
From the <b>uniform</b> inlet profile \(w = 1\) to the <b>parabolic</b> profile with \(w_{\max} = 2\) on the centreline.""" + img("Ch06_Fig_07.png")),

    card(C6, "Section 6.3, p. 35", r"""
Where in the pipe is the radial velocity non-zero?""", r"""
Only in the <b>entrance region</b> (roughly \(z^* \lt 5\)), where it is <b>negative</b> (inward, at most about \(1.5\%\) of \(W_{\mathrm{in}}\)); it vanishes as the flow becomes fully developed.""" + img("Ch06_Fig_08.png")),

    card(C6, "Section 6.3, p. 35", r"""
Why does the fluid move radially inward in the entrance region?""", r"""
No-slip slows the fluid near the wall; with the mass flow fixed, the <b>core must accelerate</b> from 1 to 2, and fluid is displaced toward the axis to feed it."""),

    card(C6, "Section 6.4, p. 35", r"""
How does the non-dimensional temperature field develop along the pipe?""", r"""
It <b>increases along the pipe</b> because of the constant wall heat flux, hottest at the wall, with heat penetrating to the axis over the thermal entry length.""" + img("Ch06_Fig_09.png")),

    card(C6, "Section 6.5, p. 36", r"""
What do the axial velocity profiles at \(z^* = 5\) to 50 show?""", r"""
At \(z^* = 5, 10, 20, 30, 40, 50\), compared with the analytical Hagen–Poiseuille profile dashed: the profile develops from <b>uniform to parabolic</b>.""" + img("Ch06_Fig_10.png")),

    card(C6, "Section 6.6, p. 37", r"""
At which position is the analytical temperature profile overlaid on the numerical profiles?""", r"""
Only at the largest scalar location, <b>\(z^* = 49.9\)</b>, where the numerical curve has the expected developed shape.""" + img("Ch06_Fig_11.png")),

    card(C6, "Section 6.6, p. 37", r"""
Why is the analytical temperature profile not plotted at the smaller axial positions?""", r"""
It is a <b>fully developed asymptote</b>: at small \(z^*\) (e.g. 4.9) it would extrapolate to strongly <b>negative</b> \(\theta\) near the centreline."""),

    card(C6, "Section 6.6, p. 37", r"""
Is the final numerical temperature field non-negative?""", r"""
<b>Essentially yes</b>; only a small, localised transient LUD undershoot occurs near the inlet–wall corner during the first time steps."""),

    card(C6, "Section 6.7, p. 38", r"""
How large is the error of the outlet velocity profile against Hagen–Poiseuille?""", r"""
At the last cell centre, <b>\(z^* = 49.9\)</b>; the absolute error is below about \(6\times10^{-4}\), largest on the axis.""" + img("Ch06_Fig_12.png")),

    card(C6, "Section 6.7, p. 38", r"""
Why does the absolute velocity error have a minimum near \(r^* \approx 0.43\)?""", r"""
There the signed difference between the numerical and analytical profiles <b>changes sign</b>."""),

    card(C6, "Section 6.7, p. 38", r"""
Why must a negative core error in the outlet velocity profile be compensated by a positive near-wall error?""", r"""
<b>Conservation</b> fixes the area-mean velocity through the imposed inlet flow rate, which equals the Hagen–Poiseuille mean; so errors of opposite sign must balance."""),

    card(C6, "Section 6.7, p. 38", r"""
Why does the velocity error rise again toward the wall at the outlet?""", r"""
Because of local wall and <b>cylindrical-curvature discretisation</b>, the wall ghost-cell treatment and profile sampling — not a physical velocity minimum."""),

    # ------------------------------------------------------------------ Ch 7
    card(C7, "Section 7, p. 39", r"""
Which four numerical ingredients does the conclusion name for the pipe-flow solver?""", r"""
A <b>staggered grid</b>, second-order upwind (LUD) convection, explicit <b>AB2</b> time integration, and an incremental projection method with one direct Poisson solve per step."""),

    card(C7, "Section 7, p. 39", r"""
How well does the velocity at \(z^* = 50\) agree with Hagen–Poiseuille?""", r"""
To within <b>\(\mathcal{O}(10^{-4})\)</b>: the velocity field is essentially fully converged and validated."""),

    card(C7, "Section 7, p. 39", r"""
Which temperature results does the conclusion report as validation?""", r"""
The bulk temperature rises linearly as \(\theta_{\mathrm{bulk}} = 4z^*\) to within <b>0.01 %</b>, and the local Nusselt number falls toward 48/11, within <b>0.3 %</b> at \(z^* = 48.9\)."""),

    card(C7, "Section 7, p. 39", r"""
How does the conclusion explain the remaining difference from the analytical temperature at smaller \(z^*\)?""", r"""
Primarily as the <b>thermal entrance-region shape</b>: the analytical solution is valid only asymptotically, while the final field satisfies the temporal convergence criterion."""),
]
