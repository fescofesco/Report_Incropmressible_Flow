"""Defense flashcards for the pipe-flow report.

Each card is (tag, front, back). Line breaks inside a field are written as '\n'
and converted to <br> by build_deck.py. Run build_deck.py to regenerate the
.apkg (for the Anki apps) and the .tsv (plain text import).
"""

CARDS = [
    # ------------------------------------------------------------------ big picture
    ("01_overview",
     "In one breath: what problem does the report solve, and how?",
     "Laminar flow of an incompressible fluid entering a pipe (L = 50 D) with uniform velocity and temperature; the wall is heated with constant heat flux.\n\n"
     "• Equations: continuity + 2 momentum (r, z) + energy, axisymmetric\n"
     "• Space: finite volumes on a staggered grid, 50 × 250 cells\n"
     "• Time: explicit AB2, marched until nothing changes any more\n"
     "• Pressure: projection (pressure correction) with a direct Poisson solve each step\n"
     "• Check: Hagen–Poiseuille profile and Nu = 48/11"),

    ("01_overview",
     "Which simplifying assumptions does the model rest on? (6)",
     "1. Incompressible, constant density → ∇·u = 0\n"
     "2. Constant properties (μ, λ, c_v) → flow does not feel the temperature (one-way coupling)\n"
     "3. Axisymmetric → no θ-dependence, no swirl, 2-D in (r, z)\n"
     "4. Laminar (Re = 100)\n"
     "5. Newtonian fluid\n"
     "6. Viscous dissipation neglected in the energy equation"),

    ("01_overview",
     "The flow is steady in the end. Why do you solve the unsteady equations?",
     "Time is used as an iteration path (pseudo-transient / time marching): start from a simple initial field and advance until the residuals vanish. The steady state is the limit t → ∞.\n\n"
     "Advantage: every step is cheap and explicit, and the same code could do a real transient. Only the final state is evaluated."),

    ("01_overview",
     "Because properties are constant, how are flow and temperature coupled?",
     "One way only. The velocity field is independent of temperature (no buoyancy, no T-dependent viscosity). The temperature is a passive scalar carried by the known velocity.\n\n"
     "Consequence: the energy equation is linear in θ."),

    ("01_overview",
     "What do Re = 100 and Pr = 5 tell you physically here?",
     "Re = ρ W_in D / μ: inertia vs viscous forces. 100 → safely laminar (transition in a pipe ≈ 2300).\n\n"
     "Pr = μ c_v / λ: momentum diffusivity vs thermal diffusivity. 5 → momentum spreads 5× faster than heat, so the velocity profile develops 5× sooner than the temperature profile (L_h ≈ 5 D, L_t ≈ 25 D)."),

    ("01_overview",
     "Which reference scales make the problem non-dimensional, and why is that useful?",
     "• Length: D\n• Velocity: W_in\n• Pressure: ρ W_in²\n• Time: D / W_in\n• Temperature difference: q_w / (ρ c_v W_in)\n\n"
     "Useful because all the physics collapses into two numbers, Re and Pr; the solution is valid for every pipe/fluid with the same Re and Pr, and the numbers in the code are of order one."),

    ("01_overview",
     "How is the non-dimensional temperature θ defined, and what is the wall condition in terms of θ?",
     "θ = (T − T_in) ρ c_v W_in / q_w  → θ = 0 at the inlet.\n\n"
     "Wall: ∂θ/∂r* = Re·Pr (= 500). The reference scales do not cancel, so it is not 1 — a mistake the report explicitly corrects."),

    # ------------------------------------------------------------------ governing equations
    ("02_equations",
     "Continuity equation: what does it state, physically?",
     "Conservation of mass. For constant density: as much volume flows out of every control volume as flows in → ∇·u = 0.\n\n"
     "It has no time derivative: it is a constraint on the velocity at every instant, not an evolution equation."),

    ("02_equations",
     "Continuity in cylindrical coordinates has a 1/r ∂(r u)/∂r term. Why the r inside and the 1/r outside?",
     "Geometry. The radial flow passes through a cylindrical surface whose area 2πr·Δz grows with r, so the flux is r·u, not u. Dividing by r accounts for the cell volume, which also grows with r.\n\n"
     "Radial outflow + axial outflow = 0."),

    ("02_equations",
     "Read a momentum equation as a sentence. What are its four groups of terms?",
     "(local change) + (convection) = (pressure force) + (viscous force)\n\n"
     "It is Newton's second law per unit mass for a fluid parcel: the momentum stored in a cell changes because the flow carries momentum in/out, pressure pushes, and friction drags."),

    ("02_equations",
     "Momentum equation: what is the term ∂w/∂t?",
     "Local (unsteady) acceleration: rate of change of momentum stored in a fixed control volume. It is zero at steady state — that is exactly the convergence criterion R_vel."),

    ("02_equations",
     "Momentum equation: what do the convective terms, e.g. (1/r) ∂(r u w)/∂r + ∂(w²)/∂z, represent?",
     "Momentum carried by the flow itself: axial momentum w is transported in the radial direction by u and in the axial direction by w.\n\n"
     "They are non-linear (velocity × velocity) — the source of all difficulty in fluid mechanics. Direction matters: information travels with the flow → upwind schemes."),

    ("02_equations",
     "Momentum equation: what does −∂p/∂z do?",
     "Pressure-gradient force per unit mass: fluid is pushed from high to low pressure. In the developed pipe it is the driving force that balances wall friction.\n\n"
     "In incompressible flow only the gradient of p matters, never its absolute level."),

    ("02_equations",
     "Momentum equation: what do the viscous terms (1/Re)·[(1/r) ∂/∂r (r ∂w/∂r) + ∂²w/∂z²] represent?",
     "Diffusion of momentum by internal friction: fast fluid drags slow neighbours along. It smooths velocity differences.\n\n"
     "Mathematically a Laplacian (second derivatives) → no preferred direction → central differences. 1/Re sets its strength."),

    ("02_equations",
     "The radial momentum equation has an extra term −u/r² (the hoop-stress term). Where does it come from?",
     "From the circumferential (hoop) normal stress τ_θθ = 2μ u/r. When fluid moves radially outward, a ring of fluid is stretched in the circumferential direction; that stretching costs a viscous force.\n\n"
     "Pure geometry of cylindrical coordinates — there is no Cartesian counterpart, and it does not appear in the axial equation."),

    ("02_equations",
     "Energy equation term by term: what is each of the three groups?",
     "∂θ/∂t: heat stored in the cell (local change)\n\n"
     "(1/r) ∂(r u θ)/∂r + ∂(w θ)/∂z: convection — heat carried by the flow\n\n"
     "(1/(Re·Pr))·Laplacian(θ): conduction — Fourier's law, heat diffusing from hot to cold\n\n"
     "Missing on purpose: viscous dissipation (frictional heating)."),

    ("02_equations",
     "Why is the diffusion coefficient 1/Re in the momentum equations but 1/(Re·Pr) in the energy equation?",
     "1/Re = ν / (W_in D): non-dimensional momentum diffusivity.\n"
     "1/(Re·Pr) = α / (W_in D): non-dimensional thermal diffusivity (Re·Pr is the Péclet number).\n\n"
     "With Pr = 5 heat diffuses 5× slower than momentum."),

    ("02_equations",
     "What are the Euler equations, and how do they differ from Navier–Stokes?",
     "Euler equations = Navier–Stokes without the viscous terms (inviscid, Re → ∞):\n"
     "(local change) + (convection) = (pressure force).\n\n"
     "Consequences: no friction, so no no-slip condition and no boundary layer; the pipe would keep its plug profile forever. The parabolic profile exists only because of the viscous term."),

    ("02_equations",
     "What does 'conservation form' of the convective term mean, and why use it?",
     "Writing ∂(wθ)/∂z instead of w ∂θ/∂z: the term is the divergence of a flux.\n\n"
     "In a finite-volume method the flux leaving one cell is exactly the flux entering its neighbour, so mass, momentum and energy are conserved to round-off. The two forms are equivalent only if ∇·u = 0."),

    ("02_equations",
     "Name the boundary conditions on the four sides of the domain.",
     "Inlet (z = 0): u = 0, w = 1, θ = 0 (Dirichlet)\n"
     "Wall (r = 0.5): u = w = 0 (no-slip), ∂θ/∂r = Re·Pr (heat flux, Neumann)\n"
     "Centreline (r = 0): u = 0, ∂w/∂r = 0, ∂θ/∂r = 0 (symmetry)\n"
     "Outlet (z = 50): ∂/∂z = 0 for u, w, θ (zero gradient)"),

    ("02_equations",
     "Why is a zero-gradient outlet condition acceptable?",
     "At z = 50 D both the velocity (L_h ≈ 5 D) and nearly the temperature shape (L_t ≈ 25 D) are developed, so quantities no longer change in z in the way the condition assumes. Convection dominates and carries information out, so the outlet has little upstream influence.\n\n"
     "(θ itself still rises linearly; the report notes it as the standard outflow approximation.)"),

    # ------------------------------------------------------------------ grid and FVM
    ("03_grid_fvm",
     "What is the finite volume method, in three steps?",
     "1. Split the domain into control volumes (cells).\n"
     "2. Integrate each equation over a cell; Gauss' theorem turns volume integrals of divergences into fluxes through the cell faces.\n"
     "3. Approximate the face fluxes from the neighbouring cell values.\n\n"
     "Result: a balance 'change in the cell = flux in − flux out' → conservative by construction."),

    ("03_grid_fvm",
     "What is a staggered grid, and why is it used?",
     "The unknowns are stored at different places: p and θ at cell centres, u on the radial faces, w on the axial faces.\n\n"
     "Why: the pressure difference between two neighbouring cells acts directly on the velocity on the face between them. This tight coupling prevents checkerboard pressure oscillations that a collocated grid allows."),

    ("03_grid_fvm",
     "What does MAC stand for?",
     "Marker-and-Cell — the method of Harlow & Welch (1965) that introduced the staggered arrangement. 'MAC grid' is today a synonym for staggered grid."),

    ("03_grid_fvm",
     "What is the checkerboard problem?",
     "On a collocated grid the central pressure gradient at cell i uses p(i+1) − p(i−1) and skips p(i). A pressure field alternating high/low/high/low then produces zero gradient and is invisible to the momentum equation → unphysical pressure oscillations survive.\n\n"
     "The staggered grid uses adjacent pressures p(i) − p(i−1), so it cannot happen."),

    ("03_grid_fvm",
     "What is a ghost cell, and how does it set the wall heat flux?",
     "A fictitious cell outside the domain whose value is chosen so that the usual interior stencil reproduces the boundary condition.\n\n"
     "Wall heat flux: θ_ghost = θ_last + Δr·Re·Pr, so that (θ_ghost − θ_last)/Δr = Re·Pr.\n"
     "No-slip for w: w_ghost = −w_last, so the average on the wall is zero."),

    ("03_grid_fvm",
     "Grid numbers: cells, spacings, number of pressure unknowns?",
     "n_r = 50, n_z = 250 → Δr = 0.01, Δz = 0.2\n"
     "12,500 pressure unknowns\n"
     "Δt = 0.002"),

    # ------------------------------------------------------------------ convection schemes
    ("04_schemes",
     "Why can't the convective terms simply use central differencing?",
     "Central differencing treats both sides of a face equally, but convection carries information only downstream. When convection dominates diffusion (cell Péclet number > 2) it produces unphysical oscillations.\n\n"
     "Here Pe ≈ 20 (momentum) and ≈ 100 (energy) → unusable."),

    ("04_schemes",
     "What is the cell Péclet number?",
     "Pe = |v| Δx / ν: ratio of convective to diffusive transport across one cell.\n\n"
     "Pe < 2: central differencing stays bounded.\nPe ≫ 2: convection dominates → need an upwind-biased scheme."),

    ("04_schemes",
     "First-order upwind: idea, strength, weakness?",
     "Idea: face value = value of the upstream cell.\n"
     "Strength: never oscillates, very robust.\n"
     "Weakness: only first order; its error acts like extra (numerical) diffusion that smears gradients."),

    ("04_schemes",
     "What is LUD (linear upwind differencing), the scheme used in the report?",
     "Second-order upwind: the face value is extrapolated linearly from the TWO upstream cells:\n"
     "φ_face = 3/2 φ_i − 1/2 φ_(i−1)   (flow from i towards i+1)\n\n"
     "Keeps the upstream bias (stable at high Pe) and is second-order accurate."),

    ("04_schemes",
     "What is the price of LUD?",
     "It is not bounded: the extrapolation can overshoot/undershoot near steep gradients (not TVD).\n\n"
     "In the report: a small transient undershoot of θ near the inlet–wall corner. Cure if needed: flux limiters (TVD schemes, e.g. minmod, van Leer) that fall back to first-order upwind where gradients are steep."),

    ("04_schemes",
     "What is a Taylor series, and what is it used for in numerics?",
     "φ(x+h) = φ(x) + h φ'(x) + h²/2 φ''(x) + h³/6 φ'''(x) + …\n\n"
     "The value at a neighbouring point expressed by value and derivatives at a reference point. Insert it into a difference formula and compare with the exact quantity → the leftover terms are the truncation error."),

    ("04_schemes",
     "What does '+ O(Δx³)' mean? Is something neglected?",
     "It is simply the continuation of the Taylor series: all terms not written out, the largest being proportional to Δx³.\n\n"
     "Nothing is dropped by writing it; it records how fast the remainder shrinks: halve Δx → remainder falls by 2³ = 8."),

    ("04_schemes",
     "How do you show that LUD is second order?",
     "Expand φ_i and φ_(i−1) in Taylor series about the face. In the combination 3/2 φ_i − 1/2 φ_(i−1) the first-derivative terms cancel exactly; the first surviving error is ∝ Δx² φ''.\n\n"
     "First-order upwind (φ_face = φ_i) keeps the Δx φ' term → first order."),

    ("04_schemes",
     "What does 'second-order accurate' mean in practice?",
     "The error is proportional to Δx² (or Δt²): halving the step divides the error by 4. A first-order scheme only halves it."),

    ("04_schemes",
     "Why are the diffusive terms discretised with central differences?",
     "Diffusion has no preferred direction (it spreads equally to all sides), so a symmetric stencil is the natural one. By symmetry the odd-order Taylor terms cancel → second order."),

    # ------------------------------------------------------------------ time integration
    ("05_time",
     "What is a forward (explicit) Euler step?",
     "φ_new = φ_old + Δt · F(φ_old)\n\n"
     "Move along the slope at the START of the step, as if it stayed constant. 'Forward': the difference looks forward in time. 'Explicit': the new value follows directly from known values, no equation system.\n\n"
     "Needs one old level, first-order accurate."),

    ("05_time",
     "What is AB2 (Adams–Bashforth 2)?",
     "φ_new = φ_old + Δt · (3/2 F_n − 1/2 F_(n−1))\n\n"
     "The slope is extrapolated linearly from the two latest time levels to the middle of the step. Explicit, second order, and only ONE right-hand-side evaluation per step (the old one is stored)."),

    ("05_time",
     "Why is forward Euler needed in an AB2 code?",
     "AB2 needs F at two time levels. At the very first step there is no previous level, so the first step is one forward-Euler step (start-up). One first-order step does not spoil the second-order accuracy."),

    ("05_time",
     "Why is AB2 second order while Euler is first order?",
     "Euler freezes the slope at t_n; the true average slope over the step differs by O(Δt).\n"
     "3/2 F_n − 1/2 F_(n−1) is the slope extrapolated to t_n + Δt/2, which matches the true average slope up to O(Δt²).\n\n"
     "Local error O(Δt³) per step → global error O(Δt²)."),

    ("05_time",
     "Explicit time stepping: which two stability limits restrict Δt, and what do they mean?",
     "Convective (CFL): |v| Δt / Δx < 1 — the flow must not cross more than one cell per step. Here ≈ 0.01–0.02.\n\n"
     "Viscous: Δt (1/Re)(1/Δr² + 1/Δz²) < 0.5 — diffusion must not reach beyond the neighbour cell per step. Here ≈ 0.2. This one is the binding limit (small Δr)."),

    ("05_time",
     "Explicit vs implicit: why did you choose explicit?",
     "Explicit: each step is just evaluating formulas, simple and cheap, but Δt is limited by stability.\n"
     "Implicit: unconditionally stable, but a large (non-linear) system must be solved each step.\n\n"
     "The assignment asks for an explicit second-order scheme; only the pressure is treated implicitly (Poisson)."),

    # ------------------------------------------------------------------ pressure correction
    ("06_pressure",
     "What is the fundamental difficulty of incompressible flow that the pressure-correction method solves?",
     "There is no equation for the pressure. Momentum equations advance u and w; continuity is only a constraint on the velocity; no equation of state links p to ρ.\n\n"
     "The pressure must be found indirectly: it is whatever makes the velocity divergence-free."),

    ("06_pressure",
     "Name the four steps of one pressure-correction (projection) time step.",
     "1. Predictor: advance velocity with AB2 using the OLD pressure → u*\n"
     "2. Poisson equation: ∇²p' = (∇·u*) / Δt\n"
     "3. Correction: u_new = u* − Δt ∇p'\n"
     "4. Pressure update: p_new = p_old + α_p p'"),

    ("06_pressure",
     "Why must the corrected velocity be divergence-free?",
     "Because ∇·u = 0 IS mass conservation for constant density — the defining assumption of incompressible flow. It must hold at every instant.\n\n"
     "If it failed, every cell would be a spurious source/sink of mass, and (since the equations are in conservation form) also of momentum and heat."),

    ("06_pressure",
     "Derive the pressure Poisson equation in words.",
     "The predictor u* lacks only the change of the pressure gradient, so write\n"
     "u_new = u* − Δt ∇p'.\n"
     "Take the divergence and DEMAND ∇·u_new = 0:\n"
     "∇²p' = ∇·u* / Δt.\n\n"
     "Right-hand side = mass imbalance of the predictor; p' = pressure change that removes it."),

    ("06_pressure",
     "Why is the method called a 'projection'?",
     "Helmholtz decomposition: any vector field = divergence-free part + gradient of a scalar. The correction step subtracts the gradient part of u* and keeps the divergence-free part, i.e. it projects u* onto the space of divergence-free fields.\n\n"
     "A gradient is irrotational, so vorticity is untouched."),

    ("06_pressure",
     "Why is the predictor velocity u* not divergence-free?",
     "It is computed with the old pressure p_n. Convection and diffusion have changed the velocity during the step, and the old pressure field no longer balances them exactly. The mismatch shows up as ∇·u* ≠ 0."),

    ("06_pressure",
     "What does 'incremental' pressure correction mean?",
     "The predictor already contains the old pressure gradient −∇p_n, and the Poisson equation is solved only for the increment p'.\n\n"
     "Advantage: p' is small, and the splitting error is smaller than in the non-incremental form (predictor without any pressure)."),

    ("06_pressure",
     "What is under-relaxation of the pressure (α_p = 0.7)?",
     "Only 70 % of the correction p' is added to the stored pressure: p_new = p_old + 0.7 p'. It damps the pressure update.\n\n"
     "The velocity is still corrected with the full p', so it stays divergence-free. At steady state p' → 0, so the converged solution does not depend on α_p."),

    ("06_pressure",
     "What kind of equation is the Poisson equation, and what does that imply?",
     "Elliptic: every point influences every other point instantly (pressure adjusts everywhere at once, 'infinite speed of sound').\n\n"
     "So it cannot be marched explicitly; a coupled linear system for all 12,500 unknowns must be solved every time step."),

    ("06_pressure",
     "Which boundary conditions does p' get, and why?",
     "Wall, centreline, inlet: Neumann ∂p'/∂n = 0 — the normal velocity is prescribed there and must not be changed by the correction.\n\n"
     "Outlet: Dirichlet p' = 0 — fixes the level. With Neumann everywhere, p' would be defined only up to a constant and the matrix would be singular."),

    ("06_pressure",
     "Why is the continuity residual at ~1e-14 from the very first step, while the velocity residual decays slowly?",
     "The Poisson equation is solved directly (exactly) every step, so each new velocity field is divergence-free to round-off by construction — independent of whether the flow is steady.\n\n"
     "R_vel measures how much the field still changes in time; that needs physical time to die out."),

    # ------------------------------------------------------------------ Poisson solver
    ("07_poisson_solver",
     "Direct vs iterative solver: what is the difference, and which is used?",
     "Direct: a fixed number of operations gives the exact solution (up to round-off) — Gauss elimination, LU, Thomas.\n"
     "Iterative: improve a guess until a tolerance is met — Gauss–Seidel, SOR.\n\n"
     "Used: a direct method, programmed by hand (block Thomas + own LU), as the assignment requires."),

    ("07_poisson_solver",
     "Why is the Poisson matrix block tridiagonal?",
     "Group the unknowns by axial station j (one column of the grid = one block of 50 unknowns). The 5-point stencil links a cell to its radial neighbours (same block) and to stations j−1 and j+1 (adjacent blocks) — nothing else.\n\n"
     "→ 250 block rows; diagonal blocks D_j are themselves tridiagonal, off-diagonal blocks are a_z·I."),

    ("07_poisson_solver",
     "What is the Thomas algorithm (TDMA)?",
     "Gauss elimination specialised to a tridiagonal matrix:\n"
     "1. Forward sweep: eliminate the sub-diagonal, row by row\n"
     "2. Back substitution: solve from the last unknown upwards\n\n"
     "Cost grows only linearly with the number of unknowns. Block Thomas: the same with 50×50 blocks instead of numbers ('divide by the pivot' → 'multiply by the inverse block')."),

    ("07_poisson_solver",
     "What is a Schur complement?",
     "What remains of a diagonal block after the previous block's unknowns have been eliminated:\n"
     "M_j = D_j − S_j · inv(M_(j−1)) · N_(j−1)\n\n"
     "It is the block version of the updated pivot in Gauss elimination (a_jj minus lower·upper / previous pivot)."),

    ("07_poisson_solver",
     "What is an LU decomposition, and what does 'Doolittle' mean?",
     "A = L·U: lower-triangular × upper-triangular. Solving A x = b then needs only two cheap triangular substitutions.\n\n"
     "Doolittle: the variant with ones on the diagonal of L = ordinary Gauss elimination where U is the eliminated matrix and L stores the multipliers. (Crout: ones on U.)"),

    ("07_poisson_solver",
     "What is partial pivoting, and is it needed here?",
     "Before each elimination step, swap rows so that the largest entry of the column is the pivot → no division by small numbers (P·A = L·U).\n\n"
     "Strictly not needed: the Poisson matrix is diagonally dominant, so elimination is stable without it. It is kept so the LU kernel works for any matrix."),

    ("07_poisson_solver",
     "Why is the Poisson operator factorised only once?",
     "The matrix depends only on the grid and the boundary-condition types, which never change in time. Only the right-hand side (∇·u*/Δt) changes.\n\n"
     "So the expensive elimination (inverses of the Schur complements) is done once before the time loop; each step is just one forward and one backward sweep."),

    ("07_poisson_solver",
     "What is a flop, and what do factorisation and solve cost?",
     "Flop = one floating-point operation (+, −, ×, ÷): hardware-independent measure of work.\n\n"
     "Factorisation (once): ~n_z·n_r³ ≈ 3·10⁷ flops, 0.16 s\n"
     "Each solve: ~n_z·n_r² ≈ 1.2·10⁶ flops, 1.8 ms"),

    ("07_poisson_solver",
     "How did you verify the hand-written Poisson solver?",
     "Random right-hand side on the real grid; the same system assembled independently as a sparse matrix and solved with MATLAB's backslash (UMFPACK).\n\n"
     "• Residual of own solver ≈ 1.7·10⁻¹³, same level as the library\n"
     "• Solutions differ by 3·10⁻¹⁰ — below cond(A)·ε ≈ 2.6·10⁻⁸, i.e. as close as the conditioning allows"),

    ("07_poisson_solver",
     "Two solvers agree only to 1e-10 although both residuals are 1e-13. Is one of them wrong?",
     "No. A small residual (backward error) does not guarantee an equally small solution error: the error can be amplified by the condition number, here ≈ 1.2·10⁸.\n\n"
     "Bound: cond(A)·machine epsilon ≈ 2.6·10⁻⁸. The observed 3·10⁻¹⁰ is well inside it."),

    # ------------------------------------------------------------------ analytical & results
    ("08_results",
     "What is the Hagen–Poiseuille profile, and which force balance produces it?",
     "w / W_in = 2 [1 − (2r/D)²]: a parabola, zero at the wall, 2× the mean velocity on the axis.\n\n"
     "Fully developed flow: nothing changes in z, no convection. The constant pressure gradient is balanced exactly by viscous shear."),

    ("08_results",
     "Why does the centreline velocity rise from 1 to 2 along the entrance?",
     "No-slip slows the fluid near the wall (growing boundary layer). The mass flow is fixed, so the core must accelerate to compensate. When the wall layers meet on the axis the profile is parabolic: w_max = 2 W_in.\n\n"
     "During development fluid moves inward: u < 0 — the only region where u ≠ 0."),

    ("08_results",
     "Hydrodynamic and thermal entry length: values and why they differ?",
     "L_h ≈ 0.05 Re D = 5 D\n"
     "L_t ≈ 0.05 Re Pr D = 25 D\n\n"
     "Ratio = Pr = 5: heat diffuses 5× slower than momentum, so the temperature profile needs 5× the distance to develop."),

    ("08_results",
     "What is the bulk (mixing-cup) temperature, and why is θ_bulk = 4z exact from the inlet on?",
     "The flow-weighted average temperature over the cross-section — the temperature you would get by mixing the stream.\n\n"
     "Energy balance on a pipe slice: enthalpy gained = heat through the wall. Heat flux and mass flow are constant → bulk temperature rises linearly. It involves only totals, not the profile shape, so it holds even in the entrance region."),

    ("08_results",
     "What does 'thermally fully developed' mean when the wall keeps heating the fluid?",
     "The temperature still rises along the pipe, but the SHAPE of the radial profile no longer changes: θ − θ_bulk is independent of z. The whole profile just shifts upward at the constant rate ∂θ/∂z = 4."),

    ("08_results",
     "What is the Nusselt number and its value here?",
     "Nu = h D / λ = q_w D / (λ (T_wall − T_bulk)): dimensionless heat transfer coefficient = convective heat transfer relative to pure conduction.\n\n"
     "Fully developed laminar pipe flow with constant wall heat flux: Nu = 48/11 ≈ 4.36, independent of Re and Pr. (Constant wall temperature would give 3.66.)"),

    ("08_results",
     "The simulation gives Nu = 4.455, 4.397, 4.378 at z = 30, 40, 49. Why above 48/11, and falling?",
     "Thermal entrance effect: shortly after L_t ≈ 25 D the heated layer at the wall is still thinner than in the developed state → smaller wall-to-bulk temperature difference → larger Nu.\n\n"
     "It approaches 48/11 from above; +0.3 % at the outlet."),

    ("08_results",
     "What was wrong with the temperature formula on the assignment sheet, and how do you know?",
     "The radial coefficients were doubled (factor 1/2 on Re·Pr missing) and the constant was −3/4 instead of −7/48.\n\n"
     "Evidence: the printed form gives wall gradient 2·Re·Pr (contradicts the stated wall condition), violates θ_bulk = 4z, and yields Nu = 24/11 — half the textbook value. The corrected form satisfies all three and matches the simulation."),

    ("08_results",
     "Why does the analytical temperature profile disagree with the simulation near the inlet? Is that an error?",
     "No. The analytical profile is only valid where the flow is thermally developed. Near the inlet the real profile is flat (θ = 0) with a thin heated layer at the wall; the formula would even give negative centreline temperatures for z < 18.\n\n"
     "Its bulk value is right everywhere, its shape only for large z: 'right integral, wrong shape'."),

    ("08_results",
     "Which residuals define convergence, and what does each measure?",
     "R_cont = max |∇·u|: mass imbalance\n"
     "R_vel = max |u_new − u_old| / Δt: how much the velocity still changes\n"
     "R_θ = max |θ_new − θ_old| / Δt: how much the temperature still changes\n\n"
     "Target 10⁻⁶. They measure steadiness, not the error against the analytical solution."),

    ("08_results",
     "Why did the temperature take ~70,000 steps to converge although the velocity was steady after ~15,000?",
     "The slowest process is heat diffusing across the radius: timescale ≈ Re·Pr·R² ≈ 125 time units, five times longer than for momentum (Pr = 5).\n\n"
     "Velocity: steady at t ≈ 30. Temperature: R_θ < 10⁻⁶ at t ≈ 140."),

    ("08_results",
     "How was the numerical solution validated?",
     "• Velocity at the outlet vs Hagen–Poiseuille: agreement ~10⁻⁴\n"
     "• Global energy balance θ_bulk = 4z: within 0.01 %\n"
     "• Nu → 48/11, +0.3 % at the outlet\n"
     "• Temperature profile approaches the analytical shape for large z\n"
     "• Poisson solver verified against a library solver"),

    ("08_results",
     "Where do the remaining errors come from, and how would you reduce them?",
     "• Spatial truncation error O(Δx²) → refine the grid (a grid-convergence study would quantify it)\n"
     "• Unbounded LUD near steep gradients → flux limiter\n"
     "• Outlet treatment (zero gradient, pressure reference half a cell upstream)\n"
     "• Pipe only 2× the thermal entry length → Nu not yet fully asymptotic\n\n"
     "Time error does not matter at steady state."),

    # ------------------------------------------------------------------ flow charts
    ("09_flowcharts",
     "FLOW CHART: draw the overall algorithm of main.m.",
     "Constants (Re, Pr, grid, Δt)\n↓\nGenerate staggered grid\n↓\nInitialise u, w, p, θ + apply BCs\n↓\nFactorise Poisson operator (once)\n↓\n┌─ TIME LOOP ─────────────\n│ AB2 step (predictor → Poisson → correction → pressure update → temperature)\n│ ↓\n│ Apply BCs\n│ ↓\n│ Residuals R_cont, R_vel, R_θ\n│ ↓\n│ Converged? no → next step\n└──────────────────────\n↓ yes\nPost-processing: profiles, contours, Nu, comparison with analytical"),

    ("09_flowcharts",
     "FLOW CHART: draw one time step in detail.",
     "Known: uⁿ, wⁿ, pⁿ, θⁿ and stored Fⁿ⁻¹\n↓\nEvaluate RHS Fⁿ (LUD convection + central diffusion)\n↓\nPredictor: u* = uⁿ + Δt (3/2 Fⁿ − 1/2 Fⁿ⁻¹ − ∇pⁿ)\n↓\nb = ∇·u* / Δt   (mass imbalance)\n↓\nSolve ∇²p' = b   (forward sweep + back substitution)\n↓\nCorrect: uⁿ⁺¹ = u* − Δt ∇p'   (now ∇·u = 0)\n↓\nPressure: pⁿ⁺¹ = pⁿ + α_p p'\n↓\nTemperature: θⁿ⁺¹ = θⁿ + Δt (3/2 Rⁿ − 1/2 Rⁿ⁻¹)\n↓\nStore Fⁿ for the next step"),

    ("09_flowcharts",
     "FLOW CHART: draw the block Thomas solver — what happens once, what happens every step?",
     "ONCE (before the time loop)\nRadial coefficients e_i, w_i and a_z from the grid\n↓\nM₁ = D₁ (inlet)\n↓\nfor j = 2…n_z−1:  M_j = D_j − a_z² inv(M_(j−1))\n   (factorise with own LU, invert)\n↓\nM_nz = I (outlet, p' = 0)\n↓\nStore all inv(M_j)\n\nEVERY STEP\nb = ∇·u* / Δt\n↓\nForward sweep j = 1→n_z:  y_j = inv(M_j)(b_j − a_z y_(j−1))\n↓\nBack substitution j = n_z→1:  p_j = y_j − a_z inv(M_j) p_(j+1)\n↓\np' — exact, no iteration"),

    ("09_flowcharts",
     "FLOW CHART: from the physical law to a number in the code — which steps lie in between?",
     "Conservation laws (mass, momentum, energy)\n↓\nPDEs in cylindrical coordinates (axisymmetric)\n↓\nNon-dimensionalisation → Re, Pr\n↓\nIntegrate over control volumes (FVM) → face fluxes\n↓\nApproximate face values (LUD) and gradients (central)\n↓\nTime discretisation (AB2)\n↓\nPressure–velocity coupling (projection + Poisson)\n↓\nLinear algebra (block Thomas, LU)\n↓\nMATLAB functions"),

    ("09_flowcharts",
     "FLOW CHART: derive the pressure Poisson equation step by step.",
     "Momentum, discretised in time, split in two:\n↓\n(1) u* = uⁿ + Δt (convection + diffusion − ∇pⁿ)   → not divergence-free\n↓\n(2) uⁿ⁺¹ = u* − Δt ∇p'   → the missing pressure part\n↓\nTake the divergence of (2)\n↓\nImpose continuity: ∇·uⁿ⁺¹ = 0\n↓\n∇²p' = ∇·u* / Δt\n↓\nSolve for p', insert into (2)"),

    ("09_flowcharts",
     "FLOW CHART: how does the velocity profile develop along the pipe (physics, not code)?",
     "Inlet: uniform plug profile, w = 1\n↓\nNo-slip at the wall → thin layer of slow fluid\n↓\nViscous diffusion thickens the layer inward\n↓\nMass conservation: core accelerates, fluid drifts inward (u < 0)\n↓\nLayers meet at the axis (z ≈ 5 D)\n↓\nParabola, w_max = 2: pressure gradient balances wall shear, u = 0"),

    ("09_flowcharts",
     "FLOW CHART: how does the temperature field develop along the pipe?",
     "Inlet: θ = 0 everywhere\n↓\nWall heat flux heats the cells next to the wall\n↓\nConduction carries heat inward, convection carries it downstream\n↓\nThermal layer grows; core still at inlet temperature\n↓\nLayer reaches the axis (z ≈ 25 D)\n↓\nDeveloped: profile shape fixed, whole profile rises linearly (∂θ/∂z = 4), Nu → 48/11"),
]
