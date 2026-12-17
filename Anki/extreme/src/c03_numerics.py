from _common import card, img

C3 = "Ch03-Numerical-Solution"
S31 = "Section 3.1, p. 13"

CARDS = [
    # ------------------------------------------------------------------ 3.1 grid
    card(C3, S31, r"""
What is the non-dimensional computational domain of the pipe-flow solver?""", r"""
\(\Omega = \{(r, z) : 0 \le r \le 0.5,\; 0 \le z \le 50\}\) — one <b>half-plane</b> from the axis to the wall, over the full pipe length (axisymmetry)."""),

    card(C3, S31, r"""
What is a staggered grid?""", r"""
A grid on which the unknowns are <b>not all stored at the same points</b>: pressure and temperature live at the cell centres, while each velocity component is shifted by half a cell onto the cell faces it crosses."""),

    card(C3, S31, r"""
What does the abbreviation MAC (as in "MAC grid") stand for?""", r"""
<b>Marker-and-Cell</b> — the method in which the staggered arrangement was first introduced. "MAC grid" is now a synonym for the staggered grid itself."""),

    card(C3, S31, r"""
Who introduced the Marker-and-Cell (MAC) method, and for what kind of flow?""", r"""
Harlow and Welch (1965), for incompressible <b>free-surface</b> flow."""),

    card(C3, S31, r"""
Why does a staggered grid couple pressure and velocity tightly?""", r"""
The pressure difference between two <b>neighbouring cell centres</b> acts directly on the velocity stored on the <b>face between them</b>, so every velocity feels the adjacent pressures."""),

    card(C3, S31, r"""
What is a collocated grid?""", r"""
A grid on which <b>all variables</b> (pressure and both velocity components) are stored at the <b>same points</b>, usually the cell centres."""),

    card(C3, S31, r"""
Which spurious pressure field does a staggered grid rule out?""", r"""
The <b>checkerboard</b> pressure field — an oscillating high/low pattern that a collocated grid admits because its central pressure gradient skips the cell's own value."""),

    card(C3, S31, r"""
Where are pressure and temperature stored on the staggered pipe-flow grid?""", r"""
At the <b>cell centres</b> \((r_{c,i}, z_{c,j})\)."""),

    card(C3, S31, r"""
Where is the radial velocity \(u\) stored on the staggered pipe-flow grid?""", r"""
On the <b>radial faces</b> \((r_{f,i}, z_{c,j})\) — the faces at constant \(r\) that a radial flow crosses."""),

    card(C3, S31, r"""
Where is the axial velocity \(w\) stored on the staggered pipe-flow grid?""", r"""
On the <b>axial faces</b> \((r_{c,i}, z_{f,j})\) — the faces at constant \(z\) that an axial flow crosses."""),

    card(C3, S31, r"""
How many cells does the pipe-flow grid have in each direction?""", r"""
\(n_r = 50\) cells <b>radially</b> and \(n_z = 250\) cells <b>axially</b> — 12,500 cells in total."""),

    card(C3, S31, r"""
What is the radial grid spacing \(\Delta r\) of the pipe-flow grid?""", r"""
\(\Delta r = 0.5/n_r = 0.5/50 = 0.01\) — <b>one hundredth</b> of a diameter."""),

    card(C3, S31, r"""
What is the axial grid spacing \(\Delta z\) of the pipe-flow grid?""", r"""
\(\Delta z = 50/n_z = 50/250 = 0.2\) — <b>20 times coarser</b> than \(\Delta r\)."""),

    card(C3, S31, r"""
In the drawing of one staggered control volume, why is the cell shown swept through a finite angle \(\Delta\theta\)?""", r"""
Only to convey the <b>3-D cylindrical shape</b> of the \(r\)-faces: the outer face at \(r_{i+1}\) sweeps further than the inner face, since arc length \(= r\,\Delta\theta\). The problem itself has no \(\theta\)-dependence.""" + img("Ch03_Fig_02.png")),

    card(C3, S31, r"""
On the staggered control volume \((i,j)\), which velocity values bound the cell?""", r"""
\(u_{i,j}\) on the inner and \(u_{i+1,j}\) on the outer <b>\(r\)-face</b>; \(w_{i,j}\) on the upstream and \(w_{i,j+1}\) on the downstream <b>\(z\)-face</b>; \(p_{i,j}, \theta_{i,j}\) at the centre.""" + img("Ch03_Fig_02.png")),

    # ------------------------------------------------------------------ 3.2 FVM
    card(C3, "Section 3.2, p. 14", r"""
What is the finite volume method (FVM)?""", r"""
The governing equations are <b>integrated over each control volume</b>; the volume integrals of divergence terms become <b>surface fluxes</b> through the control-volume faces."""),

    card(C3, "Section 3.2, p. 14", r"""
Which theorem converts the volume integrals of the finite volume method into face fluxes?""", r"""
<b>Gauss' divergence theorem</b>: \(\int_V \nabla\cdot\mathbf{F}\,\mathrm{d}V = \oint_S \mathbf{F}\cdot\mathbf{n}\,\mathrm{d}S\)."""),

    card(C3, "Section 3.2.1, p. 14", r"""
What is the discrete continuity equation at scalar cell \((i,j)\) of the staggered pipe-flow grid?""", r"""
\[\frac{r_{i+\frac12}\,u_{i+1,j} - r_{i-\frac12}\,u_{i,j}}{r_{c,i}\,\Delta r} + \frac{w_{i,j+1} - w_{i,j}}{\Delta z} = 0\]
\(r_{i\pm\frac12}\): face radii, \(r_{c,i}\): centre radius. Net <b>volume outflow</b> of the cell is zero."""),

    card(C3, "Section 3.2.1, p. 14", r"""
Why does the discrete continuity equation multiply the radial face velocities by the face radii \(r_{i\pm\frac12}\)?""", r"""
Because the radial flux through a cylindrical face is proportional to its <b>area</b> \(\propto r\); it is the discrete form of \(\frac{1}{r}\partial(r u)/\partial r\)."""),

    # ------------------------------------------------------------------ convective scheme
    card(C3, "Section 3.2.2, p. 14", r"""
Why must face values be interpolated in the finite volume method?""", r"""
The transported quantity \(\phi\) (\(w\), \(u\) or \(\theta\)) is stored at cell <b>centres</b>, but the convective flux \(F = v\,\phi\) is needed at the cell <b>faces</b>, which lie between two centres."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is a convective scheme in the finite volume method?""", r"""
The <b>rule for interpolating the face value</b> \(\phi_{\mathrm{face}}\) of the transported quantity from neighbouring cell values."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is the central-differencing face value?""", r"""
The <b>average of the two neighbours</b>: \(\phi_{\mathrm{face}} = \tfrac12(\phi_i + \phi_{i+1})\). It is second-order accurate."""),

    card(C3, "Section 3.2.2, p. 14", r"""
Why is central differencing physically inappropriate for strongly convective transport?""", r"""
It treats both sides of the face equally, but convection is <b>directional</b>: information is carried with the flow, so the value arriving at a face comes from the <b>upstream</b> side."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What goes wrong when central differencing is used for convection-dominated transport?""", r"""
It produces <b>non-physical oscillations</b> — over- and undershoots of the transported quantity."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is the cell Péclet number?""", r"""
\[\mathrm{Pe} = \frac{|v|\,\Delta x}{\nu_{\mathrm{eff}}}\]
the ratio of <b>convective to diffusive</b> transport across one cell. \(v\): velocity, \(\Delta x\): cell size, \(\nu_{\mathrm{eff}}\): effective diffusivity."""),

    card(C3, "Section 3.2.2, p. 14", r"""
Below which cell Péclet number does central differencing remain bounded?""", r"""
\(\mathrm{Pe} \lt 2\)."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is the axial cell Péclet number of the momentum equation on the pipe-flow grid?""", r"""
\(\mathrm{Pe}_z = |w|\,\Delta z\,\mathrm{Re} = 1 \times 0.2 \times 100 = \mathbf{20} \gg 2\) (based on the mean velocity \(|w| = 1\))."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is the axial cell Péclet number of the energy equation on the pipe-flow grid?""", r"""
\(\mathrm{Pe}_\theta = |w|\,\Delta z\,\mathrm{Re}\,\mathrm{Pr} = \mathbf{100}\) — five times the momentum value, because heat diffuses more slowly."""),

    card(C3, "Section 3.2.2, p. 14", r"""
How large do the axial cell Péclet numbers become on the centreline of the developed flow?""", r"""
They <b>double</b> to 40 (momentum) and 200 (energy), since \(w \approx 2\) there."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is an upwind scheme?""", r"""
A convective scheme that takes the face value from the side <b>the flow comes from</b>, decided by the sign of the transporting velocity at the face."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is the first-order upwind face value?""", r"""
\(\phi_{\mathrm{face}} = \phi_i\) if \(v_{\mathrm{face}} \gt 0\) (flow from \(i\) towards \(i+1\)), otherwise \(\phi_{\mathrm{face}} = \phi_{i+1}\): simply the <b>upstream cell value</b>."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is the strength of first-order upwind differencing?""", r"""
It is very <b>robust</b> and does not oscillate."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is the weakness of first-order upwind differencing?""", r"""
It is only first-order accurate and introduces artificial <b>numerical diffusion</b> that smears gradients."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is linear upwind differencing (LUD)?""", r"""
The <b>second-order upwind</b> scheme used in the report: the face value is <b>linearly extrapolated</b> from the two upstream cells."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is the LUD face value when the face velocity is positive?""", r"""
\(\phi_{\mathrm{face}} = \tfrac32\phi_i - \tfrac12\phi_{i-1}\) — extrapolation from the <b>low-index</b> (upstream) side. The face lies between cells \(i\) and \(i+1\)."""),

    card(C3, "Section 3.2.2, p. 14", r"""
What is the LUD face value when the face velocity is negative?""", r"""
\(\phi_{\mathrm{face}} = \tfrac32\phi_{i+1} - \tfrac12\phi_{i+2}\) — extrapolation from the <b>high-index</b> (upstream) side."""),

    card(C3, "Section 3.2.2, p. 15", r"""
How does the LUD face value relate to the first-order upwind value?""", r"""
Dropping the <b>linear-extrapolation term</b> \(\tfrac12(\phi_i - \phi_{i-1})\) from \(\tfrac32\phi_i - \tfrac12\phi_{i-1}\) leaves \(\phi_i\), the first-order upwind value."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Which MATLAB function implements the LUD face value?""", r"""
In <b><code>upwind2_face.m</code></b>, called by all three right-hand-side functions <code>compute_rhs_w.m</code>, <code>compute_rhs_u.m</code> and <code>compute_rhs_T.m</code>."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Why was LUD chosen for the convective terms of the pipe-flow solver?""", r"""
It keeps the <b>upstream bias</b> needed for stability at \(\mathrm{Pe} \gg 2\), while being formally <b>second-order</b> accurate on smooth solutions, as the assignment requires."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Which scheme discretises the diffusive terms of the pipe-flow solver?""", r"""
With second-order <b>central differencing</b>, because diffusion has no preferred direction."""),

    card(C3, "Section 3.2.2, p. 15", r"""
What is the trade-off of LUD despite its second-order accuracy?""", r"""
It is <b>not bounded</b>: the unlimited extrapolation can over- or undershoot near sharp transients, boundaries or under-resolved gradients — it is not monotone or TVD everywhere."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Where does the unboundedness of LUD show up in the pipe-flow simulation?""", r"""
As a small, localised, <b>transient undershoot of \(\theta\)</b> near the inlet–wall corner during the first time steps."""),

    card(C3, "Section 3.2.2, p. 15", r"""
How would the LUD undershoot change on a coarser grid?""", r"""
It would be <b>larger</b>, because the gradients would be less resolved."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Which bounded alternatives to LUD does the report name?""", r"""
<b>TVD schemes with flux limiters</b> (e.g. minmod or van Leer), which blend LUD with first-order upwind wherever the solution gradient is steep."""),

    card(C3, "Section 3.2.2, p. 15", r"""
What does the abbreviation TVD mean?""", r"""
<b>Total variation diminishing</b>: a scheme that cannot create new over- or undershoots (local extrema) in the solution."""),

    # ------------------------------------------------------------------ Taylor
    card(C3, "Section 3.2.2, p. 15", r"""
What is the Taylor series of \(\phi(x + h)\) about \(x\)?""", r"""
\[\phi(x+h) = \phi(x) + h\,\phi'(x) + \frac{h^2}{2}\phi''(x) + \frac{h^3}{6}\phi'''(x) + \dots\]
The value at a <b>neighbouring point</b> expressed through the value and derivatives at the reference point."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Why is the Taylor series the tool for analysing a difference formula?""", r"""
Replacing the discrete values by their expansions and comparing <b>term by term</b> with the exact quantity shows which terms the formula fails to reproduce — its <b>truncation error</b>."""),

    card(C3, "Section 3.2.2, p. 15", r"""
What does the symbol \(\mathcal{O}(h^3)\) stand for at the end of a Taylor expansion?""", r"""
<b>All the terms not written out</b> — the continuation of the series — the largest of which is proportional to \(h^3\). Nothing is neglected by writing it."""),

    card(C3, "Section 3.2.2, p. 15", r"""
By what factor does an \(\mathcal{O}(h^3)\) remainder shrink when \(h\) is halved?""", r"""
By \(2^3 = \mathbf{8}\)."""),

    card(C3, "Section 3.2.2, p. 15", r"""
How is the order of accuracy of a scheme defined via the Taylor series?""", r"""
It is the power of \(h\) in the <b>first term the scheme fails to reproduce</b> (the leading truncation error)."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Expanded about the face \(x_f\) (spacing \(\Delta x\), \(x_i = x_f - \tfrac12\Delta x\)), what is the Taylor series of \(\phi_i\)?""", r"""
\[\phi_i = \phi_f - \tfrac12\Delta x\,\phi_f' + \tfrac18\Delta x^2\,\phi_f'' + \mathcal{O}(\Delta x^3)\]
with \(h = -\tfrac12\Delta x\); \(\phi_f\): exact <b>face value</b>."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Expanded about the face \(x_f\) (\(x_{i-1} = x_f - \tfrac32\Delta x\)), what is the Taylor series of \(\phi_{i-1}\)?""", r"""
\[\phi_{i-1} = \phi_f - \tfrac32\Delta x\,\phi_f' + \tfrac98\Delta x^2\,\phi_f'' + \mathcal{O}(\Delta x^3)\]
with \(h = -\tfrac32\Delta x\), so \(h^2/2 = \tfrac{9}{8}\Delta x^2\)."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Why is first-order upwind (\(\phi_{\mathrm{face}} = \phi_i\)) only first-order accurate?""", r"""
Its expansion \(\phi_i = \phi_f - \tfrac12\Delta x\,\phi_f' + \dots\) <b>retains the \(\Delta x\,\phi_f'\) term</b>, so the error is \(\mathcal{O}(\Delta x)\)."""),

    card(C3, "Section 3.2.2, p. 15", r"""
Show that the first-derivative error cancels in the LUD combination \(\tfrac32\phi_i - \tfrac12\phi_{i-1}\).""", r"""
Collecting the \(\Delta x\,\phi_f'\) terms: \(-\tfrac32\cdot\tfrac12\Delta x + \tfrac12\cdot\tfrac32\Delta x = \mathbf{0}\). The \(\phi_f\) terms give \(\tfrac32 - \tfrac12 = 1\), so the face value is reproduced exactly to first order."""),

    card(C3, "Section 3.2.2, p. 15", r"""
What is the leading truncation error of the LUD face value?""", r"""
\(\phi_{\mathrm{face}} = \phi_f - \tfrac38\Delta x^2\,\phi_f'' + \mathcal{O}(\Delta x^3)\) — <b>\(\mathcal{O}(\Delta x^2)\)</b>, so LUD is second order. (From \(\tfrac32\cdot\tfrac18 - \tfrac12\cdot\tfrac98 = -\tfrac38\).)"""),

    card(C3, "Section 3.2.2, p. 15", r"""
Why is the central-difference diffusion operator second-order accurate?""", r"""
Expanding \(\phi_{i\pm1}\) about \(x_i\) and summing, the <b>odd-order terms</b> (\(\Delta x\), \(\Delta x^3\)) cancel by symmetry, leaving
\[\frac{\phi_{i+1} - 2\phi_i + \phi_{i-1}}{\Delta x^2} = \phi_i'' + \tfrac{1}{12}\Delta x^2\,\phi_i'''' + \mathcal{O}(\Delta x^4).\]"""),

    # ------------------------------------------------------------------ 3.2.3 temperature
    card(C3, "Section 3.2.3, p. 15", r"""
How is the temperature of one scalar cell advanced in the finite volume method?""", r"""
\(\theta_{i,j}\) is stored at the cell centre and changes by the net <b>convective and diffusive flux through the four faces</b> of that control volume."""),

    card(C3, "Section 3.2.3, p. 15", r"""
What is the semi-discrete cell balance for the temperature \(\theta_{i,j}\)?""", r"""
\[\frac{\mathrm{d}\theta_{i,j}}{\mathrm{d}t} = -\frac{(r u\theta)_e - (r u\theta)_w}{r_{c,i}\Delta r} - \frac{(w\theta)_n - (w\theta)_s}{\Delta z} + \frac{1}{\mathrm{Re}\,\mathrm{Pr}}\left[\frac{r_{i+\frac12}\theta_r|_e - r_{i-\frac12}\theta_r|_w}{r_{c,i}\Delta r} + \frac{\theta_z|_n - \theta_z|_s}{\Delta z}\right]\]
\(e,w\): outer/inner radial faces; \(n,s\): downstream/upstream axial faces; \(\theta_r, \theta_z\): face gradients. <b>Convection out</b> minus in, plus diffusion."""),

    card(C3, "Section 3.2.3, p. 15", r"""
In the temperature cell balance, how are the convective face temperatures and the diffusive face gradients obtained?""", r"""
Convective face temperatures with the <b>LUD</b> formula; diffusive face gradients with <b>central differences</b>."""),

    card(C3, "Section 3.2.3, p. 16", r"""
Through which ghost value does the wall face receive the prescribed heat flux in the temperature equation?""", r"""
\(\theta_g = \theta_{i,j} + \Delta r\,\mathrm{Re}\,\mathrm{Pr}\) for the wall-adjacent cell, so the central wall gradient equals <b>\(\mathrm{Re}\,\mathrm{Pr}\)</b>."""),

    card(C3, "Section 3.2.3, p. 16", r"""
How does the cellwise AB2 update of the temperature read?""", r"""
\[\theta_{i,j}^{n+1} = \theta_{i,j}^n + \Delta t\left(\tfrac32 R_{\theta,i,j}^n - \tfrac12 R_{\theta,i,j}^{n-1}\right)\]
\(R_\theta\): cellwise right-hand side (convection + diffusion), <b>stored</b> from the previous step."""),

    card(C3, "Section 3.2.3, p. 16", r"""
How is the very first temperature step taken, before a previous right-hand side exists?""", r"""
With a <b>forward-Euler</b> start-up step: \(\theta^{n+1} = \theta^n + \Delta t\,R_\theta^n\)."""),

    card(C3, "Section 3.2.3, p. 16", r"""
In which order do the cells of the pipe heat up?""", r"""
Heat first enters the <b>cells adjacent to the wall</b>, then spreads radially inward and downstream."""),

    card(C3, "Section 3.2.3, p. 16", r"""
Why do the centreline and downstream cells heat up later than the wall cells?""", r"""
They do not receive heat directly from the wall; it reaches them only through <b>radial diffusion</b> and <b>axial advection</b>."""),

    # ------------------------------------------------------------------ 3.2.4 axial momentum
    card(C3, "Section 3.2.4, p. 16", r"""
Which region does the control volume of the axial velocity \(w_{i,j}\) span?""", r"""
\([r_{f,i}, r_{f,i+1}] \times [z_{c,j-1}, z_{c,j}]\): radially one cell, axially from one <b>pressure node to the next</b> — it is centred on the axial face \(z_{f,j}\)."""),

    card(C3, "Section 3.2.4, p. 16", r"""
What is the AB2 predictor for the axial velocity \(w^*_{i,j}\)?""", r"""
\[w^*_{i,j} = w^n_{i,j} + \Delta t\left[\tfrac32F^n_{w,i,j} - \tfrac12F^{n-1}_{w,i,j} - \frac{p^n_{i,j} - p^n_{i,j-1}}{\Delta z}\right]\]
\(F_w\): convection + diffusion; the <b>known old pressure gradient</b> is included."""),

    card(C3, "Section 3.2.4, p. 16", r"""
Of which four terms is the axial-momentum right-hand side \(F_w\) composed?""", r"""
\(F_w = -C_r^w - C_z^w + D_r^w + D_z^w\): minus the radial and axial <b>convective</b> terms, plus the radial and axial <b>diffusive</b> terms."""),

    card(C3, "Section 3.2.4, p. 16", r"""
How is the radial convective term \(C_r^w\) of the axial momentum discretised?""", r"""
\[C_r^w = \frac{r_{i+\frac12}\,u_E\,w_{E,\mathrm{up}} - r_{i-\frac12}\,u_I\,w_{I,\mathrm{up}}}{r_{c,i}\,\Delta r}\]
\(u_E, u_I\): radial velocity on the outer/inner face; \(w_{\mathrm{up}}\): <b>LUD upwind</b> face value of \(w\)."""),

    card(C3, "Section 3.2.4, p. 16", r"""
How is the axial convective term \(C_z^w\) of the axial momentum discretised?""", r"""
\[C_z^w = \frac{\bar w_N\,w_{N,\mathrm{up}} - \bar w_S\,w_{S,\mathrm{up}}}{\Delta z}\]
\(\bar w_{N,S}\): <b>averaged</b> transport velocity at the north/south face; \(w_{\mathrm{up}}\): LUD face value."""),

    card(C3, "Section 3.2.4, p. 16", r"""
How is the radial diffusive term \(D_r^w\) of the axial momentum discretised?""", r"""
\[D_r^w = \frac{1}{\mathrm{Re}}\,\frac{r_{i+\frac12}(w_{i+1,j} - w_{i,j}) - r_{i-\frac12}(w_{i,j} - w_{i-1,j})}{r_{c,i}\,\Delta r^2}\]
the central, <b>radius-weighted</b> form of \(\frac{1}{r}\frac{\partial}{\partial r}(r\frac{\partial w}{\partial r})\)."""),

    card(C3, "Section 3.2.4, p. 16", r"""
How is the axial diffusive term \(D_z^w\) of the axial momentum discretised?""", r"""
\[D_z^w = \frac{1}{\mathrm{Re}}\,\frac{w_{i,j+1} - 2w_{i,j} + w_{i,j-1}}{\Delta z^2}\]
the standard <b>three-point central</b> second difference."""),

    card(C3, "Section 3.2.4, p. 16", r"""
How is the radial momentum equation discretised relative to the axial one?""", r"""
<b>Analogously</b>, at the \(u\)-face control volumes, with the additional \(-u/r^2\) hoop term in its diffusion."""),

    # ------------------------------------------------------------------ 3.3 time
    card(C3, "Section 3.3, p. 16", r"""
What is the Adams–Bashforth 2 (AB2) update for a quantity \(\phi\) with spatial operator \(F\)?""", r"""
\[\phi^{n+1} = \phi^n + \Delta t\left(\tfrac32 F^n - \tfrac12 F^{n-1}\right)\]
<b>Explicit</b>, using the right-hand side at the two most recent time levels."""),

    card(C3, "Section 3.3, p. 16", r"""
What does the AB2 combination \(\tfrac32 F^n - \tfrac12 F^{n-1}\) represent?""", r"""
A <b>linear extrapolation</b> of the slope from the two most recent levels to the <b>middle of the step</b>, \(t^n + \tfrac12\Delta t\)."""),

    card(C3, "Section 3.3, p. 16", r"""
Why does the first time step of the AB2 solver use forward Euler?""", r"""
AB2 needs \(F^{n-1}\), which <b>does not exist yet</b> at the first step; one forward-Euler step starts the multistep history."""),

    card(C3, "Section 3.3, p. 17", r"""
What is the forward (explicit) Euler time step?""", r"""
\[\phi^{n+1} = \phi^n + \Delta t\,F^n\]
The time derivative is replaced by \((\phi^{n+1} - \phi^n)/\Delta t\) and the right-hand side is evaluated at the <b>old</b> level: the solution moves along the slope it has at the <b>start</b> of the step."""),

    card(C3, "Section 3.3, p. 17", r"""
In "forward Euler", what does the word "forward" refer to?""", r"""
To the time difference looking <b>forward</b> from \(t^n\): \((\phi^{n+1} - \phi^n)/\Delta t\)."""),

    card(C3, "Section 3.3, p. 17", r"""
What makes a time-stepping scheme "explicit"?""", r"""
The new value \(\phi^{n+1}\) follows <b>directly from known values</b>, without solving a system of equations."""),

    card(C3, "Section 3.3, p. 17", r"""
What order of accuracy does forward Euler have?""", r"""
First order in time: the <b>global error</b> scales linearly with \(\Delta t\)."""),

    card(C3, "Section 3.3, p. 17", r"""
Which data does the AB2 solver carry from one time step to the next?""", r"""
The current momentum and temperature right-hand-side arrays are stored for the next step. One step needs <b>one RHS evaluation</b> and <b>one Poisson solve</b>."""),

    card(C3, "Section 3.3, p. 17", r"""
Why is forward Euler only first-order accurate?""", r"""
It freezes the slope at \(t^n\), which differs from the true average slope over the step by \(\mathcal{O}(\Delta t)\). Local error \(\mathcal{O}(\Delta t^2)\) per step accumulates over \(\mathcal{O}(1/\Delta t)\) steps to a <b>global error \(\mathcal{O}(\Delta t)\)</b>."""),

    card(C3, "Section 3.3, p. 17", r"""
What is the Taylor expansion of \(F^{n-1}\) used to analyse AB2?""", r"""
\[F^{n-1} = F(t^n - \Delta t) = F^n - \Delta t\,\dot F^n + \tfrac12\Delta t^2\,\ddot F^n + \mathcal{O}(\Delta t^3)\]
Dots: <b>time derivatives</b> at \(t^n\)."""),

    card(C3, "Section 3.3, p. 17", r"""
What does the AB2 slope \(\tfrac32 F^n - \tfrac12 F^{n-1}\) expand to?""", r"""
\[F^n + \tfrac12\Delta t\,\dot F^n - \tfrac14\Delta t^2\,\ddot F^n + \mathcal{O}(\Delta t^3)\]
which matches the <b>true average slope</b> \(F^n + \tfrac12\Delta t\,\dot F^n + \mathcal{O}(\Delta t^2)\) through the \(\Delta t\) term."""),

    card(C3, "Section 3.3, p. 17", r"""
Why is AB2 second-order accurate in time?""", r"""
Its slope error is \(\mathcal{O}(\Delta t^2)\) (Euler: \(\mathcal{O}(1)\)); times \(\Delta t\) gives local error \(\mathcal{O}(\Delta t^3)\), accumulated over \(\mathcal{O}(1/\Delta t)\) steps to a <b>global error \(\mathcal{O}(\Delta t^2)\)</b>."""),

    card(C3, "Section 3.3, p. 17", r"""
Why does the pressure-Poisson solve add no error beyond machine precision to the time step?""", r"""
It is solved <b>directly</b> at every step — there is no iterative truncation."""),

    card(C3, "Section 3.3, p. 17", r"""
Of which order is the overall pipe-flow scheme in space and in time?""", r"""
<b>Second order in both</b>: \(\mathcal{O}(\Delta x^2)\) spatial operators and AB2 in time, as the assignment requires."""),

    card(C3, "Section 3.3, p. 17", r"""
Which time integrator advances the temperature equation?""", r"""
The <b>same AB2</b> extrapolation of its convection–diffusion operator as the momentum equations."""),

    card(C3, "Section 3.3, p. 17", r"""
Which time step does the pipe-flow solver use?""", r"""
\(\Delta t = 0.002\), in units of the <b>convective time</b> \(D/W_{\mathrm{in}}\)."""),

    card(C3, "Section 3.3, p. 17", r"""
What is the convective CFL number of the pipe-flow solver?""", r"""
\(\Delta t/\Delta z = 0.01 \ll 1\) (based on \(|w| = 1\)): the flow must cross <b>less than one cell</b> per step."""),

    card(C3, "Section 3.3, p. 17", r"""
What is the viscous stability number of the pipe-flow solver?""", r"""
\[\Delta t\,\frac{1}{\mathrm{Re}}\left(\frac{1}{\Delta r^2} + \frac{1}{\Delta z^2}\right) \approx 0.2 \lt 0.5\]
Diffusion must not reach beyond the neighbouring cell in one step. This is the <b>binding limit</b>, because \(\Delta r\) is small."""),

    # ------------------------------------------------------------------ 3.4 projection
    card(C3, "Section 3.4, p. 17", r"""
What does "segregated approach" mean for the pipe-flow solver?""", r"""
Velocity and pressure are <b>not solved together</b> in one coupled system; each time step updates them in <b>separate sub-steps</b> (predictor, Poisson, correction)."""),

    card(C3, "Section 3.4, p. 17", r"""
What is the predictor step of the pressure-correction method?""", r"""
\[\mathbf{u}^* = \mathbf{u}^n + \Delta t\left[\tfrac32F^n - \tfrac12F^{n-1} - \nabla p^n\right]\]
AB2-extrapolated convection + diffusion with the <b>known old pressure gradient</b>."""),

    card(C3, "Section 3.4, p. 17", r"""
What is the pressure Poisson equation solved in each time step?""", r"""
\[\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial p'}{\partial r}\right) + \frac{\partial^2 p'}{\partial z^2} = \frac{1}{\Delta t}\left[\frac{1}{r}\frac{\partial (r u^*)}{\partial r} + \frac{\partial w^*}{\partial z}\right]\]
for the <b>pressure correction</b> \(p'\) that makes the corrected velocity divergence-free."""),

    card(C3, "Section 3.4, p. 17", r"""
What is the discretised left-hand side of the pressure Poisson equation at cell \((i,j)\)?""", r"""
\[\frac{r_{i+\frac12}(p'_{i+1,j} - p'_{i,j}) - r_{i-\frac12}(p'_{i,j} - p'_{i-1,j})}{r_{c,i}\,\Delta r^2} + \frac{p'_{i,j+1} - 2p'_{i,j} + p'_{i,j-1}}{\Delta z^2} = b_{i,j}\]
a <b>five-point</b> stencil; \(b_{i,j}\): discrete divergence of \(\mathbf{u}^*\) over \(\Delta t\)."""),

    card(C3, "Section 3.4, p. 18", r"""
How is the radial velocity corrected after the Poisson solve?""", r"""
\[u^{n+1}_{i,j} = u^*_{i,j} - \Delta t\,\frac{p'_{i,j} - p'_{i-1,j}}{\Delta r}\]
using the pressure-correction difference across the <b>face</b>."""),

    card(C3, "Section 3.4, p. 18", r"""
How is the axial velocity corrected after the Poisson solve?""", r"""
\[w^{n+1}_{i,j} = w^*_{i,j} - \Delta t\,\frac{p'_{i,j} - p'_{i,j-1}}{\Delta z}\]
the <b>staggering</b> puts the two pressures on either side of the \(w\)-face."""),

    card(C3, "Section 3.4, p. 18", r"""
How is the pressure updated after each correction?""", r"""
\(p^{n+1} = p^n + \alpha_p\,p'\) with <b>\(\alpha_p = 0.7\)</b> (under-relaxation)."""),

    card(C3, "Section 3.4, p. 18", r"""
What is pressure under-relaxation?""", r"""
Adding only the <b>fraction \(\alpha_p\)</b> (here 0.7) of the computed correction \(p'\) to the stored pressure, which damps the pressure update. At steady state \(p' \to 0\), so the converged solution does not depend on \(\alpha_p\)."""),

    card(C3, "Section 3.4, p. 18", r"""
Why must the corrected velocity be divergence-free?""", r"""
Because \(\nabla\cdot\mathbf{u} = 0\) <b>is mass conservation</b> for a fluid of constant density — the defining assumption of incompressible flow: as much volume leaves every control volume as enters it."""),

    card(C3, "Section 3.4, p. 18", r"""
In what way does the continuity equation differ in nature from the momentum and energy equations?""", r"""
It contains <b>no time derivative</b>: it is a <b>constraint</b> the velocity must satisfy at every instant, not an equation that advances something in time."""),

    card(C3, "Section 3.4, p. 18", r"""
Why is there no evolution equation for the pressure in incompressible flow?""", r"""
There is <b>no equation of state</b> linking \(p\) to \(\rho\) (density is constant), and \(p\) appears only through its <b>gradient</b> in the momentum equations."""),

    card(C3, "Section 3.4, p. 18", r"""
What role does the pressure play in incompressible flow?""", r"""
It is not a thermodynamic variable: at every instant it takes exactly the value that keeps the velocity field <b>divergence-free</b>. It acts like a Lagrange multiplier for the continuity constraint."""),

    card(C3, "Section 3.4, p. 18", r"""
Why is the predictor velocity \(\mathbf{u}^*\) generally not divergence-free?""", r"""
It is built with the <b>old pressure</b> \(p^n\): it contains all the convection and diffusion physics but the pressure has not yet adjusted, so \(\nabla\cdot\mathbf{u}^* \neq 0\) — it does not conserve mass."""),

    card(C3, "Section 3.4, p. 18", r"""
In which form is the new velocity sought in the projection method?""", r"""
\(\mathbf{u}^{n+1} = \mathbf{u}^* - \Delta t\,\nabla p'\): the only thing missing in \(\mathbf{u}^*\) is the <b>change of the pressure gradient</b> over the step."""),

    card(C3, "Section 3.4, p. 18", r"""
Derive the pressure Poisson equation from the velocity correction.""", r"""
Take the divergence of \(\mathbf{u}^{n+1} = \mathbf{u}^* - \Delta t\,\nabla p'\) and <b>demand \(\nabla\cdot\mathbf{u}^{n+1} = 0\)</b>:
\[0 = \nabla\cdot\mathbf{u}^* - \Delta t\,\nabla^2 p' \;\Rightarrow\; \nabla^2 p' = \frac{\nabla\cdot\mathbf{u}^*}{\Delta t}.\]"""),

    card(C3, "Section 3.4, p. 18", r"""
What does the right-hand side \(\nabla\cdot\mathbf{u}^*/\Delta t\) of the Poisson equation represent physically?""", r"""
The <b>mass imbalance</b> of the predictor; \(p'\) is the pressure change needed to remove it."""),

    card(C3, "Section 3.4, p. 18", r"""
What is the Helmholtz decomposition used to interpret the projection method?""", r"""
Every vector field can be split <b>uniquely</b> into a divergence-free part and the <b>gradient of a scalar</b>."""),

    card(C3, "Section 3.4, p. 18", r"""
Why is the pressure-correction method called a "projection"?""", r"""
The correction subtracts the <b>gradient part</b> of \(\mathbf{u}^*\) and keeps its divergence-free part: \(\mathbf{u}^*\) is <b>projected</b> onto the space of divergence-free fields."""),

    card(C3, "Section 3.4, p. 18", r"""
Why does the velocity correction leave the vorticity unchanged?""", r"""
The subtracted field \(\Delta t\,\nabla p'\) is a gradient, hence <b>irrotational</b>; the correction changes only the mass balance."""),

    card(C3, "Section 3.4, p. 18", r"""
What would happen if the corrected velocity field were not divergence-free?""", r"""
Each cell would act as a spurious <b>source or sink of mass</b>."""),

    card(C3, "Section 3.4, p. 18", r"""
Why would a mass imbalance also corrupt momentum and heat in the finite-volume equations?""", r"""
The <b>conservative form</b> used, e.g. \(\partial(w\theta)/\partial z\) instead of \(w\,\partial\theta/\partial z\), equals the physical transport equation only when \(\nabla\cdot\mathbf{u} = 0\); otherwise it creates artificial sources of momentum and heat."""),

    card(C3, "Section 3.4, p. 18", r"""
How small is the discrete divergence in the converged pipe-flow solution?""", r"""
At <b>round-off</b> level, \(R_{\mathrm{cont}} \sim 10^{-14}\)."""),

    # ------------------------------------------------------------------ 3.5 Poisson solver
    card(C3, "Section 3.5, p. 19", r"""
Which requirement does the assignment place on the pressure Poisson solver?""", r"""
It must be a <b>direct</b> method, and it must be <b>programmed</b> by the student rather than delegated to a library routine."""),

    card(C3, "Section 3.5, p. 19", r"""
Which library routines are deliberately not used for the Poisson solve?""", r"""
MATLAB's <b>backslash</b> (<code>A\b</code>, i.e. the UMFPACK sparse LU) and <code>decomposition</code>. The elimination is written out in <code>lu_factor.m</code>, <code>lu_solve.m</code>, <code>factorize_poisson.m</code> and <code>solve_poisson.m</code>."""),

    card(C3, "Section 3.5, p. 19", r"""
Where does MATLAB's backslash operator appear in the pipe-flow code?""", r"""
In exactly one file, <code>verify_poisson_solver.m</code>, as an <b>independent reference</b> for checking the hand-written solver."""),

    card(C3, "Section 3.5, p. 19", r"""
Which two of the course notes' direct solvers does the report's Poisson solver combine?""", r"""
The <b>Thomas algorithm (TDMA)</b>, method (C), in block form as the outer elimination, with an <b>LU decomposition</b>, method (B), as the kernel that factorises each block."""),

    card(C3, "Section 3.5, p. 19", r"""
How do the course notes describe the role of the TDMA for multidimensional problems?""", r"""
Although itself one-dimensional, it "is often used as <b>sub-algorithm</b> of other solving methods for multidimensional, i.e. non-tridiagonal, elliptic systems" — the role it plays here."""),

    card(C3, "Section 3.5, p. 19", r"""
How does the block Thomas algorithm relate to the scalar TDMA of the course notes?""", r"""
It is the direct extension: the <b>scalar entries</b> of the tridiagonal matrix are replaced by the \(n_r \times n_r\) <b>blocks</b> of the two-dimensional operator."""),

    card(C3, "Section 3.5, p. 19", r"""
Which iterative Poisson solvers from the course notes are excluded?""", r"""
Gauss–Seidel, SOR, LSOR and ADISOR — excluded because the assignment requires a <b>direct</b> method."""),

    card(C3, "Section 3.5, p. 19", r"""
How are the 12,500 pressure-correction unknowns grouped for the block Thomas algorithm?""", r"""
By <b>axial station \(j\)</b>: column \(j\) of the field \(p'\) forms one block \(\mathbf{p}_j\) of length \(n_r = 50\)."""),

    card(C3, "Section 3.5, pp. 19-20", r"""
Why is the discrete Poisson operator block tridiagonal?""", r"""
The five-point stencil couples a cell only to its radial neighbours (<b>same block</b> \(j\)) and to stations \(j \pm 1\) (<b>adjacent blocks</b>); no other block is touched.""" + img("Ch03_Fig_03.png")),

    card(C3, "Section 3.5, p. 19", r"""
How many blocks of which size does the block-tridiagonal Poisson operator have?""", r"""
\(n_z = 250\) block rows with blocks of size \(n_r \times n_r = \mathbf{50 \times 50}\)."""),

    card(C3, "Section 3.5, p. 19", r"""
What is the block-row equation of the Poisson operator at axial station \(j\)?""", r"""
\[\mathbf{S}_j\,\mathbf{p}_{j-1} + \mathbf{D}_j\,\mathbf{p}_j + \mathbf{N}_j\,\mathbf{p}_{j+1} = \mathbf{b}_j\]
\(\mathbf{S}, \mathbf{N}\): coupling to the <b>south/north</b> (upstream/downstream) station; \(\mathbf{D}\): diagonal block."""),

    card(C3, "Section 3.5, p. 19", r"""
What is the structure of each diagonal block \(\mathbf{D}_j\) of the Poisson operator?""", r"""
\(\mathbf{D}_j = \mathrm{tridiag}\big(w_i,\; -(e_i + w_i + 2a_z),\; e_i\big)\) — itself <b>tridiagonal</b>, from the radial stencil. \(e_i, w_i\): couplings to the outer/inner radial neighbour; \(a_z = 1/\Delta z^2\): axial coupling."""),

    card(C3, "Section 3.5, p. 19", r"""
Which matrices form the off-diagonal blocks \(\mathbf{S}_j\), \(\mathbf{N}_j\) of the Poisson operator?""", r"""
\(\mathbf{S}_j = \mathbf{N}_j = a_z\,\mathbf{I}\), with \(a_z = 1/\Delta z^2\): each cell couples only to the <b>same radial cell</b> one station up- or downstream."""),

    card(C3, "Section 3.5, p. 19", r"""
How is the radial coupling coefficient \(e_i\) of the Poisson operator defined?""", r"""
\[e_i = \frac{r_{i+\frac12}}{r_i\,\Delta r^2}\]
the coupling of cell \(i\) to its <b>outer</b> neighbour \(i+1\)."""),

    card(C3, "Section 3.5, p. 19", r"""
How is the radial coupling coefficient \(w_i\) of the Poisson operator defined?""", r"""
\[w_i = \frac{r_{i-\frac12}}{r_i\,\Delta r^2}\]
the coupling of cell \(i\) to its <b>inner</b> neighbour \(i-1\)."""),

    card(C3, "Section 3.5, p. 19", r"""
How is the Neumann condition at the wall built into the Poisson coefficients?""", r"""
By setting <b>\(e_{n_r} = 0\)</b>: the last cell has no outer coupling (zero flux through the wall)."""),

    card(C3, "Section 3.5, p. 19", r"""
Why is the Neumann condition at the centreline satisfied automatically in the Poisson coefficients?""", r"""
Because \(r_{\frac12} = 0\) gives <b>\(w_1 = 0\)</b>: the face on the axis has zero area, so its flux vanishes."""),

    card(C3, "Section 3.5, p. 19", r"""
How is the Neumann condition at the inlet built into the Poisson operator?""", r"""
There is no south coupling at \(j = 1\), so that diagonal carries \(a_z\) <b>once instead of twice</b>."""),

    card(C3, "Section 3.5, p. 19", r"""
How is the Dirichlet outlet condition built into the Poisson operator?""", r"""
The last block row is \(\mathbf{D}_{n_z} = \mathbf{I}\), \(\mathbf{S}_{n_z} = \mathbf{N}_{n_z} = \mathbf{0}\), with \(\mathbf{b}_{n_z} = \mathbf{0}\): it simply states <b>\(p' = 0\)</b>."""),

    card(C3, "Section 3.5, p. 20", r"""
What is a Schur complement in the block Thomas algorithm?""", r"""
What remains of a diagonal block once the unknowns of the <b>preceding block</b> have been eliminated: \(\mathbf{M}_j = \mathbf{D}_j - \mathbf{S}_j\,\mathbf{M}_{j-1}^{-1}\,\mathbf{N}_{j-1}\)."""),

    card(C3, "Section 3.5, p. 20", r"""
How does the Schur complement \(\mathbf{M}_j\) arise during elimination?""", r"""
Block row \(j-1\) is solved for \(\mathbf{p}_{j-1}\) and substituted into block row \(j\); this removes \(\mathbf{p}_{j-1}\) but changes the diagonal block from \(\mathbf{D}_j\) to <b>\(\mathbf{D}_j - \mathbf{S}_j\mathbf{M}_{j-1}^{-1}\mathbf{N}_{j-1}\)</b>."""),

    card(C3, "Section 3.5, p. 20", r"""
What is the scalar counterpart of the Schur complement in ordinary Gaussian elimination?""", r"""
The <b>updated pivot</b>: subtracting a multiple of the row above changes the diagonal entry from \(a_{jj}\) to \(a_{jj} - a_{j,j-1}\,a_{j-1,j}/a_{j-1,j-1}\)."""),

    card(C3, "Section 3.5, p. 20", r"""
What is the forward-elimination recurrence of the block Thomas algorithm for the Poisson operator?""", r"""
\[\mathbf{M}_1 = \mathbf{D}_1, \qquad \mathbf{M}_j = \mathbf{D}_j - a_z^2\,\mathbf{M}_{j-1}^{-1}\]
since \(\mathbf{S}_j = \mathbf{N}_{j-1} = a_z\mathbf{I}\) (with \(a_z = 1/\Delta z^2\)) reduce \(\mathbf{S}\mathbf{M}^{-1}\mathbf{N}\) to <b>\(a_z^2\mathbf{M}^{-1}\)</b>; \(\mathbf{D}_j\): diagonal block."""),

    card(C3, "Section 3.5, p. 20", r"""
What is the forward sweep of the block Thomas solve?""", r"""
\[\mathbf{y}_j = \mathbf{M}_j^{-1}\big(\mathbf{b}_j - a_z\,\mathbf{y}_{j-1}\big), \qquad j = 1,\dots,n_z\]
marching <b>downstream</b> from the inlet; \(\mathbf{b}_j\): right-hand side of station \(j\), \(a_z = 1/\Delta z^2\), \(\mathbf{y}_0 = \mathbf{0}\)."""),

    card(C3, "Section 3.5, p. 20", r"""
What is the back substitution of the block Thomas solve?""", r"""
\[\mathbf{p}_j = \mathbf{y}_j - a_z\,\mathbf{M}_j^{-1}\,\mathbf{p}_{j+1}, \qquad j = n_z,\dots,1\]
marching <b>upstream</b> from the outlet, starting from \(\mathbf{p}_{n_z} = \mathbf{y}_{n_z}\); \(a_z = 1/\Delta z^2\)."""),

    card(C3, "Section 3.5, p. 20", r"""
How is each Schur complement \(\mathbf{M}_j\) factorised and inverted in the pipe-flow code?""", r"""
Factorised with a hand-written <b>Doolittle LU with partial pivoting</b>, \(\mathbf{P}\mathbf{M}_j = \mathbf{L}\mathbf{U}\) (<code>lu_factor.m</code>), then inverted by forward/back substitution against the <b>identity</b> (<code>lu_solve.m</code>)."""),

    card(C3, "Section 3.5, p. 21", r"""
What is an LU decomposition?""", r"""
Writing a matrix as the product of a <b>lower-triangular</b> factor \(\mathbf{L}\) and an <b>upper-triangular</b> factor \(\mathbf{U}\); a linear system is then solved by two cheap triangular substitutions."""),

    card(C3, "Section 3.5, p. 21", r"""
What does "Doolittle" mean in "Doolittle LU decomposition"?""", r"""
The variant (after M. H. Doolittle) in which \(\mathbf{L}\) has <b>ones on its diagonal</b>."""),

    card(C3, "Section 3.5, p. 21", r"""
How does Doolittle LU relate to ordinary Gaussian elimination?""", r"""
It <b>is</b> Gaussian elimination: the resulting upper-triangular matrix is kept as \(\mathbf{U}\) and the <b>elimination multipliers</b> are stored below the diagonal as \(\mathbf{L}\)."""),

    card(C3, "Section 3.5, p. 21", r"""
How does Crout's LU convention differ from Doolittle's?""", r"""
Crout puts the ones on the diagonal of <b>\(\mathbf{U}\)</b> instead of \(\mathbf{L}\)."""),

    card(C3, "Section 3.5, p. 21", r"""
What is partial pivoting?""", r"""
Before each elimination step the rows are exchanged so that the <b>largest remaining entry</b> of the current column becomes the pivot, avoiding division by small numbers."""),

    card(C3, "Section 3.5, p. 21", r"""
In \(\mathbf{P}\mathbf{M} = \mathbf{L}\mathbf{U}\), what is \(\mathbf{P}\)?""", r"""
The <b>permutation matrix</b> that records the row exchanges made by partial pivoting."""),

    card(C3, "Section 3.5, p. 21", r"""
Why does the block Thomas implementation need no flattening of the 2-D pressure field?""", r"""
With the unknowns grouped by axial station, <b>column \(j\)</b> of the \((n_r \times n_z)\) field <b>is block \(j\)</b> of the system, so no flat-index bookkeeping is needed."""),

    card(C3, "Section 3.5, p. 21", r"""
In the block Thomas algorithm as implemented, what is done only once, before the time loop?""", r"""
Computing the radial coefficients, forming all <b>Schur complements</b> \(\mathbf{M}_j\) (with \(\mathbf{M}_1 = \mathbf{D}_1\), \(\mathbf{M}_{n_z} = \mathbf{I}\)), factorising and inverting them, and <b>storing all \(\mathbf{M}_j^{-1}\)</b>.""" + img("Ch03_Fig_04.png")),

    card(C3, "Section 3.5, p. 21", r"""
In the block Thomas algorithm as implemented, what is done in every Poisson solve?""", r"""
Form \(\mathbf{b} = \nabla\cdot\mathbf{u}^*/\Delta t\) (with \(\mathbf{b}_{n_z} = \mathbf{0}\)), then one <b>forward sweep</b> and one <b>back substitution</b> using the stored \(\mathbf{M}_j^{-1}\) — exact, with no iteration.""" + img("Ch03_Fig_04.png")),

    card(C3, "Section 3.5, p. 21", r"""
What does the one-off factorisation of the Poisson operator cost?""", r"""
\(\mathcal{O}(n_z\,n_r^3) \approx 3 \times 10^7\) flops (\(n_z = 250\) blocks, each \(n_r \times n_r = 50\times50\) inverted at \(\sim n_r^3\)), measured at about <b>0.16 s</b>."""),

    card(C3, "Section 3.5, p. 21", r"""
What is a flop?""", r"""
One <b>floating-point operation</b> — a single addition, subtraction, multiplication or division of two real numbers; the hardware-independent unit for the work of an algorithm."""),

    card(C3, "Section 3.5, p. 21", r"""
Why is the Poisson operator factorised only once?""", r"""
The coefficient matrix does <b>not change in time</b> (temporally constant mesh); only the right-hand side does. The costly factorisation is done once, and every solve needs only the <b>cheap substitution</b> steps — the LU advantage stressed in the course notes."""),

    card(C3, "Section 3.5, p. 21", r"""
What does one Poisson solve cost after the factorisation?""", r"""
Two \(50 \times 50\) matrix–vector products per axial station, \(\mathcal{O}(n_z\,n_r^2) \approx 1.2 \times 10^6\) flops — measured <b>1.8 ms</b> per solve."""),

    card(C3, "Section 3.5, p. 21", r"""
How does the per-step cost of the hand-written Poisson solve compare with the solver it replaces?""", r"""
It is of the <b>same order</b> as the backslash solve (0.5–0.9 ms) and negligible beside the momentum and energy right-hand-side evaluations."""),

    card(C3, "Section 3.5, p. 22", r"""
Which diagonal-dominance property does the discrete Poisson operator have?""", r"""
The diagonal coefficient is minus the <b>sum of the four neighbour coefficients</b>, so \(|a_{kk}| = \sum_{l\neq k}|a_{kl}|\) in every interior row, with strict inequality in the Dirichlet outlet rows."""),

    card(C3, "Section 3.5, p. 22", r"""
What kind of matrix is \(-\mathbf{A}\) for the discrete Poisson operator?""", r"""
An <b>irreducibly diagonally dominant M-matrix</b>; every Schur complement \(\mathbf{M}_j\) inherits the property."""),

    card(C3, "Section 3.5, p. 22", r"""
Why is LU elimination without pivoting between blocks safe for the Poisson operator?""", r"""
For an irreducibly diagonally dominant M-matrix, LU without pivoting is guaranteed to <b>exist</b> and to be <b>backward stable</b>."""),

    card(C3, "Section 3.5, p. 22", r"""
Why is partial pivoting retained inside <code>lu_factor.m</code> although the Poisson blocks do not need it?""", r"""
So that the LU kernel stays <b>generally usable</b> for any matrix."""),

    card(C3, "Section 3.5, p. 22", r"""
Which boundary condition does the pressure correction \(p'\) satisfy at the centreline?""", r"""
Neumann, \(\partial p'/\partial r = 0\) — satisfied <b>naturally</b>, because \(r_{-\frac12} = 0\) makes the flux vanish."""),

    card(C3, "Section 3.5, p. 22", r"""
Which boundary condition does the pressure correction \(p'\) satisfy at the wall?""", r"""
<b>Neumann</b>, \(\partial p'/\partial r = 0\)."""),

    card(C3, "Section 3.5, p. 22", r"""
Which boundary condition does the pressure correction \(p'\) satisfy at the inlet?""", r"""
<b>Neumann</b>, \(\partial p'/\partial z = 0\)."""),

    card(C3, "Section 3.5, p. 22", r"""
Which boundary condition does the pressure correction \(p'\) satisfy at the outlet?""", r"""
<b>Dirichlet</b> \(p' = 0\), imposed at the <b>last pressure cell centre</b> — half a cell upstream of the physical outlet face, so it is a discrete pressure reference rather than an exactly face-centred condition."""),

    card(C3, "Section 3.5, p. 22", r"""
Why do Neumann walls, axis and inlet require a Dirichlet pressure-correction value somewhere?""", r"""
With Neumann conditions everywhere, \(p'\) would be defined only up to an <b>additive constant</b> and the matrix would be singular; the outlet Dirichlet value fixes the level."""),

    # ------------------------------------------------------------------ 3.6 worked example
    card(C3, "Section 3.6, p. 22", r"""
To what does the block Thomas algorithm reduce when there is only one radial cell (\(n_r = 1\))?""", r"""
To the classical <b>scalar Thomas algorithm (TDMA)</b>: the radial coefficients vanish (\(e_1 = w_1 = 0\)) and every block is a single number."""),

    card(C3, "Section 3.6, p. 22", r"""
Scalar worked example (\(n_z = 4\), \(a_z = 1\), Neumann inlet, Dirichlet outlet): what is the system matrix?""", r"""
\[\begin{bmatrix}-1&1&0&0\\1&-2&1&0\\0&1&-2&1\\0&0&0&1\end{bmatrix}\]
Row 1: inlet, \(a_z\) <b>counted once</b>; row 4: outlet <b>\(p_4 = 0\)</b>. Right-hand side \((1,2,3,0)^{\mathsf T}\)."""),

    card(C3, "Section 3.6, p. 22", r"""
Scalar worked example, matrix rows \((-1,1,0,0)\), \((1,-2,1,0)\), \((0,1,-2,1)\), \((0,0,0,1)\): what are the elimination pivots \(M_1\dots M_4\)?""", r"""
Each pivot = diagonal − (product of off-diagonals)/previous pivot:<br>
\(M_1 = -1\), \(M_2 = -2 - 1/M_1 = -1\), \(M_3 = -2 - 1/M_2 = -1\), \(M_4 = 1\). So all interior pivots are <b>−1</b>."""),

    card(C3, "Section 3.6, p. 23", r"""
Scalar worked example (pivots \(-1,-1,-1,1\), \(\mathbf{b} = (1,2,3,0)\), \(a_z = 1\)): what does the forward sweep \(y_j = (b_j - a_z y_{j-1})/M_j\) give?""", r"""
\(y_1 = 1/(-1) = -1\), \(y_2 = (2+1)/(-1) = -3\), \(y_3 = (3+3)/(-1) = -6\), \(y_4 = 0\). Result: <b>\(\mathbf{y} = (-1,-3,-6,0)\)</b>."""),

    card(C3, "Section 3.6, p. 23", r"""
Scalar worked example (\(\mathbf{y} = (-1,-3,-6,0)\), pivots \(-1,-1,-1,1\)): what does the back substitution \(p_j = y_j - a_z p_{j+1}/M_j\) give?""", r"""
\(p_4 = 0\), \(p_3 = -6\), \(p_2 = -3 - (-6)/(-1) = -9\), \(p_1 = -1 - (-9)/(-1) = -10\). Solution: <b>\(\mathbf{p} = (-10,-9,-6,0)\)</b>."""),

    card(C3, "Section 3.6, p. 23", r"""
How is the scalar worked-example solution \(\mathbf{p} = (-10,-9,-6,0)\) checked?""", r"""
Insert it into the rows: \(-(-10) + (-9) = 1\), \(-10 + 18 - 6 = 2\), \(-9 + 12 + 0 = 3\) — the <b>right-hand side is reproduced</b>, in one pass down and one pass up, without iteration."""),

    card(C3, "Section 3.6, p. 23", r"""
Block worked example (\(n_r = 2\), \(n_z = 3\), \(\Delta r = \Delta z = 0.25\)): where are the cell centres and faces?""", r"""
Centres \(r_c = (0.125,\,0.375)\); faces \(r_f = (0,\,0.25,\,0.5)\) — a <b>miniature pipe</b>."""),

    card(C3, "Section 3.6, p. 23", r"""
Block worked example (\(r_c = (0.125, 0.375)\), \(r_f = (0, 0.25, 0.5)\), \(\Delta r = \Delta z = 0.25\)): what are the coefficients \(a_z\), \(e_1\), \(w_2\)?""", r"""
\(a_z = 1/0.25^2 = 16\); \(e_1 = 0.25/(0.125\cdot0.25^2) = 32\); \(w_2 = 0.25/(0.375\cdot0.25^2) = 32/3\). Also <b>\(w_1 = 0\)</b> (axis) and \(e_2 = 0\) (wall)."""),

    card(C3, "Section 3.6, p. 23", r"""
In the block worked example, why may every equation be divided by \(a_z = 16\)?""", r"""
Dividing a row of a linear system by a constant <b>does not change the solution</b>; it makes \(a_z = 1\) in the formulas and the off-diagonal blocks \(\mathbf{I}\)."""),

    card(C3, "Section 3.6, p. 23", r"""
Block worked example: what is the scaled \(6\times6\) system (unknowns ordered station by station)?""", r"""
\[\left[\begin{array}{cc|cc|cc}-3&2&1&0&0&0\\\tfrac23&-\tfrac53&0&1&0&0\\\hline1&0&-4&2&1&0\\0&1&\tfrac23&-\tfrac83&0&1\\\hline0&0&0&0&1&0\\0&0&0&0&0&1\end{array}\right]\mathbf{p} = \left[\begin{array}{c}1\\2\\\hline3\\4\\\hline0\\0\end{array}\right]\]
Diagonal blocks \(\mathbf{D}_1\) (inlet), \(\mathbf{D}_2\), <b>\(\mathbf{D}_3 = \mathbf{I}\)</b> (outlet)."""),

    card(C3, "Section 3.6, p. 23", r"""
Block worked example (\(\mathbf{D}_1 = \begin{bmatrix}-3&2\\ \tfrac23&-\tfrac53\end{bmatrix}\)): what is \(\mathbf{M}_1^{-1}\)?""", r"""
\(\mathbf{M}_1 = \mathbf{D}_1\), so
\[\mathbf{M}_1^{-1} = \frac{1}{11}\begin{bmatrix}-5&-6\\-2&-9\end{bmatrix} \approx \begin{bmatrix}-0.4545&-0.5455\\-0.1818&-0.8182\end{bmatrix}\]
(\(\det\mathbf{D}_1 = 5 - \tfrac43 = \tfrac{11}{3}\))."""),

    card(C3, "Section 3.6, p. 23", r"""
Block worked example (\(\mathbf{D}_2 = \begin{bmatrix}-4&2\\ \tfrac23&-\tfrac83\end{bmatrix}\), \(\mathbf{M}_1^{-1} = \tfrac{1}{11}\begin{bmatrix}-5&-6\\-2&-9\end{bmatrix}\), scaled \(a_z = 1\)): what is the Schur complement \(\mathbf{M}_2\)?""", r"""
\[\mathbf{M}_2 = \mathbf{D}_2 - \mathbf{M}_1^{-1} = \begin{bmatrix}-\tfrac{39}{11}&\tfrac{28}{11}\\ \tfrac{28}{33}&-\tfrac{61}{33}\end{bmatrix}\]
(\(-4 + \tfrac{5}{11} = -\tfrac{39}{11}\), etc.)"""),

    card(C3, "Section 3.6, p. 23", r"""
Block worked example (\(\mathbf{M}_2 = \begin{bmatrix}-\tfrac{39}{11}&\tfrac{28}{11}\\ \tfrac{28}{33}&-\tfrac{61}{33}\end{bmatrix}\)): what is \(\mathbf{M}_2^{-1}\)?""", r"""
\[\mathbf{M}_2^{-1} = \frac{1}{145}\begin{bmatrix}-61&-84\\-28&-117\end{bmatrix} \approx \begin{bmatrix}-0.4207&-0.5793\\-0.1931&-0.8069\end{bmatrix}\]
while the outlet block is simply <b>\(\mathbf{M}_3 = \mathbf{I}\)</b>."""),

    card(C3, "Section 3.6, p. 23", r"""
Block worked example (\(\mathbf{b}_1 = (1,2)\), \(\mathbf{M}_1^{-1} = \tfrac{1}{11}\begin{bmatrix}-5&-6\\-2&-9\end{bmatrix}\)): what is \(\mathbf{y}_1\)?""", r"""
\[\mathbf{y}_1 = \mathbf{M}_1^{-1}\mathbf{b}_1 = \frac{1}{11}\begin{bmatrix}-5-12\\-2-18\end{bmatrix} = \frac{1}{11}\begin{bmatrix}-17\\-20\end{bmatrix}\]
the first step of the <b>forward sweep</b>."""),

    card(C3, "Section 3.6, p. 23", r"""
Block worked example (\(\mathbf{b}_2 = (3,4)\), \(\mathbf{y}_1 = \tfrac{1}{11}(-17,-20)\), \(\mathbf{M}_2^{-1} = \tfrac{1}{145}\begin{bmatrix}-61&-84\\-28&-117\end{bmatrix}\)): what is \(\mathbf{y}_2\)?""", r"""
\(\mathbf{b}_2 - \mathbf{y}_1 = \tfrac{1}{11}(50, 64)\), so
\[\mathbf{y}_2 = \mathbf{M}_2^{-1}\tfrac{1}{11}\begin{bmatrix}50\\64\end{bmatrix} = \frac{1}{145}\begin{bmatrix}-766\\-808\end{bmatrix};\quad \mathbf{y}_3 = \mathbf{b}_3 = \mathbf{0}.\]
<b>Forward sweep</b> complete."""),

    card(C3, "Section 3.6, pp. 23-24", r"""
Block worked example (\(\mathbf{y}_2 = \tfrac{1}{145}(-766,-808)\), \(\mathbf{p}_3 = \mathbf{0}\)): what is \(\mathbf{p}_2\)?""", r"""
\[\mathbf{p}_2 = \mathbf{y}_2 - \mathbf{M}_2^{-1}\mathbf{p}_3 = \frac{1}{145}\begin{bmatrix}-766\\-808\end{bmatrix} \approx \begin{bmatrix}-5.2828\\-5.5724\end{bmatrix}\]
because the outlet block is <b>zero</b>."""),

    card(C3, "Section 3.6, p. 24", r"""
Block worked example (\(\mathbf{y}_1 = \tfrac{1}{11}(-17,-20)\), \(\mathbf{p}_2 \approx (-5.2828,-5.5724)\)): what is \(\mathbf{p}_1\)?""", r"""
\[\mathbf{p}_1 = \mathbf{y}_1 - \mathbf{M}_1^{-1}\mathbf{p}_2 = \frac{1}{145}\begin{bmatrix}-1013\\-1064\end{bmatrix} \approx \begin{bmatrix}-6.9862\\-7.3379\end{bmatrix}\]
the last step of the <b>back substitution</b>."""),

    card(C3, "Section 3.6, p. 24", r"""
How was the block worked-example solution checked?""", r"""
By substitution, e.g. first row \(-3(-6.9862) + 2(-7.3379) + (-5.2828) = 1.000\); and the production routines <code>factorize_poisson.m</code> and <code>solve_poisson.m</code> return the <b>same \(\mathbf{M}_j^{-1}\) and \(\mathbf{p}\)</b> on this grid."""),

    card(C3, "Section 3.6, p. 24", r"""
How does the production Poisson solve relate to the \(2\times3\) worked example?""", r"""
It does <b>precisely the same</b> with \(n_z = 250\) stations and \(50\times50\) blocks: the \(\mathbf{M}_j^{-1}\) are stored once, and each time step repeats only the two sweeps with a new right-hand side."""),

    # ------------------------------------------------------------------ 3.7 verification
    card(C3, "Section 3.7, p. 24", r"""
How is the hand-written Poisson solver verified?""", r"""
<code>verify_poisson_solver.m</code> applies it to a random, divergence-carrying predictor on the production grid and compares with the same system <b>assembled independently</b> as a sparse matrix by <code>build_poisson_matrix.m</code>."""),

    card(C3, "Section 3.7, p. 24", r"""
What is the only purpose of <code>build_poisson_matrix.m</code> in the pipe-flow code?""", r"""
To assemble the Poisson operator as a <b>sparse matrix for verification</b>; the time loop never uses it."""),

    card(C3, "Section 3.7, p. 24", r"""
How is the relative residual of the Poisson verification defined?""", r"""
\[\frac{\lVert \mathbf{A}\mathbf{p}' - \mathbf{b}\rVert_\infty}{\lVert \mathbf{b}\rVert_\infty}\]
the <b>backward error</b>: how well the computed \(\mathbf{p}'\) satisfies the system, relative to the right-hand side."""),

    card(C3, "Section 3.7, p. 24", r"""
What residual does the dense LU kernel reach on a \(12\times12\) random test system?""", r"""
\(\lVert\mathbf{M}\mathbf{x} - \mathbf{b}\rVert_\infty = 1.2\times10^{-14}\) — <b>round-off</b> level.""" + img("Ch03_Table_02.png")),

    card(C3, "Section 3.7, p. 24", r"""
What relative residual does the hand-written block Thomas solver reach on the production grid?""", r"""
\(1.7\times10^{-13}\) — within a <b>factor of four</b> of the library solver.""" + img("Ch03_Table_02.png")),

    card(C3, "Section 3.7, p. 24", r"""
What relative residual does the reference library solver reach on the production Poisson system?""", r"""
\(4.6\times10^{-14}\) (MATLAB sparse backslash, <b>UMFPACK</b>).""" + img("Ch03_Table_02.png")),

    card(C3, "Section 3.7, p. 24", r"""
By how much do the hand-written and the library Poisson solutions differ?""", r"""
\(\lVert\mathbf{p}'_{\mathrm{own}} - \mathbf{p}'_{\mathrm{ref}}\rVert_\infty/\lVert\mathbf{p}'\rVert_\infty = 3.0\times10^{-10}\) — <b>below</b> the conditioning bound \(2.6\times10^{-8}\).""" + img("Ch03_Table_02.png")),

    card(C3, "Section 3.7, p. 24", r"""
What is the estimated condition number of the discrete Poisson operator?""", r"""
\(\mathrm{cond}_1(\mathbf{A}) \approx 1.19\times10^{8}\) — a <b>stiff</b> operator.""" + img("Ch03_Table_02.png")),

    card(C3, "Section 3.7, p. 24", r"""
What does the bound \(\mathrm{cond}_1(\mathbf{A})\cdot\varepsilon_{\mathrm{mach}}\) express for the Poisson solve?""", r"""
\(2.6\times10^{-8}\): the solution-level difference two correct solvers may show, given the operator's <b>conditioning</b> and machine precision \(\varepsilon_{\mathrm{mach}} \approx 2.2\times10^{-16}\)."""),

    card(C3, "Section 3.7, p. 24", r"""
What does the verification find for \(p'\) on the outlet column?""", r"""
\(\max|p'| = 0\): the Dirichlet condition \(p' = 0\) comes out <b>exactly as imposed</b>."""),

    card(C3, "Section 3.7, p. 24", r"""
How long do the Poisson factorisation and a single solve take in the verification run?""", r"""
Factorisation <b>159 ms</b> (once, before the time loop); solve <b>1.80 ms</b> per Poisson solve."""),

    card(C3, "Section 3.7, p. 24", r"""
Why is the backward error, not the solution difference, the meaningful accuracy measure for the Poisson solver?""", r"""
Both solvers reach the <b>same relative residual</b>. The solution difference \(3\times10^{-10}\) is a consequence of the operator's conditioning, two orders of magnitude below \(\mathrm{cond}_1(\mathbf{A})\,\varepsilon_{\mathrm{mach}}\): the two are <b>indistinguishable</b> to the accuracy the operator permits."""),

    # ------------------------------------------------------------------ 3.8 ghost cells
    card(C3, "Section 3.8, p. 24", r"""
What is a ghost cell?""", r"""
A <b>fictitious cell outside the domain</b> whose value is chosen so that the normal interior stencil reproduces the boundary condition."""),

    card(C3, "Section 3.8, pp. 24-25", r"""
Which boundary conditions does the pipe-flow solver impose through ghost cells?""", r"""
<b>Velocity and temperature</b> boundary conditions use ghost cells. The pressure-correction conditions are built directly into the <b>Poisson block coefficients</b>, with the outlet reference at the last pressure cell centre."""),

    card(C3, "Section 3.8, p. 25", r"""
Which ghost values are used at the centreline \(r = 0\)?""", r"""
\(u_g = 0\), \(w_g = w_1\), \(p_g = p_1\), \(\theta_g = \theta_1\) — <b>mirror symmetry</b> for the scalars and \(w\); \(u\) on the axis is zero.""" + img("Ch03_Table_03.png")),

    card(C3, "Section 3.8, p. 25", r"""
Which ghost value for the axial velocity enforces no-slip at the wall?""", r"""
\(w_g = -w_{n_r}\): the <b>average</b> of the last interior value and the ghost value on the wall face is zero.""" + img("Ch03_Table_03.png")),

    card(C3, "Section 3.8, p. 25", r"""
Which ghost values for \(u\) and \(p\) are used at the wall \(r = 0.5\)?""", r"""
\(u_g = 0\) (no penetration; \(u\) is stored on the wall face itself) and \(p_g = p_{n_r}\) (<b>zero normal gradient</b>).""" + img("Ch03_Table_03.png")),

    card(C3, "Section 3.8, p. 25", r"""
Which ghost value for \(\theta\) is used at the heated wall?""", r"""
\(\theta_g = \theta_{n_r} + \Delta r\cdot\mathrm{Re}\,\mathrm{Pr}\), so that the wall gradient equals the <b>prescribed heat flux</b>.""" + img("Ch03_Table_03.png")),

    card(C3, "Section 3.8, p. 25", r"""
Which ghost or boundary values are used at the inlet \(z = 0\)?""", r"""
\(u_g = -u_1\) (zero \(u\) on the inlet face), \(w = 1\) and \(\theta = 0\) (<b>Dirichlet</b>), \(p_g = p_1\).""" + img("Ch03_Table_03.png")),

    card(C3, "Section 3.8, p. 25", r"""
Which ghost values are used at the outlet \(z = L\)?""", r"""
\(u_g = u_{n_z}\), \(w_g = w_{n_z}\), \(\theta_g = \theta_{n_z}\) — <b>zero gradient</b> — and \(p' = 0\) as the pressure reference.""" + img("Ch03_Table_03.png")),

    card(C3, "Section 3.8, p. 25", r"""
Show that the wall ghost value \(\theta_g = \theta_{n_r} + \Delta r\,\mathrm{Re}\,\mathrm{Pr}\) implements the heat-flux condition.""", r"""
The central difference across the wall face gives
\[\frac{\partial\theta}{\partial r}\bigg|_{\mathrm{wall}} \approx \frac{\theta_g - \theta_{n_r}}{\Delta r} = \frac{\Delta r\,\mathrm{Re}\,\mathrm{Pr}}{\Delta r} = \mathbf{\mathrm{Re}\,\mathrm{Pr}}.\]"""),

    card(C3, "Section 3.8, p. 25", r"""
Which error did an earlier version of the wall temperature condition contain?""", r"""
It <b>dropped the \(\mathrm{Re}\,\mathrm{Pr}\) factor</b>, giving \(\partial\theta/\partial r = -1\) — wrong in both magnitude and sign."""),
]
