from _common import card, img

CA = "AppA-2D-Incompressible-Flow-in-Cylindrical-Coordinates"
CB = "AppB-Temperature-Formula-and-Nusselt-Number-Audit"

CARDS = [
    # ------------------------------------------------------------------ App A intro note
    card(CA, "Appendix A, p. 40", r"""
In the general finite-volume derivation, how are \(u\) and \(w\) drawn near the boundaries, compared with the implemented grid?""", r"""
The derivation draws them as <b>cell-centred</b> near each boundary for clarity; the implemented staggered grid stores \(u\) exactly <b>on the axis and wall faces</b> and \(w\) exactly on the inlet and outlet faces."""),

    card(CA, "Appendix A, p. 40", r"""
On the implemented staggered grid, which boundary values are set directly instead of through mirrored ghost cells?""", r"""
The <b>boundary-normal</b> velocity components (\(u\) at axis/wall, \(w\) at inlet/outlet) are set directly (Dirichlet); only the <b>wall-tangential</b> component and the scalars \(p, \theta\) use the mirrored ghost-cell form."""),

    card(CA, "Appendix A, p. 40", r"""
Which quantity of the implemented solver does the relaxation factor \(\zeta\) of the general derivation correspond to?""", r"""
The pressure under-relaxation factor <b>\(\alpha_p = 0.7\)</b>."""),

    card(CA, "Appendix A.1, p. 40", r"""
Which two conditions define axisymmetric flow in cylindrical coordinates?""", r"""
\(\partial/\partial\phi = 0\) (<b>no azimuthal dependence</b>) and \(v_\phi = 0\) (<b>no swirl</b>)."""),

    card(CA, "Appendix A.1, p. 40", r"""
How is the dynamic viscosity related to the kinematic viscosity?""", r"""
\(\mu = \rho\,\nu\): \(\nu\) is the kinematic viscosity, the <b>momentum diffusivity</b>."""),

    card(CA, "Appendix A.1, p. 40", r"""
How does the strong form of the radial momentum equation in the general derivation differ from the governing-equations chapter?""", r"""
It omits the hoop-stress term \(-\tau_{\varphi\varphi}/(\rho r)\), although its discretised diffusion later includes the corresponding <b>\(-\nu u/r^2\)</b> term.
<div class="nb">Suspected inconsistency in the source: the main text (and the code) contain the hoop term.</div>"""),

    card(CA, "Appendix A.2, p. 41", r"""
In the half-index notation of the general derivation, where do \(u_{i\pm\frac12,j}\) and \(w_{i,j\pm\frac12}\) sit?""", r"""
\(u_{i\pm\frac12,j}\) on the inner/outer <b>radial faces</b> and \(w_{i,j\pm\frac12}\) on the upstream/downstream <b>axial faces</b> of scalar cell \((i,j)\).""" + img("AppA_Fig_13.png")),

    card(CA, "Appendix A.3, p. 41", r"""
What is the volume element of an axisymmetric ring control volume?""", r"""
\(\mathrm{d}V = r\,\mathrm{d}r\,\mathrm{d}\phi\,\mathrm{d}z\) — the <b>factor \(r\)</b> is the Jacobian of cylindrical coordinates."""),

    card(CA, "Appendix A.3, p. 41", r"""
Why can the finite-volume derivation work with the area element \(r\,\mathrm{d}r\,\mathrm{d}z\) instead of the volume element?""", r"""
Integrating over \(\phi \in [0, 2\pi]\) gives every term the same factor \(2\pi\), which <b>cancels</b> from both sides."""),

    card(CA, "Appendix A.3.1, p. 41", r"""
Over which region is the continuity equation integrated in the general derivation?""", r"""
Over the <b>scalar control volume</b> \([r_{i-\frac12}, r_{i+\frac12}]\times[z_{j-\frac12}, z_{j+\frac12}]\), weighted with \(r\)."""),

    card(CA, "Appendix A.3.1, p. 41", r"""
What discrete continuity equation follows from integrating over the scalar control volume (half-index notation)?""", r"""
\[\frac{r_{i+\frac12}u_{i+\frac12,j} - r_{i-\frac12}u_{i-\frac12,j}}{r_i\,\Delta r} + \frac{w_{i,j+\frac12} - w_{i,j-\frac12}}{\Delta z} = 0\]
by the finite-volume <b>divergence theorem</b>."""),

    card(CA, "Appendix A.3.2, p. 41", r"""
Over which region is the axial momentum equation integrated in the general derivation?""", r"""
\([r_{i-\frac12}, r_{i+\frac12}]\times[z_j, z_{j+1}]\): a control volume centred on the <b>axial face</b> \((i, j+\frac12)\), between two pressure nodes."""),

    card(CA, "Appendix A.3.2, p. 41", r"""
How is the temporal term of the axial momentum discretised in the general derivation?""", r"""
\(\dfrac{\partial w_{i,j+\frac12}}{\partial t} \approx \dfrac{w^{n+1}_{i,j+\frac12} - w^n_{i,j+\frac12}}{\Delta t}\) — a <b>forward difference</b>."""),

    card(CA, "Appendix A.3.2, p. 41", r"""
How is the radial convection \(u\,\partial w/\partial r\) of axial momentum discretised in the general derivation?""", r"""
\[u\frac{\partial w}{\partial r}\bigg|_{i,j+\frac12} \approx \bar u_{i,j+\frac12}\,\frac{w_{i+1,j+\frac12} - w_{i-1,j+\frac12}}{2\Delta r}\]
a <b>central</b> difference with \(\bar u\) the average of the four surrounding \(u\) values."""),

    card(CA, "Appendix A.3.2, p. 41", r"""
How is the radial velocity \(\bar u_{i,j+\frac12}\) at an axial face obtained in the general derivation?""", r"""
As the <b>average of the four</b> surrounding radial-face values: \(\tfrac14(u_{i+\frac12,j} + u_{i-\frac12,j} + u_{i+\frac12,j+1} + u_{i-\frac12,j+1})\)."""),

    card(CA, "Appendix A.3.2, p. 41", r"""
How is the axial convection \(w\,\partial w/\partial z\) discretised in the general derivation?""", r"""
\(w_{i,j+\frac12}\,\dfrac{w_{i,j+\frac32} - w_{i,j-\frac12}}{2\Delta z}\) — a <b>central</b> difference in advective form."""),

    card(CA, "Appendix A.3.2, p. 41", r"""
How does the convection discretisation of the general derivation differ from the implemented solver?""", r"""
The derivation uses <b>central differences in advective form</b> (\(u\,\partial w/\partial r\)); the implemented solver uses <b>LUD in conservative form</b> (face fluxes), because \(\mathrm{Pe} \gg 2\)."""),

    card(CA, "Appendix A.3.2, p. 42", r"""
How is the pressure gradient at the axial face \((i, j+\frac12)\) discretised?""", r"""
\(\dfrac{1}{\rho}\dfrac{p_{i,j+1} - p_{i,j}}{\Delta z}\) — the difference of the two <b>adjacent</b> pressures, the benefit of staggering."""),

    card(CA, "Appendix A.3.2, p. 42", r"""
How is the radial viscous diffusion of axial momentum discretised in the general derivation?""", r"""
\[\nu\left(\frac{\partial^2 w}{\partial r^2} + \frac{1}{r}\frac{\partial w}{\partial r}\right) \approx \frac{\nu}{r_i\Delta r}\left(r_{i+\frac12}\frac{w_{i+1} - w_i}{\Delta r} - r_{i-\frac12}\frac{w_i - w_{i-1}}{\Delta r}\right)\]
(at \(j+\frac12\)): the <b>radius-weighted</b> flux difference."""),

    card(CA, "Appendix A.3.2, p. 42", r"""
How is the axial viscous diffusion of axial momentum discretised in the general derivation?""", r"""
\(\nu\,\dfrac{w_{i,j+\frac32} - 2w_{i,j+\frac12} + w_{i,j-\frac12}}{\Delta z^2}\) — the three-point <b>central</b> second difference."""),

    card(CA, "Appendix A.3.3, p. 42", r"""
Over which region is the radial momentum equation integrated in the general derivation?""", r"""
\([r_i, r_{i+1}]\times[z_{j-\frac12}, z_{j+\frac12}]\): a control volume centred on the <b>radial face</b> \((i+\frac12, j)\)."""),

    card(CA, "Appendix A.3.3, p. 42", r"""
How are the convective terms of radial momentum discretised in the general derivation?""", r"""
\(u\,\partial u/\partial r \approx u_{i+\frac12,j}\dfrac{u_{i+\frac32,j} - u_{i-\frac12,j}}{2\Delta r}\) and \(w\,\partial u/\partial z \approx \bar w_{i+\frac12,j}\dfrac{u_{i+\frac12,j+1} - u_{i+\frac12,j-1}}{2\Delta z}\) — <b>central</b> differences."""),

    card(CA, "Appendix A.3.3, p. 42", r"""
How is the pressure gradient at the radial face \((i+\frac12, j)\) discretised?""", r"""
\(\dfrac{1}{\rho}\dfrac{p_{i+1,j} - p_{i,j}}{\Delta r}\) — again the two <b>adjacent</b> cell-centre pressures."""),

    card(CA, "Appendix A.3.3, p. 42", r"""
How is the radial viscous diffusion of radial momentum discretised in the general derivation?""", r"""
\[\frac{\nu}{r_{i+\frac12}\Delta r}\left(r_{i+1}\frac{u_{i+\frac32} - u_{i+\frac12}}{\Delta r} - r_i\frac{u_{i+\frac12} - u_{i-\frac12}}{\Delta r}\right) - \frac{\nu\,u_{i+\frac12}}{r_{i+\frac12}^2}\]
the last term is the <b>hoop</b> contribution \(-\nu u/r^2\)."""),

    card(CA, "Appendix A.4.1, p. 42", r"""
How does the predictor of the general derivation differ from the predictor of the implemented solver?""", r"""
The derivation advances <b>without the pressure gradient</b> (non-incremental); the implemented solver includes the <b>old gradient \(\nabla p^n\)</b> (incremental), so its Poisson unknown is only a correction."""),

    card(CA, "Appendix A.4.1, p. 42", r"""
What is the axial-velocity predictor of the general derivation (explicit Euler form)?""", r"""
\[w^*_{i,j+\frac12} = w^n + \Delta t\left[-\bar u^n\frac{w^n_{i+1} - w^n_{i-1}}{2\Delta r} - w^n\frac{w^n_{j+\frac32} - w^n_{j-\frac12}}{2\Delta z} + \nu D_r^w + \nu D_z^w\right]\]
convection + diffusion at the old level, <b>no pressure</b>."""),

    card(CA, "Appendix A.4.1, p. 42", r"""
What is the radial-velocity predictor of the general derivation (explicit Euler form)?""", r"""
\[u^*_{i+\frac12,j} = u^n + \Delta t\left[-u^n\frac{u^n_{i+\frac32} - u^n_{i-\frac12}}{2\Delta r} - \bar w^n\frac{u^n_{j+1} - u^n_{j-1}}{2\Delta z} + \nu D_r^u + \nu D_z^u\right]\]
with \(D_r^u\) containing the <b>\(-u/r^2\)</b> term."""),

    card(CA, "Appendix A.4.2, p. 43", r"""
What is the dimensional pressure-correction Poisson equation of the general derivation?""", r"""
\[\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial p'}{\partial r}\right) + \frac{\partial^2 p'}{\partial z^2} = \frac{\rho}{\Delta t}\left(\frac{1}{r}\frac{\partial (r u^*)}{\partial r} + \frac{\partial w^*}{\partial z}\right)\]
obtained by enforcing <b>discrete continuity</b> after the correction."""),

    card(CA, "Appendix A.4.3, p. 43", r"""
Which dimensional velocity corrections does the general derivation use?""", r"""
\(w^{n+1}_{i,j+\frac12} = w^* - \dfrac{\Delta t}{\rho}\dfrac{p'_{i,j+1} - p'_{i,j}}{\Delta z}\), and analogously \(u^{n+1}_{i+\frac12,j} = u^* - \dfrac{\Delta t}{\rho}\dfrac{p'_{i+1,j} - p'_{i,j}}{\Delta r}\) — the factor <b>\(1/\rho\)</b> disappears in non-dimensional form."""),

    card(CA, "Appendix A.5, p. 43", r"""
Rearranged for \(p'_{i,j}\), what update does an iterative (Gauss–Seidel) Poisson solver use?""", r"""
\[p'_{i,j} = \frac{b_{i,j} - \frac{r_{i+\frac12}p'_{i+1,j} + r_{i-\frac12}p'_{i-1,j}}{r_i\Delta r^2} - \frac{p'_{i,j+1} + p'_{i,j-1}}{\Delta z^2}}{-\frac{r_{i+\frac12} + r_{i-\frac12}}{r_i\Delta r^2} - \frac{2}{\Delta z^2}}\]
each cell is solved from its <b>current neighbours</b>."""),

    card(CA, "Appendix A.5, p. 44", r"""
How does a Gauss–Seidel/SOR Poisson iteration start?""", r"""
Set <b>\(p' = 0\)</b> everywhere, then enforce the boundary conditions."""),

    card(CA, "Appendix A.5, p. 44", r"""
What is the SOR update in a Gauss–Seidel/SOR Poisson iteration?""", r"""
\(p'^{\mathrm{new}} = p'^{\mathrm{old}} + \omega\,(p'^{\mathrm{GS}} - p'^{\mathrm{old}})\): the Gauss–Seidel change scaled by the <b>relaxation factor \(\omega\)</b>."""),

    card(CA, "Appendix A.5, p. 44", r"""
When does a Gauss–Seidel/SOR Poisson iteration stop?""", r"""
When \(\max|p'^{\mathrm{new}} - p'^{\mathrm{old}}| \lt \varepsilon\) — a <b>tolerance</b>, unlike the fixed operation count of a direct method."""),

    card(CA, "Appendix A.5, p. 44", r"""
Which Poisson solution method is actually used in the report?""", r"""
The <b>direct</b> block Thomas algorithm on a hand-written LU kernel — not the Gauss–Seidel/SOR iteration also described in the derivation."""),

    card(CA, "Appendix A.5, p. 44", r"""
Why must one pressure value be fixed when solving the Poisson equation with Neumann boundaries?""", r"""
To remove the <b>null space</b>: with pure Neumann conditions \(p'\) is defined only up to a constant. (The derivation fixes one corner value; the solver fixes the whole outlet column.)"""),

    card(CA, "Appendix A.6, p. 44", r"""
How does a ghost value enforce a zero Dirichlet value on a face, e.g. \(u = 0\) on the axis?""", r"""
By <b>mirroring with a sign change</b>, \(u_g = -u_1\): the face value, the average of the two, is zero.""" + img("AppA_Fig_14.png")),

    card(CA, "Appendix A.6, p. 44", r"""
How does a ghost value enforce a zero-gradient (Neumann) condition, e.g. symmetry or the outlet?""", r"""
By <b>plain mirroring</b>, \(\phi_g = \phi_1\): the difference across the face, hence the normal gradient, is zero."""),

    card(CA, "Appendix A.6, p. 44", r"""
How does a ghost value enforce a non-zero Dirichlet value, e.g. \(w = W_{\mathrm{in}}\) at the inlet?""", r"""
\(w_g = 2W_{\mathrm{in}} - w_1\), so that the <b>average</b> \(\tfrac12(w_g + w_1)\) equals \(W_{\mathrm{in}}\). Likewise \(T_g = 2T_{\mathrm{in}} - T_1\).""" + img("AppA_Table_Ghost.png")),

    card(CA, "Appendix A.6, p. 44", r"""
In dimensional form, which ghost temperature enforces the wall heat flux \(\lambda\,\partial T/\partial r = q_w\)?""", r"""
\(T_g = T_1 + \dfrac{q_w\,\Delta r}{\lambda}\): the difference across the wall face equals the <b>prescribed gradient</b> times \(\Delta r\)."""),

    # ------------------------------------------------------------------ App B
    card(CB, "Appendix B, p. 45", r"""
Which auxiliary coordinate is used to derive the fully developed temperature profile?""", r"""
\(s \equiv 2r^* = 2r/D \in [0,1]\): <b>\(s = 0\)</b> on the centreline and <b>\(s = 1\)</b> at the wall."""),

    card(CB, "Appendix B.1, p. 45", r"""
What common form do both candidate fully developed temperature profiles share?""", r"""
\(\theta(r^*, z^*) = 4z^* + \mathrm{Re}\,\mathrm{Pr}\,B(s)\): a <b>linear axial rise</b> plus a radial bracket \(B(s)\)."""),

    card(CB, "Appendix B.1, p. 45", r"""
What is the corrected radial bracket \(B_{\mathrm{corr}}(s)\) of the fully developed temperature profile?""", r"""
\(B_{\mathrm{corr}}(s) = \tfrac12 s^2 - \tfrac18 s^4 - \tfrac{7}{48}\) — used in the report and in <code>analytical_temperature.m</code>."""),

    card(CB, "Appendix B.1, p. 45", r"""
What is the assignment-literal radial bracket \(B_{\mathrm{lit}}(s)\)?""", r"""
\(B_{\mathrm{lit}}(s) = s^2 - \tfrac14 s^4 - \tfrac34\): the radial coefficients are <b>doubled</b> and the constant differs."""),

    card(CB, "Appendix B.2, p. 45", r"""
Under which assumptions does the energy equation reduce to the fully developed form?""", r"""
Hydrodynamically and thermally fully developed flow (<b>\(u^* = 0\)</b>, profile shape independent of \(z^*\)), with viscous dissipation and <b>axial conduction</b> neglected."""),

    card(CB, "Appendix B.2, p. 45", r"""
Why is the mean velocity of the parabolic profile equal to one?""", r"""
The parabolic profile carries the <b>same flow rate</b> as the uniform inlet, \(\langle w^*\rangle = 1\) (mass conservation)."""),

    card(CB, "Appendix B.2, p. 45", r"""
Show that \(\mathrm{d}\theta_{\mathrm{bulk}}/\mathrm{d}z^* = 4\) from the cross-section-integrated energy equation.""", r"""
Integrating over the section: \(\frac{\mathrm{d}}{\mathrm{d}z^*}\int w^*\theta\,\mathrm{d}A = \frac{1}{\mathrm{Re}\,\mathrm{Pr}}\cdot\mathrm{Re}\,\mathrm{Pr}\cdot\pi = \pi\) (wall flux × perimeter \(\pi\)). With \(\int w^*\,\mathrm{d}A = \pi/4\): \(\frac{\mathrm{d}\theta_{\mathrm{bulk}}}{\mathrm{d}z^*} = \frac{\pi}{\pi/4} = \mathbf{4}\).
<div class="nb">Independent verification of the stated result.</div>"""),

    card(CB, "Appendix B.2, p. 46", r"""
Why is \(\partial\theta/\partial z^* = 4\) at every radius in the fully developed region?""", r"""
The whole profile <b>translates uniformly</b> in \(z^*\), so every point rises at the bulk rate \(\mathrm{d}\theta_{\mathrm{bulk}}/\mathrm{d}z^* = 4\)."""),

    card(CB, "Appendix B.3, p. 46", r"""
What is the Hagen–Poiseuille profile in the coordinate \(s = 2r^*\)?""", r"""
\(w^* = 2(1 - s^2)\)."""),

    card(CB, "Appendix B.3, p. 46", r"""
Which axis condition does the fully developed temperature satisfy?""", r"""
Symmetry: \(\partial\theta/\partial r^*|_{r^*=0} = 0\)."""),

    card(CB, "Appendix B.4, p. 46", r"""
Which radial ODE results from inserting \(\partial\theta/\partial z^* = 4\) and \(w^* = 2(1 - 4r^{*2})\) into the fully developed energy equation?""", r"""
\[\frac{1}{r^*}\frac{\mathrm{d}}{\mathrm{d}r^*}\left(r^*\frac{\mathrm{d}\theta}{\mathrm{d}r^*}\right) = \mathrm{Re}\,\mathrm{Pr}\cdot4\cdot w^* = 8\,\mathrm{Re}\,\mathrm{Pr}\,(1 - 4r^{*2})\]"""),

    card(CB, "Appendix B.4, p. 46", r"""
What is the first integral of \(\frac{1}{r^*}\frac{\mathrm{d}}{\mathrm{d}r^*}(r^*\theta') = 8\,\mathrm{Re}\,\mathrm{Pr}(1 - 4r^{*2})\)?""", r"""
Multiply by \(r^*\) and integrate, with <b>regularity</b> (\(r^*\theta' \to 0\) as \(r^* \to 0\)) fixing the constant at zero:
\[\frac{\mathrm{d}\theta}{\mathrm{d}r^*} = 8\,\mathrm{Re}\,\mathrm{Pr}\,r^*\left(\tfrac12 - r^{*2}\right)\]"""),

    card(CB, "Appendix B.4, p. 46", r"""
How does the first integral \(\theta' = 8\,\mathrm{Re}\,\mathrm{Pr}\,r^*(\tfrac12 - r^{*2})\) check against the wall condition?""", r"""
At \(r^* = \tfrac12\): \(8\,\mathrm{Re}\,\mathrm{Pr}\cdot\tfrac12\cdot(\tfrac12 - \tfrac14) = \mathrm{Re}\,\mathrm{Pr}\) — it <b>matches</b> the prescribed wall gradient automatically."""),

    card(CB, "Appendix B.4, p. 46", r"""
Why does the wall heat-flux condition not need to be imposed separately when integrating the fully developed ODE?""", r"""
Because \(\partial\theta/\partial z^* = 4\) was taken from the <b>global energy balance</b>, which already contains the wall flux; the wall condition is then satisfied automatically."""),

    card(CB, "Appendix B.4, p. 46", r"""
What is the second integral of the fully developed temperature ODE?""", r"""
\[\theta = 2\,\mathrm{Re}\,\mathrm{Pr}\,(r^{*2} - r^{*4}) + C(z^*) = \mathrm{Re}\,\mathrm{Pr}\left(\tfrac12 s^2 - \tfrac18 s^4\right) + C(z^*)\]
with \(s = 2r^*\) (\(r^{*2} = s^2/4\), \(r^{*4} = s^4/16\))."""),

    card(CB, "Appendix B.5, p. 47", r"""
How is the integration "constant" \(C(z^*)\) of the fully developed temperature written?""", r"""
\(C(z^*) = 4z^* + \mathrm{Re}\,\mathrm{Pr}\,c\), with <b>\(c\) a pure constant</b> to be found from the energy balance."""),

    card(CB, "Appendix B.5, p. 47", r"""
Which condition fixes the constant \(c\) of the fully developed temperature profile?""", r"""
\(\theta_{\mathrm{bulk}} = 4z^*\) requires the <b>flow-weighted mean</b> of the bracket to vanish: \(\langle\tfrac12 s^2 - \tfrac18 s^4 + c\rangle_w = 0\)."""),

    card(CB, "Appendix B.5, p. 47", r"""
How is the flow-weighted mean \(\langle f\rangle_w\) over the pipe cross-section defined?""", r"""
\[\langle f\rangle_w = \frac{\int_0^{1/2} f\,w^*\,r^*\,\mathrm{d}r^*}{\int_0^{1/2} w^*\,r^*\,\mathrm{d}r^*}\]
weighted by the <b>local mass flux</b> \(w^*\) and the ring area \(r^*\)."""),

    card(CB, "Appendix B.5, p. 47", r"""
What does the weight \(w^* r^*\,\mathrm{d}r^*\) become in the coordinate \(s = 2r^*\)?""", r"""
\(w^* r^*\,\mathrm{d}r^* = \tfrac12\,s(1 - s^2)\,\mathrm{d}s\), and \(\int_0^1 \tfrac12 s(1 - s^2)\,\mathrm{d}s = \mathbf{\tfrac18}\)."""),

    card(CB, "Appendix B.5, p. 47", r"""
What is the flow-weighted mean \(\langle\tfrac12 s^2 - \tfrac18 s^4\rangle_w\)?""", r"""
\[8\int_0^1\left(\tfrac12 s^2 - \tfrac18 s^4\right)\tfrac12 s(1 - s^2)\,\mathrm{d}s = 8\cdot\tfrac{7}{384} = \tfrac{7}{48}\]
hence <b>\(c = -\tfrac{7}{48}\)</b>."""),

    card(CB, "Appendix B.5, p. 47", r"""
Why is naively halving the assignment's constant \(-\tfrac34\) to \(-\tfrac38\) wrong?""", r"""
The constant must be <b>re-derived from the energy balance</b>; it equals \(-\tfrac{7}{48}\), not \(-\tfrac38\)."""),

    card(CB, "Appendix B.6, p. 47", r"""
How is the heat transfer coefficient \(h\) defined for the heated pipe?""", r"""
\(h = \dfrac{q_w}{T_{\mathrm{wall}} - T_{\mathrm{bulk}}}\): wall heat flux per unit <b>wall-to-bulk</b> temperature difference."""),

    card(CB, "Appendix B.6, p. 47", r"""
What is the corrected radial bracket at the wall, \(B_{\mathrm{corr}}(1)\)?""", r"""
\(\tfrac12 - \tfrac18 - \tfrac{7}{48} = \tfrac{24 - 6 - 7}{48} = \mathbf{\tfrac{11}{48}}\)."""),

    card(CB, "Appendix B.6, p. 47", r"""
Which value of the radial bracket corresponds to the bulk temperature?""", r"""
<b>Zero</b>, because \(c\) was chosen so that the flow-weighted mean of the bracket vanishes."""),

    card(CB, "Appendix B.7, p. 47", r"""
Under which conditions is the pipe Nusselt number exactly 48/11?""", r"""
Hydrodynamically and thermally <b>fully developed</b> laminar flow with the parabolic profile, <b>constant wall heat flux</b> (H1), constant properties, and negligible axial conduction and viscous dissipation."""),

    card(CB, "Appendix B.7, p. 47", r"""
What does "H1 thermal boundary condition" denote?""", r"""
A <b>constant wall heat flux</b> along the duct (in Shah &amp; London's classification)."""),

    card(CB, "Appendix B.7, p. 48", r"""
Is 48/11 an empirical correlation?""", r"""
<b>No</b>: it is a rational number obtained by integration of a linear boundary-value problem — the classical result for this configuration."""),

    card(CB, "Appendix B.7, p. 48", r"""
What is the fully developed laminar Nusselt number for a constant wall temperature?""", r"""
\(\mathrm{Nu} \approx \mathbf{3.66}\), from the first eigenvalue of the <b>Graetz problem</b> — different from the constant-flux value 48/11."""),
]
