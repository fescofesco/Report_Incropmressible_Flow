from _common import card, img

FM = "FM-Front-Matter"
C1 = "Ch01-Problem-Description"
C2 = "Ch02-Mathematical-Formulation"

CARDS = [
    # ------------------------------------------------------------------ assignment (exercise material)
    card(FM, "Assignment, p. 6", r"""
In the pipe-flow assignment, which conservation equations must be formulated, and in which coordinate system?""", r"""
The conservation equations (mass, momentum, energy) that describe the <b>two-dimensional</b> flow problem, written in <b>cylindrical coordinates</b>.""", exercise=True),

    card(FM, "Assignment, p. 6", r"""
Which reference quantities does the assignment prescribe for non-dimensionalising length, velocity, pressure and the temperature difference?""", r"""
<b>Length</b> \(D\), <b>velocity</b> \(W_{\mathrm{in}}\), <b>pressure</b> \(\rho W_{\mathrm{in}}^2\), and <b>temperature difference</b> \(T - T_{\mathrm{in}}\) scaled by \(q_w/(\rho c_v W_{\mathrm{in}})\).<br>
\(D\): pipe diameter; \(W_{\mathrm{in}}\): uniform inlet velocity; \(\rho\): density; \(q_w\): wall heat flux; \(c_v\): specific heat capacity.""", exercise=True),

    card(FM, "Assignment, p. 6", r"""
Which spatial discretisation does the assignment require for the dimensionless equations?""", r"""
A finite-volume method that is <b>second-order</b> accurate in space.""", exercise=True),

    card(FM, "Assignment, p. 6", r"""
Which time discretisation does the assignment require?""", r"""
An <b>explicit</b> scheme that is <b>second-order accurate</b> in time. (The report uses Adams–Bashforth 2.)""", exercise=True),

    card(FM, "Assignment, p. 6", r"""
What does the assignment demand for solving the pressure Poisson equation?""", r"""
A suitable <b>direct</b> solution method that the student <b>programs</b> (not a library call), used inside the pressure correction to satisfy the continuity equation.""", exercise=True),

    card(FM, "Assignment, p. 6", r"""
For which parameters, and until when, must the pipe flow be simulated in the assignment?""", r"""
For \(\mathrm{Re} = 100\) and \(\mathrm{Pr} = 5\), until the flow field has reached a <b>converged</b> state.""", exercise=True),

    card(FM, "Assignment, p. 6", r"""
Which contour plots must the documentation of the pipe-flow assignment show?""", r"""
Contours of the dimensionless velocity in <b>both directions</b>, \(w/W_{\mathrm{in}}\) (axial) and \(u/W_{\mathrm{in}}\) (radial), and of the <b>dimensionless temperature</b> \((T - T_{\mathrm{in}})W_{\mathrm{in}} \rho c_v / q_w\).""", exercise=True),

    card(FM, "Assignment, pp. 6-7", r"""
Which profiles must the documentation of the pipe-flow assignment show?""", r"""
Profiles of \(w(r,z)/W_{\mathrm{in}}\) and of the dimensionless temperature at <b>selected downstream positions</b> \(z_i = \mathrm{const}\), together with the <b>fully developed</b> pipe-flow profiles for comparison.""", exercise=True),

    card(FM, "Assignment, p. 7", r"""
What was corrected on the corrected second page of the assignment sheet?""", r"""
Only the fully developed comparison <b>temperature formula</b>: the original lacked the factor \(\tfrac12\) in front of \(\mathrm{Re}\,\mathrm{Pr}\) in the radial terms, and the additive constant must be \(-\tfrac{7}{48}\) instead of \(-\tfrac34\), so that \(\theta_{\mathrm{bulk}}(z) = 4z/D\) holds for all \(z \ge 0\).""", exercise=True),

    card(FM, "Statement on the Use of AI Tools, p. 8", r"""
For what was an AI tool used in preparing the pipe-flow report and solver?""", r"""
As an <b>implementation and editing aid</b>: drafting and debugging parts of the MATLAB code, typesetting and organising report sections and schematic figures, and wording/proofreading.""", ),

    card(FM, "Statement on the Use of AI Tools, p. 8", r"""
According to the AI statement, which parts of the work must the author be able to defend independently?""", r"""
Every <b>governing equation</b>, discretisation choice, boundary condition and numerical result: the derivations, the finite-volume discretisation and projection method, the choice of schemes and the interpretation of the results — as required at the <b>individual oral assessment</b>."""),

    # ------------------------------------------------------------------ Ch 1
    card(C1, "Section 1.1, p. 9", r"""
What flow problem does the report simulate?""", r"""
<b>Two-dimensional laminar flow</b> in a cylindrical pipe of diameter \(D\) and length \(L = 50D\), entering with uniform velocity and temperature, with the whole pipe wall <b>heated at constant heat flux</b>."""),

    card(C1, "Section 1.1, p. 9", r"""
What thermal boundary condition is applied on the pipe wall in the report?""", r"""
A <b>constant wall heat flux</b>, \(q_w = \mathrm{const}\), over the entire pipe wall (not a constant wall temperature)."""),

    card(C1, "Section 1.1, p. 9", r"""
Which fluid properties are assumed constant in the pipe-flow problem?""", r"""
All of them: density \(\rho\), dynamic viscosity \(\mu\), thermal conductivity \(\lambda\) and specific heat capacity \(c_v\). The fluid is <b>incompressible</b> with <b>constant properties</b>."""),

    card(C1, "Section 1.1, p. 9", r"""
Which effect is neglected in the thermal energy balance of the pipe-flow problem?""", r"""
<b>Viscous dissipation</b> — the heat generated by internal friction."""),

    card(C1, "Section 1.1, p. 9", r"""
What is the inlet velocity condition of the pipe flow?""", r"""
A <b>uniform</b> axial velocity: \(w\big|_{z=0} = W_{\mathrm{in}} = \mathrm{const}\)."""),

    card(C1, "Section 1.1, p. 9", r"""
What is the inlet temperature condition of the pipe flow?""", r"""
A <b>uniform</b> temperature: \(T\big|_{z=0} = T_{\mathrm{in}} = \mathrm{const}\)."""),

    card(C1, "Section 1.1, p. 9", r"""
Into what does the uniform inlet velocity profile develop along the pipe?""", r"""
Into a <b>parabolic</b> profile (Hagen–Poiseuille) further downstream.""" + img("Ch01_Fig_01.png") + r"""
<div class="nb">Schematic of the pipe with constant wall heat flux \(q_w\), length \(L\), diameter \(D\).</div>"""),

    card(C1, "Section 1.2, p. 9", r"""
How is the Reynolds number of the pipe flow defined?""", r"""
\(\mathrm{Re} = \dfrac{\rho W_{\mathrm{in}} D}{\mu}\)<br>
\(\rho\): density, \(W_{\mathrm{in}}\): inlet velocity, \(D\): diameter, \(\mu\): dynamic viscosity. It compares <b>inertial</b> to viscous forces."""),

    card(C1, "Section 1.2, p. 9", r"""
Which Reynolds number is simulated in the report?""", r"""
\(\mathrm{Re} = 100\) — well inside the <b>laminar</b> range (pipe transition is near 2300)."""),

    card(C1, "Section 1.2, p. 9", r"""
How is the Prandtl number of the pipe flow defined?""", r"""
\(\mathrm{Pr} = \dfrac{\mu c_v}{\lambda}\)<br>
\(\mu\): dynamic viscosity, \(c_v\): specific heat, \(\lambda\): thermal conductivity. It is the ratio of <b>momentum diffusivity</b> to thermal diffusivity."""),

    card(C1, "Section 1.2, p. 9", r"""
Which Prandtl number is simulated in the report?""", r"""
\(\mathrm{Pr} = 5\): momentum diffuses <b>five times faster</b> than heat."""),

    card(C1, "Section 1.2, p. 9", r"""
What is the length-to-diameter ratio of the simulated pipe?""", r"""
\(L/D = \mathbf{50}\)."""),

    # ------------------------------------------------------------------ Ch 2: continuity
    card(C2, "Section 2.1, p. 10", r"""
In which coordinates and with which velocity components are the pipe-flow equations written?""", r"""
Axisymmetric <b>cylindrical coordinates</b> \((r, z)\), with \(u\) the <b>radial</b> and \(w\) the <b>axial</b> velocity component, in conservation form."""),

    card(C2, "Section 2.1.1, p. 10", r"""
What is the continuity equation for axisymmetric incompressible flow in \((r,z)\)?""", r"""
\[\frac{1}{r}\frac{\partial (r\,u)}{\partial r} + \frac{\partial w}{\partial z} = 0\]
First term: <b>radial</b> mass-flux divergence; second term: <b>axial</b> mass-flux divergence."""),

    card(C2, "Section 2.1.1, p. 10", r"""
Why does the radial term of the cylindrical continuity equation have the form \(\frac{1}{r}\frac{\partial (r u)}{\partial r}\)?""", r"""
The <b>circumferential area \(2\pi r\)</b> through which the radial flow passes grows with radius, so the flux is weighted with \(r\); the \(1/r\) accounts for the volume growing with \(r\)."""),

    card(C2, "Section 2.1.1, p. 10", r"""
What does it mean physically that the two terms of the continuity equation sum to zero?""", r"""
<b>Incompressibility</b>: there is <b>no net accumulation of mass</b> in any control volume — radial net outflow is balanced by axial net inflow."""),

    # ------------------------------------------------------------------ momentum
    card(C2, "Section 2.1.2, p. 10", r"""
What is the dimensional radial momentum equation for axisymmetric flow, in conservation form?""", r"""
\[\frac{\partial u}{\partial t} + \frac{1}{r}\frac{\partial (r u^2)}{\partial r} + \frac{\partial (u w)}{\partial z} = -\frac{1}{\rho}\frac{\partial p}{\partial r} + \frac{1}{\rho}\left[\frac{1}{r}\frac{\partial (r\tau_{rr})}{\partial r} - \frac{\tau_{\varphi\varphi}}{r} + \frac{\partial \tau_{rz}}{\partial z}\right]\]
\(\tau\): viscous stress components; the \(-\tau_{\varphi\varphi}/r\) term is the <b>hoop-stress</b> term."""),

    card(C2, "Section 2.1.2, p. 10", r"""
What is the dimensional axial momentum equation for axisymmetric flow, in conservation form?""", r"""
\[\frac{\partial w}{\partial t} + \frac{1}{r}\frac{\partial (r u w)}{\partial r} + \frac{\partial (w^2)}{\partial z} = -\frac{1}{\rho}\frac{\partial p}{\partial z} + \frac{1}{\rho}\left[\frac{1}{r}\frac{\partial (r\tau_{rz})}{\partial r} + \frac{\partial \tau_{zz}}{\partial z}\right]\]
It has <b>no hoop-stress term</b>."""),

    card(C2, "Section 2.1.2, p. 10", r"""
Read a momentum equation of the pipe flow as a sentence: which four kinds of terms balance?""", r"""
(<b>local rate of change</b>) + (<b>convection</b>) = (<b>pressure force</b>) + (viscous force) — Newton's second law per unit mass for the fluid in a control volume."""),

    card(C2, "Section 2.1.2, p. 10", r"""
What do the terms \(\partial u/\partial t\) and \(\partial w/\partial t\) represent physically?""", r"""
<b>Local (unsteady) acceleration</b>: the rate of change of momentum stored in a fixed control volume. It vanishes at steady state."""),

    card(C2, "Section 2.1.2, p. 10", r"""
What do the convective terms such as \(\frac{1}{r}\frac{\partial (r u^2)}{\partial r}\) and \(\frac{\partial (u w)}{\partial z}\) represent physically?""", r"""
<b>Convective transport</b>: momentum carried into and out of the control volume <b>by the flow itself</b> (advection by \(u\) and \(w\)). They are non-linear (velocity × velocity)."""),

    card(C2, "Section 2.1.2, p. 10", r"""
What does the term \(-\frac{1}{\rho}\frac{\partial p}{\partial z}\) represent physically?""", r"""
The <b>pressure-gradient force</b> per unit mass: the driving force that pushes fluid from high to low pressure."""),

    card(C2, "Section 2.1.2, p. 10", r"""
What do the stress-divergence terms \(\frac{1}{\rho}\big[\frac{1}{r}\frac{\partial (r\tau_{rr})}{\partial r} + \frac{\partial \tau_{rz}}{\partial z}\big]\) represent physically?""", r"""
The <b>viscous (diffusive) force</b> per unit mass: the net effect of <b>internal friction</b> spreading momentum from fast- to slow-moving fluid."""),

    card(C2, "Section 2.1.2, p. 10", r"""
Where does the term \(-\tau_{\varphi\varphi}/(\rho r)\) in the radial momentum equation come from?""", r"""
It is a <b>curvature ("hoop-stress") term</b> unique to cylindrical coordinates: the circumferential stress \(\tau_{\varphi\varphi}\) acts on a surface whose area changes with \(r\). There is <b>no Cartesian analogue</b>."""),

    card(C2, "Section 2.1.2, p. 10", r"""
For a Newtonian fluid, what is the radial normal stress \(\tau_{rr}\)?""", r"""
\(\tau_{rr} = 2\mu \dfrac{\partial u}{\partial r}\) — the <b>radial normal stress</b>, proportional to the radial stretching rate. \(\mu\): dynamic viscosity."""),

    card(C2, "Section 2.1.2, p. 10", r"""
For a Newtonian fluid in axisymmetric flow, what is the hoop (circumferential) normal stress \(\tau_{\varphi\varphi}\)?""", r"""
\(\tau_{\varphi\varphi} = 2\mu \dfrac{u}{r}\) — a ring of fluid moving outward with \(u\) is <b>stretched circumferentially</b> at rate \(u/r\)."""),

    card(C2, "Section 2.1.2, p. 10", r"""
For a Newtonian fluid, what is the axial normal stress \(\tau_{zz}\)?""", r"""
\(\tau_{zz} = 2\mu \dfrac{\partial w}{\partial z}\) — the <b>axial normal stress</b>."""),

    card(C2, "Section 2.1.2, p. 10", r"""
For a Newtonian fluid in \((r,z)\), what is the shear stress \(\tau_{rz}\)?""", r"""
\(\tau_{rz} = \mu\left(\dfrac{\partial u}{\partial z} + \dfrac{\partial w}{\partial r}\right)\) — the <b>shear stress</b>; in developed pipe flow it reduces to \(\mu\,\partial w/\partial r\)."""),

    # ------------------------------------------------------------------ energy
    card(C2, "Section 2.1.3, p. 11", r"""
What is the dimensional energy equation for the axisymmetric pipe flow?""", r"""
\[\frac{\partial T}{\partial t} + \frac{1}{r}\frac{\partial (r u T)}{\partial r} + \frac{\partial (w T)}{\partial z} = \frac{\lambda}{\rho c_v}\left[\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial T}{\partial r}\right) + \frac{\partial^2 T}{\partial z^2}\right]\]
<b>Local change</b> + <b>convection</b> = <b>conduction</b> (Fourier's law); viscous dissipation neglected."""),

    card(C2, "Section 2.1.3, p. 11", r"""
What do the terms \(\frac{1}{r}\frac{\partial (r u T)}{\partial r} + \frac{\partial (w T)}{\partial z}\) in the energy equation represent?""", r"""
<b>Convective transport of heat</b> by the flow: thermal energy carried in and out of the control volume by \(u\) and \(w\)."""),

    card(C2, "Section 2.1.3, p. 11", r"""
What does the right-hand side \(\frac{\lambda}{\rho c_v}\big[\frac{1}{r}\frac{\partial}{\partial r}(r\frac{\partial T}{\partial r}) + \frac{\partial^2 T}{\partial z^2}\big]\) of the energy equation represent?""", r"""
<b>Conductive (diffusive) heat transport</b> according to <b>Fourier's law</b>; the coefficient \(\lambda/(\rho c_v) = \alpha\) is the thermal diffusivity."""),

    # ------------------------------------------------------------------ dimensional BCs
    card(C2, "Section 2.2, p. 11", r"""
Which boundary conditions hold at the pipe inlet \(z = 0\)?""", r"""
\(u = 0\), \(w = W_{\mathrm{in}}\), \(T = T_{\mathrm{in}}\) — all <b>prescribed values</b> (Dirichlet)."""),

    card(C2, "Section 2.2, p. 11", r"""
Which velocity boundary conditions hold at the pipe wall \(r = D/2\)?""", r"""
\(u = 0\) (no penetration) and \(w = 0\) (<b>no-slip</b>)."""),

    card(C2, "Section 2.2, p. 11", r"""
What is the thermal boundary condition at the pipe wall \(r = D/2\)?""", r"""
\[\lambda \frac{\partial T}{\partial r}\bigg|_{r = D/2} = q_w\]
Fourier's law with the prescribed <b>wall heat flux</b> \(q_w\) (a Neumann condition)."""),

    card(C2, "Section 2.2, p. 11", r"""
Why is the wall temperature gradient \(\partial T/\partial r\) positive in the heated pipe?""", r"""
Heat flows <b>into the fluid</b> at the wall, and \(r\) increases outward, so the gradient is positive: the <b>wall is hotter than the centreline</b>."""),

    card(C2, "Section 2.2, p. 11", r"""
Which boundary conditions hold on the centreline \(r = 0\)?""", r"""
<b>Symmetry</b>: \(u = 0\), \(\partial w/\partial r = 0\), \(\partial T/\partial r = 0\)."""),

    card(C2, "Section 2.2, p. 11", r"""
Which boundary conditions hold at the outlet \(z = L\)?""", r"""
<b>Zero gradient</b> for all quantities: \(\partial u/\partial z = 0\), \(\partial w/\partial z = 0\), \(\partial T/\partial z = 0\)."""),

    # ------------------------------------------------------------------ scales
    card(C2, "Section 2.3.1, p. 12", r"""
Which reference length is used to non-dimensionalise the pipe flow?""", r"""
The pipe <b>diameter</b> \(D\)."""),

    card(C2, "Section 2.3.1, p. 12", r"""
Which reference velocity is used to non-dimensionalise the pipe flow?""", r"""
The uniform <b>inlet</b> velocity \(W_{\mathrm{in}}\)."""),

    card(C2, "Section 2.3.1, p. 12", r"""
Which reference pressure is used to non-dimensionalise the pipe flow?""", r"""
The <b>dynamic-pressure</b> scale \(\rho W_{\mathrm{in}}^2\)."""),

    card(C2, "Section 2.3.1, p. 12", r"""
Which reference temperature difference is used to non-dimensionalise the pipe flow?""", r"""
\[\frac{q_w}{\rho c_v W_{\mathrm{in}}}\]
built from the <b>wall heat flux</b> \(q_w\), since the wall temperature is not prescribed."""),

    card(C2, "Section 2.3.1, p. 12", r"""
Which reference time is used to non-dimensionalise the pipe flow?""", r"""
The convective time <b>\(D/W_{\mathrm{in}}\)</b> — the time the inlet flow needs to travel one diameter."""),

    card(C2, "Section 2.3.2, p. 12", r"""
How are the non-dimensional coordinates and time \(r^*\), \(z^*\), \(t^*\) defined?""", r"""
\(r^* = r/D\), \(z^* = z/D\), \(t^* = t\,W_{\mathrm{in}}/D\). Hence the domain is \(0 \le r^* \le 0.5\) and \(0 \le z^* \le 50\): <b>radius 0.5, length 50</b>."""),

    card(C2, "Section 2.3.2, p. 12", r"""
How are the non-dimensional velocities and pressure \(u^*\), \(w^*\), \(p^*\) defined?""", r"""
\(u^* = u/W_{\mathrm{in}}\), \(w^* = w/W_{\mathrm{in}}\), \(p^* = \dfrac{p}{\rho W_{\mathrm{in}}^2}\): velocities scaled by the <b>inlet velocity</b>, pressure by the <b>dynamic pressure</b>."""),

    card(C2, "Section 2.3.2, p. 12", r"""
How is the non-dimensional temperature \(\theta\) defined?""", r"""
\[\theta = \frac{(T - T_{\mathrm{in}})\,\rho\,c_v\,W_{\mathrm{in}}}{q_w}\]
so \(\theta = 0\) exactly at the <b>inlet temperature</b>, and \(\theta\) grows as the wall heats the fluid."""),

    card(C2, "Section 2.3.3, p. 12", r"""
What is the non-dimensional radial momentum equation of the pipe flow?""", r"""
\[\frac{\partial u}{\partial t} + \frac{1}{r}\frac{\partial (r u^2)}{\partial r} + \frac{\partial (u w)}{\partial z} = -\frac{\partial p}{\partial r} + \frac{1}{\mathrm{Re}}\left[\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial u}{\partial r}\right) - \frac{u}{r^2} + \frac{\partial^2 u}{\partial z^2}\right]\]
All quantities non-dimensional; <b>\(1/\mathrm{Re}\)</b> multiplies the viscous terms."""),

    card(C2, "Section 2.3.3, p. 12", r"""
What is the non-dimensional axial momentum equation of the pipe flow?""", r"""
\[\frac{\partial w}{\partial t} + \frac{1}{r}\frac{\partial (r u w)}{\partial r} + \frac{\partial (w^2)}{\partial z} = -\frac{\partial p}{\partial z} + \frac{1}{\mathrm{Re}}\left[\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial w}{\partial r}\right) + \frac{\partial^2 w}{\partial z^2}\right]\]
Unlike the radial equation it has <b>no \(-u/r^2\)</b> term."""),

    card(C2, "Section 2.3.3, p. 12", r"""
What is the non-dimensional energy equation of the pipe flow?""", r"""
\[\frac{\partial \theta}{\partial t} + \frac{1}{r}\frac{\partial (r u \theta)}{\partial r} + \frac{\partial (w \theta)}{\partial z} = \frac{1}{\mathrm{Re}\,\mathrm{Pr}}\left[\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial \theta}{\partial r}\right) + \frac{\partial^2 \theta}{\partial z^2}\right]\]
The diffusion coefficient is <b>\(1/(\mathrm{Re}\,\mathrm{Pr})\)</b>."""),

    card(C2, "Section 2.3.3, p. 12", r"""
Why does the non-dimensional continuity equation keep exactly the dimensional form?""", r"""
Every term contains one velocity divided by one length, so dividing by \(W_{\mathrm{in}}/D\) changes nothing: \(\frac{1}{r}\frac{\partial (r u)}{\partial r} + \frac{\partial w}{\partial z} = 0\). Continuity has <b>no dimensionless parameter</b>."""),

    card(C2, "Section 2.3.3, p. 12", r"""
Which dimensionless coefficient multiplies the viscous terms of the non-dimensional momentum equations?""", r"""
<b>\(1/\mathrm{Re}\)</b> \(= \nu/(W_{\mathrm{in}} D)\): the non-dimensional momentum diffusivity. Large \(\mathrm{Re}\) means weak viscous diffusion relative to convection."""),

    card(C2, "Section 2.3.3, p. 12", r"""
Which dimensionless coefficient multiplies the conduction term of the non-dimensional energy equation?""", r"""
<b>\(1/(\mathrm{Re}\,\mathrm{Pr})\)</b> \(= \alpha/(W_{\mathrm{in}} D)\), the non-dimensional thermal diffusivity (\(\mathrm{Re}\,\mathrm{Pr}\) is the Péclet number). With \(\mathrm{Pr} = 5\), heat diffuses five times more slowly than momentum."""),

    card(C2, "Section 2.3.3, p. 12", r"""
Why does the pressure term of the non-dimensional momentum equations carry no coefficient?""", r"""
Pressure is scaled with <b>\(\rho W_{\mathrm{in}}^2\)</b>, so \(\frac{1}{\rho}\frac{\partial p}{\partial z}\) becomes \(\frac{W_{\mathrm{in}}^2}{D}\frac{\partial p^*}{\partial z^*}\) — the same factor as the convective terms, which cancels."""),

    card(C2, "Section 2.3.4, p. 12", r"""
What are the non-dimensional inlet conditions at \(z = 0\)?""", r"""
\(u = 0\), \(w = 1\), \(\theta = 0\) — <b>all Dirichlet</b>."""),

    card(C2, "Section 2.3.4, p. 12", r"""
What are the non-dimensional boundary conditions at the wall \(r = 1/2\)?""", r"""
\(u = 0\), \(w = 0\) (<b>no-slip</b>), and \(\partial\theta/\partial r = \mathrm{Re}\,\mathrm{Pr}\) (heat flux)."""),

    card(C2, "Section 2.3.4, p. 12", r"""
Derive the non-dimensional wall condition \(\partial\theta/\partial r^*\) from \(\lambda\,\partial T/\partial r|_{\mathrm{wall}} = q_w\).""", r"""
\[\frac{\partial\theta}{\partial r^*} = D\,\frac{\rho c_v W_{\mathrm{in}}}{q_w}\,\frac{\partial T}{\partial r} = D\,\frac{\rho c_v W_{\mathrm{in}}}{q_w}\cdot\frac{q_w}{\lambda} = \frac{\rho c_v W_{\mathrm{in}} D}{\lambda} = \mathbf{\mathrm{Re}\,\mathrm{Pr}}\]
(using the definitions of \(\theta\) and \(r^* = r/D\)). The last step holds because \(\rho c_v W_{\mathrm{in}} D/\lambda = \frac{\rho W_{\mathrm{in}} D}{\mu}\cdot\frac{\mu c_v}{\lambda}\) = <b>Re times Pr</b>."""),

    card(C2, "Section 2.3.4, p. 12", r"""
What is the numerical value of the non-dimensional wall temperature gradient \(\partial\theta/\partial r^*\) in the simulation?""", r"""
\(\mathrm{Re}\,\mathrm{Pr} = 100 \times 5 = \mathbf{500}\). It is <b>not \(\pm 1\)</b>: the reference length and temperature scales do not cancel."""),

    card(C2, "Section 2.3.4, p. 12", r"""
What are the non-dimensional centreline conditions at \(r = 0\)?""", r"""
<b>Symmetry</b>: \(u = 0\), \(\partial w/\partial r = 0\), \(\partial\theta/\partial r = 0\)."""),

    card(C2, "Section 2.3.4, p. 12", r"""
What are the non-dimensional outlet conditions at \(z = 50\)?""", r"""
<b>Zero axial gradient</b>: \(\partial u/\partial z = 0\), \(\partial w/\partial z = 0\), \(\partial\theta/\partial z = 0\)."""),
]
