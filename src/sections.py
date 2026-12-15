"""Definitions, assumptions and operations for the calculation reports.

These strings specify the problem and the notation. The result fields,
sample tables, residuals and statuses are populated by the numerical run.
"""

FRAME = (r"Use the Eulerian orthonormal frame $e_{\hat0}=n=\partial_t-\beta\partial_x$, "
         r"$e_{\hat i}=\partial_i$, $i=x,y,z$. Hats $0,1,2,3$ label $n,x,y,z$.")
CURV = (r"Use $R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}"
        r"+\Gamma^a_{ce}\Gamma^e_{db}-\Gamma^a_{de}\Gamma^e_{cb}$.")
SPHERE = (r"Set $\xi=x-x_s(t)$, $r_s^2=\xi^2+y^2+z^2$, $v_s=\dot x_s$ and "
          r"$\beta=-v_s f(r_s)$.")
AXES = (r"Set $q=\beta_y^2+\beta_z^2$. A point with $q=0$ can still have nonzero second derivatives.")
LIMIT = (r"Each condition implies $G(k,k)\ge0$ in the null limit. At $q=0$, the axial values "
         r"$\pm 2G_{\hat0\hat1}$ must both vanish. "
         r"Their tangential derivatives must vanish as well. Thus all off-diagonal entries vanish "
         r"and the remaining matrix is $\mathrm{diag}(0,0,w,w)$. Here $U_i$ denotes component $i$ of the frame vector $U$.")
KDEF = r"Use $\beta^i=(\beta,0,0)$, $K_{ij}=(\partial_i\beta^j+\partial_j\beta^i)/2$ and $K=\delta^{ij}K_{ij}$."
PROFILE = (r"With $u=r_s/R$ and $\kappa=\sigma R$, use "
           r"$f(u)=[\tanh(\kappa(u+1))-\tanh(\kappa(u-1))]/(2\tanh\kappa)$.")

# Each tuple specifies Definition, Convention, Calculation. TeX is used
# for input identities only. No previously typeset document is an input.
SECTIONS = {
 1: (r"The metric is the quadratic form on coordinate displacements. Its inverse satisfies "
     r"$g^{\mu\lambda}g_{\lambda\nu}=\delta^\mu_\nu$.",
     SPHERE + r" The lapse is unity and each spatial slice is Euclidean.",
     r"Write the interval in the coframe $(dt,dx+\beta\,dt,dy,dz)$. If $C$ maps coordinate "
     r"increments to this coframe, multiply $C^{\mathsf T}\eta C$ with $\eta=\mathrm{diag}(-1,1,1,1)$, "
     r"invert the matrix and raise $n_\mu=(-1,0,0,0)$."),
 2: (r"The Levi-Civita connection is the unique torsion-free connection compatible with the metric.",
     r"Write $0,1,2,3$ for $t,x,y,z$. The lower pair is symmetric. Each nonzero pair appears once.",
     r"Differentiate the metric before contracting with its inverse."
     r"\[\Gamma^\mu{}_{\nu\lambda}=\tfrac12 g^{\mu\rho}"
     r"(\partial_\nu g_{\lambda\rho}+\partial_\lambda g_{\nu\rho}-\partial_\rho g_{\nu\lambda}).\]"),
 3: (r"The Riemann tensor measures the commutator of covariant derivatives on a vector. "+CURV,
     FRAME,
     r"Form the coordinate connection, differentiate, and lower the first index with $g$. "
     r"Project all four slots onto the frame. Keep the nonzero representatives under pair "
     r"antisymmetry and pair exchange. The first Bianchi identity also relates these entries."),
 4: (r"The Ricci tensor $R_{\mu\nu}=R^\lambda{}_{\mu\lambda\nu}$ contracts the first "
     r"and third curvature indices. "+CURV,
     FRAME,
     r"Contract in coordinates, then compute $R_{\hat a\hat b}=e^\mu_{\hat a}e^\nu_{\hat b}R_{\mu\nu}$. "
     r"Check against a contraction of the projected curvature with $\eta^{\hat a\hat b}$."),
 5: (r"The Einstein tensor is $G_{\mu\nu}=R_{\mu\nu}-\tfrac12 g_{\mu\nu}R$, "
     r"where $R=g^{\alpha\beta}R_{\alpha\beta}$ and $R_{\mu\nu}=R^\lambda{}_{\mu\lambda\nu}$. "
     r"The curvature operator is $[\nabla_\mu,\nabla_\nu]V^\alpha=R^\alpha{}_{\rho\mu\nu}V^\rho$.",
     r"The data fields \texttt{G\_dd} and \texttt{G\_frame} store the unhatted and hatted components, respectively. Unhatted components refer to the coordinate basis $(\partial_t,\partial_x,\partial_y,\partial_z)$. "+FRAME,
     r"Subtract the trace term in coordinates. Put the four frame vectors in the columns of $P$. "
     r"Both indices are covariant, so $G_{\hat a\hat b}=(P^{\mathsf T}G P)_{\hat a\hat b}$. "
     r"In particular $G_{\hat0\hat0}=G_{tt}-2\beta G_{tx}+\beta^2G_{xx}$."),
 6: (r"The Ricci scalar is $R=g^{\mu\nu}R_{\mu\nu}$ with $R_{\mu\nu}=R^\lambda{}_{\mu\lambda\nu}$.",
     FRAME + r" Use $[\nabla_c,\nabla_d]V^a=R^a{}_{bcd}V^b$. Write $q=\beta_y^2+\beta_z^2$ and $Q=\partial_x(\beta_t-\beta\beta_x)$.",
     r"Take the coordinate trace and the signed sum "
     r"$-R_{\hat0\hat0}+\sum_{i=1}^3R_{\hat i\hat i}$. Compare both with the negative trace of the Einstein tensor."),
 7: (r"The Weyl tensor is the trace-free part of the four-dimensional curvature. "
     r"Define the Schouten tensor $S_{ab}=(R_{ab}-Rg_{ab}/6)/2$.",
     FRAME + r" Use $R^a{}_{bcd}V^b=[\nabla_c,\nabla_d]V^a$ in coordinates.",
     r"Evaluate $C_{abcd}=R_{abcd}-g_{ac}S_{bd}+g_{ad}S_{bc}+g_{bc}S_{ad}-g_{bd}S_{ac}$. "
     r"Project all indices and group equivalent nonzero components. Trace relations still apply."),
 8: (r"Form $I_R=R_{ab}R^{ab}$, $I_K=R_{abcd}R^{abcd}$ and $I_C=C_{abcd}C^{abcd}$, "
     r"where $C$ denotes the Weyl tensor.",
     r"Use $D=\partial_t-\beta\partial_x$, $Q=\partial_x(D\beta)$ and "
     r"$U_A=D\beta_A-2\beta_x\beta_A$ for $A=y,z$.",
     r"In an orthonormal frame multiply each squared component by one minus sign per time index. "
     r"Repeat in coordinates and re-expand the three abbreviations. The independent identity is "
     r"$I_K-I_C-2I_R+R^2/3=0$."),
 9: (r"The two Bianchi identities test the cyclic sums $R_{a[bcd]}$ and "
     r"$\nabla_{[e}R^a{}_{|b|cd]}$ for the Levi-Civita connection.",
     FRAME + r" The differential test uses coordinate indices $0,1,2,3$ for $t,x,y,z$.",
     r"Cycle the last three curvature slots for the first sum. In the second, add "
     r"$\nabla_e R^a{}_{bcd}$, $\nabla_c R^a{}_{bde}$ and $\nabla_d R^a{}_{bec}$. "
     r"Include the connection on all four slots. The example uses a nontrivial cycle."),
 10: (r"The contracted Bianchi identity states that $G^\mu{}_\nu=R^\mu{}_\nu-\delta^\mu_\nu R/2$ "
      r"has zero covariant divergence.",
      r"Use $R_{\mu\nu}=R^a{}_{\mu a\nu}$ from $[\nabla_a,\nabla_\nu]$ and a $C^3$ shift. Raise the first index with $g^{\mu\nu}$. ",
      r"Compute $\partial_\mu G^\mu{}_\nu+\Gamma^\mu_{\mu\lambda}G^\lambda{}_\nu"
      r"-\Gamma^\lambda_{\mu\nu}G^\mu{}_\lambda$ for each $\nu$. Independently compare "
      r"$2\nabla^\mu R_{\mu\nu}$ with $\partial_\nu R$."),
 11: (r"The radial shape function interpolates between the bubble center and the asymptotic region. "+PROFILE,
      r"$R>0$ is the wall radius, $\sigma>0$ is an inverse length and $v_s$ is the center speed.",
      r"Rewrite the difference of hyperbolic tangents in terms of hyperbolic cosines, differentiate with respect to $u$ "
      r"and evaluate the center, the wall and the limit at infinity."),
 12: (r"Eulerian observers follow the future unit normal to $t=\mathrm{const}$. Their acceleration is "
      r"$a^\mu=n^\nu\nabla_\nu n^\mu$.",
      SPHERE + r" Use $f(0)=1$. The coframe is ordered as $(dt,dx+\beta\,dt,dy,dz)$.",
      r"Raise $n_\mu=-\partial_\mu t$ and add the connection term to $n^\nu\partial_\nu n^\mu$. "
      r"On the central trajectory substitute $dx=v_s\,dt$ in the interval."),
 13: (r"Extrinsic curvature measures the change of the spatial metric $\gamma$ along its normal, "
      r"$K_{ij}=-\tfrac12\mathcal L_n\gamma_{ij}$.",
      r"Take $n=\partial_t-\beta\partial_x$, $\gamma_{ij}=\delta_{ij}$ and $\beta^i=(\beta,0,0)$.",
      r"Project $-\nabla_\mu n_\nu$ onto the slice. Check against the symmetric part of "
      r"$\partial_i\beta_j$ and against the spatial Gauss equation "
      r"$R_{ijkl}=K_{ik}K_{jl}-K_{il}K_{jk}$."),
 14: (r"The expansion $\Theta=\nabla_\mu n^\mu$ is the fractional rate of change of a comoving volume.",
      SPHERE + r" Set $n=\partial_t-\beta\partial_x$ and $f'=df/dr_s$.",
      r"Evaluate $\partial_\mu(\sqrt{-g}\,n^\mu)/\sqrt{-g}$, differentiate the profile at fixed time "
      r"and reflect $\xi$ to check the sign across the center."),
 15: (r"Shear is the symmetric trace-free part of the projected normal gradient $L_{ij}=\nabla_i n_j$.",
      r"Use $n=\partial_t-\beta\partial_x$, $\Theta=\mathrm{tr}\,L$ and the Euclidean spatial metric.",
      r"Subtract $\Theta\delta_{ij}/3$ from $L_{(ij)}$, take the trace and contract both indices. "
      r"Diagonalize the special case $(\beta_x,\beta_y,\beta_z)=(0,\ell,0)$."),
 16: (r"Vorticity $\omega_{ij}=\nabla_{[i}n_{j]}$ is the antisymmetric part of the spatially projected normal gradient.",
      r"Use $n^\flat=-dt$ and $\boldsymbol\beta=(\beta,0,0)$. Antisymmetrization includes a factor $1/2$.",
      r"Take the antisymmetric part of the covariant derivative and project onto the slice. "
      r"Separately compute the ordinary three-dimensional curl of the shift."),
 17: (r"Raychaudhuri's equation relates the normal derivative of the expansion to deformation and spacetime curvature.",
      r"Use $D=n^\mu\partial_\mu=\partial_t-\beta\partial_x$, $\Theta=\nabla_\mu n^\mu$. "
      r"Shear and rotation squares denote full spatial contractions.",
      r"Compute $D\Theta$ directly. For this geodesic congruence compare with "
      r"$-\Theta^2/3-\sigma_{ij}\sigma^{ij}+\omega_{ij}\omega^{ij}-R_{\mu\nu}n^\mu n^\nu$."),
 18: (r"The Hamiltonian constraint is the normal projection of the Einstein tensor. "
      r"Write $8\pi\rho=G_{\mu\nu}n^\mu n^\nu$.",
      KDEF + r" Use $n=\partial_t-\beta\partial_x$.",
      r"Subtract the squared tensor norm from the squared trace, counting both entries of each off-diagonal pair. "
      r"Compare this expression with $16\pi\rho$ since the spatial scalar curvature vanishes."),
 19: (r"The momentum density is the mixed projection $8\pi j_i=-G_{\mu i}n^\mu$ with "
      r"$n=\partial_t-\beta\partial_x$.",
      KDEF,
      r"Differentiate each column of $K_{ij}$ and subtract the gradient of its trace. "
      r"Compare $\partial^j K_{ji}-\partial_i K$ with $8\pi j_i$ in the order $(x,y,z)$."),
 20: (r"The evolution operator on the extrinsic curvature is $\mathcal D K_{ij}=(\partial_t-\mathcal L_{\boldsymbol\beta})K_{ij}$.",
      KDEF + r" Use $R_{ij}=R^\mu{}_{i\mu j}$ from $[\nabla_\mu,\nabla_j]$ in four dimensions.",
      r"Subtract $\beta\partial_xK_{ij}+K_{xj}\partial_i\beta+K_{ix}\partial_j\beta$ from $\partial_tK_{ij}$. "
      r"Check the result against $K K_{ij}-2K_{ik}K^k{}_j-R_{ij}$ by trace reversal."),
 21: (r"The energy measured per unit proper volume by the Eulerian observer is "
      r"$\rho=G_{\mu\nu}n^\mu n^\nu/(8\pi)$.",
      SPHERE + r" Use $n=\partial_t-\beta\partial_x$ and $f'=df/dr_s$.",
      r"Contract both indices before substituting the radial profile. Evaluate "
      r"$q=\beta_y^2+\beta_z^2$ by the chain rule for $r_s>0$. Use continuity at the center."),
 22: (r"Integrate the Eulerian density over a Euclidean slice, $E=\int\rho\,d^3x$, "
      r"where $\rho=-(\beta_y^2+\beta_z^2)/(32\pi)$.",
      r"Set $\beta=-v_s f(u)$ with $v_s$ fixed. "+PROFILE,
      r"Integrate $\sin^2\theta$ over solid angle about the $x$ axis. Compute "
      r"$I=\int_0^\infty u^2 f_u^2\,du$ both radially and with $w=\kappa(u-1)$. "
      r"For $\kappa\gg1$ use $\int_{-\infty}^\infty\mathrm{sech}^4 w\,dw$ in the wall."),
 23: (r"The weak energy condition requires $G(U,U)\ge0$ for every timelike vector $U$.",
      FRAME + r" "+AXES,
      PROFILE+r" Take $\beta=-v_s f$ with $r_s$ the radius about the center. Test the normal, which rules out $q>0$. "
      r"Sample the equator at $r_s=R$, "
      r"$\kappa=\sigma R>0$, $v_s>0$. "+LIMIT+r" Test the remaining quadratic form on arbitrary timelike vectors."),
 24: (r"The dominant energy condition requires $J^a=-G^a{}_b U^b$ to be future causal or zero for every future timelike $U$.",
      FRAME+r" "+AXES,
      r"For $U=n$, reject $q>0$ by the sign of the time component. "+LIMIT+r" Evaluate $J^2$ for the unnormalized transverse observer $(2,0,1,0)$."),
 25: (r"The null energy condition is $G(k,k)\ge0$ for every null vector $k$.",
      FRAME + r" "+AXES,
      r"Average the contractions for $k_\pm=(1,\pm1,0,0)$. A negative mean rules out the condition. At $q=0$ use "
      r"$(1,\pm\sqrt{1-l^2-m^2},l,m)$. At each pole the value and its first derivatives must vanish at a nonnegative minimum. "
      r"Here $(a,p,r)$ are the time--space entries and $(u,v)$ the $xy,xz$ entries in the frame. "
      r"The row of zeros gives their necessary values, before testing the sign of $w$. "
      r"Use the transverse null vector $(1,0,1,0)$ to bound the remaining entry."),
 26: (r"The strong energy condition requires $R(U,U)\ge0$ for every timelike vector $U$.",
      FRAME + r" "+AXES,
      r"Use $U_\pm=(1,\pm(1-\epsilon),0,0)$ for $0<\epsilon<1$ and take the null limit. A negative axial mean excludes $q>0$. "
      +LIMIT+r" Trace reverse the remaining Einstein matrix and contract with $U$."),
 27: (r"An axial null tangent has the form $k=(1,dx/dt,0,0)$, parameterized by coordinate time.",
      r"The signs label the two local propagation directions. A spherical profile has $\beta_y=\beta_z=0$ on its axis.",
      r"Solve $g(k,k)=0$ and evaluate $k^\nu\nabla_\nu k^\mu$ before imposing axial symmetry. "
      r"A term parallel to $k$ changes its parameter, while a transverse term deflects the ray."),
 28: (r"A stationary forward ray has fixed comoving position $u=(x-x_s)/R$ along the positive axis.",
      r"Here $v_s$ is constant, $\tau=t/R$, $u\ge0$ and the finite root requires $v_s>1$. "+PROFILE,
      r"Set $\beta=-v_s f$. Use the forward null speed to form $du/d\tau$. Solve its zero in $\cosh(2\kappa u)$, "
      r"compare with a bracketed numerical root and evaluate the slope $v_s f_u$ there."),
 29: (r"A Cauchy slice intersects each inextendible causal curve exactly once. A temporal function has a timelike gradient.",
      r"Assume a smooth metric on $\mathbb R\times\mathbb R^3$ with complete slices and a shift bounded on each finite time interval.",
      r"Test $g^{tt}$ and the norm of $V=(1,u_x,u_y,u_z)$. Completing the square for $g(V,V)\le0$ "
      r"bounds $|\mathbf u|$ by $1+|\beta|$. A finite time endpoint would then have a spatial limit and admit an extension."),
 30: (r"The tidal matrix $\mathcal R_{ij}=R_{\hat i\hat0\hat j\hat0}$ maps a separation vector to minus its relative acceleration.",
      FRAME+r" Use $[\nabla_c,\nabla_d]V^a=R^a{}_{bcd}V^b$. For the sample take $v_s=R=1$, $\sigma R=8$ and $x=x_s$, $z=0$.",
      r"Set $K_{ij}=(\partial_i\beta^j+\partial_j\beta^i)/2$ with $\beta^i=(\beta,0,0)$. Diagonalize the symmetric curvature block along the equator. Check that the sum of its eigenvalues is $R_{\hat0\hat0}$ "
      r"and compare the matrix with $(\partial_t-\mathcal L_{\boldsymbol\beta})K_{ij}+K_{ik}K^k{}_j$."),
 31: (r"Planar vacuum requires all components of the Einstein tensor to vanish on an open region with $\beta=\beta(t,x)$.",
      FRAME + r" Define $D=\partial_t-\beta\partial_x$ and $Q=\partial_x(D\beta)$.",
      r"Suppress transverse dependence before evaluating derivatives. Compare the transverse diagonal with $Q$ "
      r"and test $\beta=H(t)x$. Integrating $Q=0$ leaves a function of time fixed by boundary data."),
 32: (r"Compare the coordinate duration $\Delta t$ with the proper duration $\Delta\tau$ of a one-way journey.",
      r"At the center $\beta=-v_s$ and $dx=v_s\,dt$. Use flat end legs of length $d$ at speed $0<v_0<1$. The middle leg covers $L$ with accelerations $+a,-a$ "
      r"over equal times $h$. Ignore switching intervals.",
      r"Solve $2\int_0^h at\,dt=L$. Integrate the central clock using $d\tau=dt$ and the coast clock using "
      r"$d\tau=\sqrt{1-v_0^2}\,dt$. The example uses $(L,d,v_0,a)=(100,1,0.8,4)$ in light-years and years."),
 33: (r"An affinely parameterized light ray satisfies $\nabla_k k=0$ and has null Hamiltonian $\mathcal H=g^{\mu\nu}p_\mu p_\nu/2$.",
      FRAME+r" Use $p_\mu=g_{\mu\nu}k^\nu$, $R=1$, $\sigma R=4$ and $v_s=0.6$. Launch at the origin with "
      r"Eulerian components $(1,0.8,0.48,0.36)$.",
      r"Integrate the connection equation and Hamilton's equations separately to $\lambda=3$. "
      r"Compare positions at 151 points and monitor $p_t+v_s p_x$. The graph uses $\xi=x-v_st$, $\rho^2=y^2+z^2$."),
 34: (r"The Arnowitt--Deser--Misner (ADM) energy is the asymptotic surface integral of "
      r"$V_i=\partial_j\gamma_{ij}-\partial_i\gamma_{jj}$ with prefactor $1/(16\pi)$.",
      r"Use Cartesian asymptotically flat slices, outward unit normal $s^i$ and $\gamma_{ij}$ induced at $dt=0$.",
      r"Differentiate the spatial metric and contract with $s^i$ before taking the large-sphere limit. "
      r"Compare with $\rho=G(n,n)/(8\pi)$, $n=\partial_t-\beta\partial_x$. For the falloff test take "
      r"$\beta=-v_s f$, $r_s^2=(x-x_s)^2+y^2+z^2$. "+PROFILE),
}
