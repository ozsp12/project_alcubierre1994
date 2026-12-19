"""Definitions, assumptions and operations for the calculation reports.

These strings specify the problem and the notation. The result fields,
sample tables, residuals and statuses are populated by the numerical run.
"""

FRAME = (r"We use the Eulerian frame, "
         r"\rowmath{e_{\hat0}=n=\partial_t-\beta\partial_x,\qquad e_{\hat i}=\partial_i,\quad i=1,2,3.}")
CURV = (r"Our convention for the curvature is "
        r"\rowmath{R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}"
        r"+\Gamma^a_{ce}\Gamma^e_{db}-\Gamma^a_{de}\Gamma^e_{cb}.}")
SPHERE = (r"We measure distance from the moving center and prescribe "
          r"\rowmath{\xi=x-x_s(t),\qquad r_s^2=\xi^2+y^2+z^2,\qquad v_s=\dot x_s,\qquad\beta=-v_s f(r_s).}")
AXES = (r"The squared transverse gradient $q=\beta_y^2+\beta_z^2$ may vanish even when second derivatives survive.")
LIMIT = (r"The null limit requires both axial contractions to be nonnegative. When $q=0$ their sum is zero, "
         r"so both vanish. Stationarity at the two minima eliminates the mixed entries. "
         r"The remaining frame matrix is diagonal, with entries $(0,0,w,w)$. "
         r"We denote the frame components of the tangent by $U_i$.")
KDEF = (r"The Euclidean slice metric gives "
        r"\rowmath{\beta^i=(\beta,0,0),\qquad K_{ij}=\tfrac12(\partial_i\beta^j+\partial_j\beta^i),"
        r"\qquad K=\delta^{ij}K_{ij}.}")
PROFILE = (r"The normalized profile is "
           r"\rowmath{u=r_s/R,\qquad\kappa=\sigma R,\qquad "
           r"f(u)=\frac{\tanh[\kappa(u+1)]-\tanh[\kappa(u-1)]}{2\tanh\kappa}.}")

# Each tuple specifies Definition, Convention, Calculation. TeX is used
# for input identities only. No previously typeset document is an input.
SECTIONS = {
 1: (r"The metric is the quadratic form on coordinate displacements. Its inverse satisfies "
     r"\rowmath{g^{\mu\lambda}g_{\lambda\nu}=\delta^\mu_\nu.}",
     SPHERE + r" The lapse is unity and each spatial slice is Euclidean.",
     r"The interval is diagonal in the coframe $(dt,dx+\beta\,dt,dy,dz)$. If $C$ maps coordinate "
     r"increments to this coframe, then \rowmath{g=C^{\mathsf T}\eta C,\qquad\eta=\mathrm{diag}(-1,1,1,1).} "
     r"The inverse matrix raises the index of $n_\mu=(-1,0,0,0)$."),
 2: (r"The Levi-Civita connection is the unique torsion-free connection compatible with the metric.",
     r"Indices $0,1,2,3$ correspond to $t,x,y,z$. Symmetry in the lower indices allows us to list each nonzero pair once.",
     r"Contracting the metric derivatives with the inverse metric gives"
     r"\rowmath{\Gamma^\mu{}_{\nu\lambda}=\tfrac12 g^{\mu\rho}"
     r"(\partial_\nu g_{\lambda\rho}+\partial_\lambda g_{\nu\rho}-\partial_\rho g_{\nu\lambda}).}"),
 3: (r"The Riemann tensor measures the commutator of covariant derivatives on a vector. "+CURV,
     FRAME,
     r"After evaluating the curvature in coordinates, we lower the first index with $g$ "
     r"and project all four indices onto the frame. We group nonzero entries by pair "
     r"antisymmetry and pair exchange. The first Bianchi identity also relates these entries."),
 4: (r"The Ricci tensor contracts the first "
     r"and third curvature indices. "+CURV,
     FRAME,
     r"We contract in coordinates and project both indices, \rowmath{R_{\mu\nu}=R^\lambda{}_{\mu\lambda\nu},\qquad R_{\hat a\hat b}=e^\mu_{\hat a}e^\nu_{\hat b}R_{\mu\nu}.}"),
 5: (r"Trace reversal of the Ricci tensor gives the Einstein tensor, "
     r"\rowmath{R_{\mu\nu}=R^\lambda{}_{\mu\lambda\nu},\qquad R=g^{\mu\nu}R_{\mu\nu},\qquad "
     r"G_{\mu\nu}=R_{\mu\nu}-\tfrac12 g_{\mu\nu}R.}",
     r"The fields \texttt{G\_dd} and \texttt{G\_frame} store coordinate and frame components. "+FRAME,
     r"The columns of $P$ are the frame vectors in coordinates. Projecting both indices gives "
     r"\rowmath{[G_{\hat a\hat b}]=P^{\mathsf T}G P,\qquad G_{\hat0\hat0}=G_{tt}-2\beta G_{tx}+\beta^2G_{xx}.}"),
 6: (r"The Ricci scalar is the metric trace of the Ricci tensor. Its value is independent of the basis.",
     FRAME + r"We distinguish the transverse gradient from the longitudinal derivative, "
     r"\rowmath{q=\beta_y^2+\beta_z^2,\qquad Q=\partial_x(\beta_t-\beta\beta_x).}",
     r"Raising a time index in the frame reverses its sign. Both traces must give the same scalar, "
     r"\rowmath{R=g^{\mu\nu}R_{\mu\nu}=-R_{\hat0\hat0}+\sum_{i=1}^3 R_{\hat i\hat i}=-G^\mu{}_\mu.}"),
 7: (r"The Weyl tensor retains the part of the curvature with vanishing traces. The Schouten tensor "
     r"collects the Ricci terms to be removed.",
     FRAME + r"We use the sign convention \rowmath{R^a{}_{bcd}V^b=[\nabla_c,\nabla_d]V^a.}",
     r"After subtracting the traces we group equivalent components in the frame. In four dimensions "
     r"\rowmath{S_{ab}=\tfrac12(R_{ab}-Rg_{ab}/6),\qquad "
     r"C_{abcd}=R_{abcd}-g_{ac}S_{bd}+g_{ad}S_{bc}+g_{bc}S_{ad}-g_{bd}S_{ac}.}"),
 8: (r"The Ricci, Riemann and Weyl tensors give three quadratic contractions, "
     r"\rowmath{I_R=R_{ab}R^{ab},\qquad I_K=R_{abcd}R^{abcd},\qquad I_C=C_{abcd}C^{abcd}.}",
     r"The normal derivative acts on the transverse slopes in "
     r"\rowmath{D=\partial_t-\beta\partial_x,\quad Q=\partial_x(D\beta),\quad "
     r"U_A=D\beta_A-2\beta_x\beta_A,\qquad A=y,z.}",
     r"Each time index in the frame contraction contributes a minus sign. We compare the coordinate "
     r"and frame results and test the four-dimensional identity "
     r"\rowmath{I_K-I_C-2I_R+R^2/3=0.}"),
 9: (r"The two Bianchi identities test the cyclic sums $R_{a[bcd]}$ and "
     r"$\nabla_{[e}R^a{}_{|b|cd]}$ for the Levi-Civita connection.",
     FRAME + r" The differential test uses coordinate indices $0,1,2,3$ for $t,x,y,z$.",
     r"The first sum cycles the last three curvature indices. The second combines "
     r"$\nabla_e R^a{}_{bcd}$, $\nabla_c R^a{}_{bde}$ and $\nabla_d R^a{}_{bec}$. "
     r"Each derivative includes connection terms for all four tensor indices."),
 10: (r"The contracted Bianchi identity states that the covariant divergence of the Einstein tensor vanishes.",
      r"For a shift with three continuous derivatives we contract the Riemann tensor and raise the first index, "
      r"\rowmath{R_{\mu\nu}=R^a{}_{\mu a\nu},\qquad G^\mu{}_\nu=R^\mu{}_\nu-\tfrac12\delta^\mu_\nu R.}",
      r"The connection acts with opposite signs on the two indices. We check both equivalent forms, "
      r"\rowmath{\partial_\mu G^\mu{}_\nu+\Gamma^\mu_{\mu\lambda}G^\lambda{}_\nu"
      r"-\Gamma^\lambda_{\mu\nu}G^\mu{}_\lambda=0,\qquad 2\nabla^\mu R_{\mu\nu}=\partial_\nu R.}"),
 11: (r"The radial shape function interpolates between the bubble center and the asymptotic region. "+PROFILE,
      r"$R>0$ is the wall radius, $\sigma>0$ is an inverse length and $v_s$ is the center speed.",
      r"Writing the difference of hyperbolic tangents as a quotient of hyperbolic functions simplifies differentiation with respect to $u$. "
      r"We evaluate the profile at the center and the wall and take its limit at infinity."),
 12: (r"Eulerian observers follow the future unit normal to $t=\mathrm{const}$. Their acceleration is "
      r"\rowmath{a^\mu=n^\nu\nabla_\nu n^\mu.}",
      SPHERE + r" The profile satisfies $f(0)=1$. The coframe is ordered as $(dt,dx+\beta\,dt,dy,dz)$.",
      r"Raising $n_\mu=-\partial_\mu t$ gives the tangent whose acceleration includes both $n^\nu\partial_\nu n^\mu$ and the connection term. "
      r"On the central trajectory $dx=v_s\,dt$ cancels the shift in the interval."),
 13: (r"Extrinsic curvature measures the change of the spatial metric $\gamma$ along its normal, "
      r"\rowmath{K_{ij}=-\tfrac12(\mathcal L_n\gamma)_{ij}.}",
      r"We use Cartesian spatial coordinates and the future normal, \rowmath{n=\partial_t-\beta\partial_x,\quad\gamma_{ij}=\delta_{ij},\quad\beta^i=(\beta,0,0).}",
      r"The spatial projection of $-\nabla_\mu n_\nu$ equals the symmetric part of "
      r"$\partial_i\beta_j$ and satisfies the Gauss equation "
      r"\rowmath{R_{ijkl}=K_{ik}K_{jl}-K_{il}K_{jk}.}"),
 14: (r"The expansion $\Theta=\nabla_\mu n^\mu$ is the fractional rate of change of a comoving volume.",
      SPHERE + r" A prime denotes a radial derivative.",
      r"The determinant is constant, so only a spatial derivative of the profile contributes to the divergence, \rowmath{n=\partial_t-\beta\partial_x,\qquad\Theta=\frac{\partial_\mu(\sqrt{-g}\,n^\mu)}{\sqrt{-g}}.}"
      r"Reflecting $\xi$ reverses the sign of this derivative."),
 15: (r"Shear is the symmetric trace-free part of the projected normal gradient $L_{ij}=\nabla_i n_j$.",
      r"With Euclidean spatial slices the normal and the expansion satisfy \rowmath{n=\partial_t-\beta\partial_x,\qquad\Theta=\mathrm{tr}\,L.}",
      r"Subtracting $\Theta\delta_{ij}/3$ from $L_{(ij)}$ gives a tensor with zero trace whose self-contraction measures the shear. "
      r"The example takes a single nonzero slope $\beta_y=\ell$."),
 16: (r"Vorticity is the antisymmetric part of the spatially projected normal gradient, \rowmath{\omega_{ij}=\nabla_{[i}n_{j]}.}",
      r"We use $n^\flat=-dt$ and $\boldsymbol\beta=(\beta,0,0)$. Antisymmetrization includes a factor $1/2$.",
      r"The symmetry of the connection cancels its contribution to the antisymmetric derivative. "
      r"We compare the resulting vorticity with the three-dimensional curl of the shift."),
 17: (r"Raychaudhuri's equation relates the change of expansion to the deformation and curvature of the congruence.",
      r"The normal derivative and the local expansion are "
      r"\rowmath{D=n^\mu\partial_\mu=\partial_t-\beta\partial_x,\qquad\Theta=\nabla_\mu n^\mu.}",
      r"Along the geodesic normal flow we compare direct differentiation with "
      r"\rowmath{D\Theta=-\Theta^2/3-\sigma_{ij}\sigma^{ij}+\omega_{ij}\omega^{ij}-R_{\mu\nu}n^\mu n^\nu.}"),
 18: (r"The Hamiltonian constraint is the normal projection of the Einstein tensor. "
      r"The measured density is fixed by \rowmath{8\pi\rho=G_{\mu\nu}n^\mu n^\nu,\qquad n=\partial_t-\beta\partial_x.}",
      KDEF,
      r"Each off-diagonal pair contributes twice to $K_{ij}K^{ij}$. "
      r"Since the spatial scalar curvature vanishes, the constraint reduces to \rowmath{K^2-K_{ij}K^{ij}=16\pi\rho.}"),
 19: (r"The momentum density is the mixed projection \rowmath{8\pi j_i=-G_{\mu i}n^\mu,\qquad "
      r"n=\partial_t-\beta\partial_x.}",
      KDEF,
      r"The divergence of $K_{ij}$ and the gradient of its trace enter with opposite signs. "
      r"We test the three Cartesian components of \rowmath{\partial^j K_{ji}-\partial_i K=8\pi j_i.}"),
 20: (r"The normal derivative of extrinsic curvature includes the changes of both spatial arguments.",
      KDEF + r"Here the spatial Ricci entries belong to the four-dimensional spacetime.",
      r"Subtracting the Lie derivative from the time derivative gives the two equivalent expressions "
      r"\rowmath{\begin{aligned}\mathcal D K_{ij}&=\partial_tK_{ij}-\beta\partial_xK_{ij}"
      r"-K_{xj}\partial_i\beta-K_{ix}\partial_j\beta\\&=K K_{ij}-2K_{ik}K^k{}_j-R_{ij}.\end{aligned}}"),
 21: (r"The energy measured per unit proper volume by the Eulerian observer is "
      r"\rowmath{\rho=G_{\mu\nu}n^\mu n^\nu/(8\pi),\qquad n=\partial_t-\beta\partial_x.}",
      SPHERE + r" A prime denotes a radial derivative.",
      r"After contracting both indices we insert the radial profile and evaluate "
      r"$q=\beta_y^2+\beta_z^2$ by the chain rule for $r_s>0$. Continuity fixes the value at the center."),
 22: (r"Integrating the normal density over a Euclidean slice gives "
      r"\rowmath{E=\int\rho\,d^3x,\qquad \rho=-\frac{\beta_y^2+\beta_z^2}{32\pi}.}",
      r"The center speed is fixed across the slice and $\beta=-v_s f$. "+PROFILE,
      r"The angular integral contributes $8\pi/3$. We evaluate the radial integral directly and with a "
      r"change of variable that resolves the wall, "
      r"\rowmath{I=\int_0^\infty u^2 f_u^2\,du,\qquad w=\kappa(u-1).}"),
 23: (r"The weak energy condition requires $G(U,U)\ge0$ for every timelike vector $U$.",
      FRAME + r" "+AXES,
      PROFILE+r" For $\beta=-v_s f$ the normal observer measures a negative density wherever $q>0$. "
      r"We sample the equator at $r_s=R$, "
      r"$\kappa=\sigma R>0$, $v_s>0$. "+LIMIT+r" It remains to test this quadratic form on arbitrary timelike vectors."),
 24: (r"The dominant energy condition requires $J^a=-G^a{}_b U^b$ to be future causal or zero for every future timelike $U$.",
      FRAME+r" "+AXES,
      r"For $U=n$ and $q>0$ the time component of the current is negative. "+LIMIT+r" We evaluate $J^2$ for the unnormalized transverse tangent $(2,0,1,0)$."),
 25: (r"The null energy condition is $G(k,k)\ge0$ for every null vector $k$.",
      FRAME + r" "+AXES,
      r"We average the contractions for $k_\pm=(1,\pm1,0,0)$. A negative mean rules out the condition. At $q=0$ we parametrize the null directions by "
      r"\rowmath{k_\pm=(1,\pm\sqrt{1-l^2-m^2},l,m).} At each pole the value and its first derivatives must vanish at a nonnegative minimum. "
      r"Here $(a,p,r)$ are the time--space entries and $(u,v)$ the $xy,xz$ entries in the frame. "
      r"The row of zeros gives their necessary values, before testing the sign of $w$. "
      r"The transverse null vector $(1,0,1,0)$ then bounds the remaining entry."),
 26: (r"The strong energy condition requires $R(U,U)\ge0$ for every timelike vector $U$.",
      FRAME + r" "+AXES,
      r"We approach the null directions through \rowmath{U_\pm=(1,\pm(1-\epsilon),0,0),\qquad 0<\epsilon<1.} A negative axial mean excludes $q>0$. "
      +LIMIT+r" Trace reversal gives the Ricci tensor for the final contraction with $U$."),
 27: (r"An axial null tangent has the form $k=(1,dx/dt,0,0)$, parameterized by coordinate time.",
      r"The signs label the two local propagation directions. A spherical profile has $\beta_y=\beta_z=0$ on its axis.",
      r"We solve $g(k,k)=0$ and evaluate $k^\nu\nabla_\nu k^\mu$ before imposing axial symmetry. "
      r"A term parallel to $k$ changes its parameter, while a transverse term deflects the ray."),
 28: (r"A stationary forward ray has fixed comoving position $u=(x-x_s)/R$ along the positive axis.",
      r"Here $v_s$ is constant, $\tau=t/R$, $u\ge0$ and the finite root requires $v_s>1$. "+PROFILE,
      r"For $\beta=-v_s f$ the forward null speed determines $du/d\tau$. We express its zero in terms of $\cosh(2\kappa u)$, "
      r"compare with a bracketed numerical root and evaluate the slope $v_s f_u$ there."),
 29: (r"A Cauchy slice intersects each inextendible causal curve exactly once. A temporal function has a timelike gradient.",
      r"We assume a smooth metric on $\mathbb R\times\mathbb R^3$ with complete slices and a shift bounded on each finite time interval.",
      r"The sign of $g^{tt}$ permits parametrization by $t$, giving a tangent $V=(1,u_x,u_y,u_z)$. Completing the square for $g(V,V)\le0$ "
      r"bounds $|\mathbf u|$ by $1+|\beta|$. A finite time endpoint would then have a spatial limit and admit an extension."),
 30: (r"The tidal matrix maps a separation vector to minus its relative acceleration.",
      FRAME + r"On the equator we set $R=v_s=1$ and $\sigma R=8$.",
      r"We test the tidal trace against the Ricci projection. "
      r"We also check "
      r"\rowmath{\mathcal R_{ij}=R_{\hat i\hat0\hat j\hat0}="
      r"(\partial_t-\mathcal L_{\boldsymbol\beta})K_{ij}+K_{ik}K^k{}_j.}"),
 31: (r"Planar vacuum requires all components of the Einstein tensor to vanish on an open region with $\beta=\beta(t,x)$.",
      FRAME + r" We differentiate along the normal and then along the axis, \rowmath{D=\partial_t-\beta\partial_x,\qquad Q=\partial_x(D\beta).}",
      r"With transverse derivatives absent, we compare both transverse diagonal entries with $Q$ "
      r"and test $\beta=H(t)x$. Integrating $Q=0$ leaves a function of time fixed by boundary data."),
 32: (r"We compare the coordinate duration $\Delta t$ with the proper duration $\Delta\tau$ of a one-way journey.",
      r"At the center $\beta=-v_s$ and $dx=v_s\,dt$. The two flat legs each have length $d$ and speed $0<v_0<1$. The middle leg covers $L$ with accelerations $+a,-a$ "
      r"over equal times $h$. The model neglects switching times.",
      r"The area under the velocity curve fixes the duration. The central and coasting clocks obey \rowmath{2\int_0^h at\,dt=L,\qquad d\tau_{\rm center}=dt,\qquad "
      r"d\tau_{\rm coast}=\sqrt{1-v_0^2}\,dt.} The example uses $(L,d,v_0,a)=(100,1,0.8,4)$ in light-years and years."),
 33: (r"An affinely parameterized light ray satisfies $\nabla_k k=0$ and has vanishing Hamiltonian, \rowmath{\mathcal H=\tfrac12 g^{\mu\nu}p_\mu p_\nu=0.}",
      FRAME+r" We use $p_\mu=g_{\mu\nu}k^\nu$, $R=1$, $\sigma R=4$ and $v_s=0.6$. The ray leaves the origin with "
      r"Eulerian components $(1,0.8,0.48,0.36)$.",
      r"We integrate the geodesic equation and Hamilton's equations separately to $\lambda=3$. "
      r"At 151 points we compare positions and monitor $p_t+v_s p_x$. The graph uses $\xi=x-v_st$, $\rho^2=y^2+z^2$."),
 34: (r"The Arnowitt--Deser--Misner (ADM) energy is the asymptotic surface integral of "
      r"the spatial metric derivatives, \rowmath{V_i=\partial_j\gamma_{ij}-\partial_i\gamma_{jj},\qquad E_{\rm ADM}=\frac{1}{16\pi}\lim_{r\to\infty}\int_{S_r} V_i s^i\,dS.}",
      r"We work on asymptotically flat slices in Cartesian coordinates. The vector $s^i$ is the outward unit normal.",
      r"We contract the spatial metric derivatives with $s^i$ before taking the large-sphere limit. "
      r"We compare this surface term with the local density measured by the normal observer. The falloff test uses "
      r"\rowmath{\beta=-v_s f,\qquad r_s^2=(x-x_s)^2+y^2+z^2.} "+PROFILE),
}
