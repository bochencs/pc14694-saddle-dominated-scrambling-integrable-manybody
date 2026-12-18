# Saddle growth in an integrable chain coupled to a scattering coordinate

## Result

There is a family with one hyperbolic and \(n\) elliptic pairs at an equilibrium, a positive Hamiltonian, global commuting integrals, and a time-independent choice of full-dimensional initial ensemble. For a single bounded observable used at both ends of a squared commutator, write \(C_h(t)\) for its expectation divided by the square of Planck's constant \(h\). We will prove
\[
 C_h(t)=(D+o(1))e^t\prod_{j=1}^n\frac{1}{t d_j},
 \qquad D>0,\qquad 1/4\le d_j\le 1/2 .                     \tag{1}
\]
The error tends uniformly to zero as \(h\) decreases to zero in the range
\[
  \sqrt{\log(1/h)}\le t\le \frac{\log(1/h)}{100},
  \qquad 2\le n\le t^{1/4}.
\]
For example take \(n=\lfloor(\log(1/h))^{1/8}\rfloor\) throughout this window. The exponent of the **squared** commutator after normalization is one, in the sense that \(\log C_h(t)/t\) tends to one. The same holds for the log slope between any two times in the window separated by at least one unit, for the same \(n,h\). Indeed the log of the prefactor changes by at most \(n\) times the time difference divided by the earlier time, apart from a uniform \(o(1)\).

A set of initial conditions of probability \(\exp(-t+o(t))\) carries a fraction tending to one of both the classical integral and the quantum expectation. Its trajectories approach the equilibrium uniformly on an interval of length \(t-O(\log t)\). The observable has no hard phase-space cutoff. The ensemble neither pins the transverse modes at zero nor selects initial states according to the observation time.

The question and the competition between expansion and loss of phase volume come from [Xu, Scaffidi and Cao](https://arxiv.org/abs/1912.11063). Related calculations concern a [Bose–Hubbard dimer](https://arxiv.org/abs/2303.14839) and a [local transition-state normal form with bath actions](https://arxiv.org/abs/2604.12369). We construct an exactly integrable global flow and estimate the whole expectation, including the contribution away from the saddle, uniformly as the number of dynamical pairs increases.

## Coordinates, interactions and ensemble

Use canonical coordinates \((q,p)\) and \(n\) physical oscillator pairs. Apply the orthogonal sine transform to both the positions and momenta of the oscillators to obtain normal pairs \((Q_j,P_j)\). Its columns are the normalized vectors with entries \(\sin(kj\pi/(n+1))\) for \(1\le k\le n\). They are orthogonal because they are eigenvectors with distinct eigenvalues \(\omega_j=3+\cos(j\pi/(n+1))\) of the real symmetric matrix with diagonal 3 and adjacent off-diagonals \(1/2\), by the sine addition identity. Put
\[
 \begin{aligned}
 J_j&=(Q_j^2+P_j^2)/2,\qquad S=\sum_j J_j,\qquad
 c_j=\frac{\omega_j}{8n},\qquad d_j=\frac14+c_j,\\
 E&=\tfrac12(p^2+\operatorname{sech}^2 q),\qquad
 f(u)=u/(1+u),\\
 \lambda(J)&=1-\tfrac14 f(S)-\sum_j c_j f(J_j),\\
 H&=\lambda(J)E+\sum_j\omega_j J_j+\frac{S^2}{2n}.
 \end{aligned}                                                    \tag{2}
\]
Here \(1/4\le\lambda\le1\) since \(\sum c_j\le1/2\). The \(n+1\) quantities \(E,J_1,\dots,J_n\) Poisson commute and have independent differentials whenever all oscillator pairs and the scattering pair are nonzero, a dense open set. Replacing \(E\) in this list by \(H\) preserves independence since \(\partial H/\partial E=\lambda>0\). The motion in the scattering plane is the \(E\) flow \(\phi_\tau\) at \(\tau=\lambda t\). Each oscillator rotates at the constant frequency
\[
 \omega_j+S/n-E\left(\frac1{4(1+S)^2}+\frac{c_j}{(1+J_j)^2}\right).
\]
These flows are complete. In particular the scattering velocity is bounded along each orbit by \(\sqrt{2E}\). At the origin the quadratic Hamiltonian up to a constant is
\[
 (p^2-q^2)/2+\sum_j(\omega_j-d_j/2)J_j .
\]
Thus there is a nondegenerate index-one saddle of hyperbolic rate one.

The interaction is dispersive. Even in normal coordinates each \(J_j\) changes the speed of the scattering pair, and \(E\) changes every oscillator frequency. The mixed derivatives in distinct oscillator actions are \(1/n+E/[2(1+S)^3]>0\). In physical coordinates even the quadratic oscillator part contains nearest-neighbor couplings, with off-diagonal matrix entries \((1-1/(16n))/2\) for both positions and momenta. For example a position excitation at one site drives the momentum at its neighbor to first order. To see the exchange explicitly, start with a displacement \(\epsilon\) at one site and every other coordinate and momentum zero. The neighboring momentum derivative is \(-(1-1/(16n))\epsilon/2+O(\epsilon^3)\). Its local action grows from zero, while the total oscillator action \(S\) stays fixed by orthogonality and conservation. The total dimension is \(2n+2\), and averaging over the interacting modes will produce **all** the factors in (1).

In fact all \(n\) rotation frequencies vary independently. For fixed \(E>0\) their Jacobian in \(J\) is
\[
 \operatorname{diag}\!\left(\frac{2Ec_j}{(1+J_j)^3}\right)
 +\left(\frac1n+\frac{E}{2(1+S)^3}\right)\mathbf 1\mathbf 1^T ,
\]
where \(\mathbf 1\) is the column of ones. It is positive definite. Each nonzero integer linear combination of the frequencies therefore has nonvanishing gradient in the interior, and its zero set has measure zero by the implicit function theorem. Outside a countable union of such sets the motion projected onto the oscillator angles has \(n\) rationally independent frequencies.

Fix \(r=1/4\). Draw \((q,p)\) uniformly in \([-r,r]^2\), and independently each \(J_j\) uniformly in \([0,1]\) and each polar angle uniformly on the circle. Denote this measure by \(\mu\). It has constant density on a product of a square and disks in canonical coordinates. This is an initial preparation, with no requirement of stationarity. Set
\[
 y=\sinh q,\qquad z=p\cosh q,\qquad
 a(q,p)=b(y,z),\qquad b(y,z)=y\exp(-y^2-z^2).
\]
This is a real Schwartz function of the scattering pair. Differentiation produces polynomials in \(p,\sinh q,\cosh q\) times the same Gaussian, with \(z^2\ge p^2\). Define
\[
 g_\tau=\{a\circ\phi_\tau,a\},\qquad
 \{u,w\}=u_q w_p-u_p w_q,\qquad
 C_{\rm cl}(t)=\int g_{\lambda t}(q,p)^2\,d\mu .
\]
The full Poisson bracket reduces to this bracket because the unevolved observable involves only the scattering pair.

## The scattering calculation

Write \(v=\sqrt{2E}=\sqrt{(1+z^2)/(1+y^2)}\) and
\[
 U=\tfrac12(y+z/v),\qquad V=\tfrac12(y-z/v).
\]
Along the scattering flow \(y'=z\) and \(z'=v^2 y\), by \(p'=\operatorname{sech}^2 q\tanh q\). At time \(\tau\) the transformed coordinates are exactly
\[
 Y=U e^{v\tau}+V e^{-v\tau},\qquad
 Z=v(U e^{v\tau}-V e^{-v\tau}).                              \tag{3}
\]
On the initial square \(3/4\le v\le2\). We will use
\[
 v^2(1+4UV)=1,\qquad U_p=\frac{1}{2\cosh q\,v^3}>0.
\]
The first identity follows by substituting \(4UV=y^2-z^2/v^2\), the second by differentiating \(p/v\). In particular \(|v-1|\le C|U|\) on the square. The zero of \(U\) is \(p_*(q)=-\tanh q\), where \(v=1\). It lies a uniform positive distance from either boundary in \(p\) since \(\tanh r<r\). All constants below are independent of the number of modes.

At fixed \(q\) change variables from \(p\) to \(x=e^\tau U\) with Jacobian \(dp=e^{-\tau}dx/U_p\). Put \(F(x)=x e^{-2x^2}\). For bounded \(x\), the inverse point tends uniformly to \((q,p_*(q))\), \(v=1+O(e^{-\tau})\), and \((Y,Z)\) tends to \((x,x)\). Write \(\nabla\) for differentiation in the initial pair **before** changing variables. Then
\[
 e^{-\tau}\nabla Y, e^{-\tau}\nabla Z
       \longrightarrow \nabla U(q,p_*(q)).
\]
Indeed the expanding term in the first scaled gradient is
\(e^{(v-1)\tau}(\nabla U+\tau U\nabla v)\).
The contracting term is \(e^{-(v+1)\tau}(\nabla V-\tau V\nabla v)\).
For \(Z\) one multiplies their difference by \(v\) and adds
\(e^{-\tau}(Ue^{v\tau}-Ve^{-v\tau})\nabla v\).
The chain rule gives the limit of \(e^{-\tau}g_\tau\) as
\(F'(x)\{U,a\}(q,p_*(q))\).
Differentiating \(U(q,p_*(q))=0\) shows that
\[
 \{U,a\}(q,p_*(q))
   =-U_p\frac{d}{dq}a(q,p_*(q))
   =-\tfrac12 F'(\sinh q),                                      \tag{4}
\]
since \(z=-y\) there.

For an integrable bound, on \(|x|\le e^{\tau/2}\) we have
\(\tau|v-1|\le C\tau e^{-\tau/2}\). The displayed scaled gradients are uniformly bounded and \(|Y|\ge c|x|-C\) for some \(c>0\). The derivatives of \(b\) thus give
\[
 |e^{-\tau}g_\tau|\le C e^{-c' x^2}
\]
for a positive \(c'\). On \(|x|>e^{\tau/2}\), \(|Y|\ge e^{\tau/4}-C\) by (3). Both unscaled gradients are bounded by \(C(1+\tau)e^{2\tau}\), and the entire \(x\) interval has length at most \(C e^\tau\). The Gaussian therefore makes the integral of the squared scaled bracket on this latter region smaller than \(C_m e^{-m\tau}\) for every fixed \(m>0\). The Jacobian factor \(1/U_p\) is bounded throughout. Dominated convergence on the first region, with the integrand extended by zero, now proves
\[
 \begin{aligned}
 I(\tau)&=\frac1{4r^2}\int_{[-r,r]^2}g_\tau^2\,dq\,dp
          =(D+o(1))e^\tau,\\
 D&=\frac1{8r^2}
    \int_{-r}^r \cosh q\, F'(\sinh q)^2\,dq
    \int_{\mathbb R} F'(x)^2\,dx>0.
 \end{aligned}                                                   \tag{5}
\]
Positivity follows from \(F'(0)=1\). For \(t/4\le\tau\le t\), the contribution to \(I(\tau)\) from \(|x|>\sqrt t\) is at most \(C e^{\tau-c''t}\) for some \(c''>0\), by the same bounds.

## Averaging over the interacting modes

Write \(W=1-\lambda\). On \(S\le t^{-2/3}\), using \(0<c_j\le1/4\) and \(\sum J_j^2\le S^2\), we have
\[
 0\le\sum_j d_j J_j-W
  =\frac{S^2}{4(1+S)}+\sum_j\frac{c_j J_j^2}{1+J_j}
  \le\tfrac12 S^2.
\]
Hence the integrand \(e^{-tW}\) differs from \(e^{-t\sum d_jJ_j}\) by a relative \(O(t^{-1/3})\) there. On the rest of the unit cube, \(W\ge f(S)/4\ge t^{-2/3}/8\) for \(t\ge1\). The integral of the linearized exponential over the positive orthant is \(P=\prod_j(td_j)^{-1}\). The part with \(S>t^{-2/3}\) is at most \(2^n e^{-t^{1/3}/8}P\), by using half the exponent for decay and integrating the other half. Since \(P\ge t^{-n}\) and \(n\le t^{1/4}\), both discarded tails are \(o(P)\). Consequently
\[
 \int_{[0,1]^n} e^{t\lambda(J)}\,dJ=(1+o(1))e^t P .
\]
Combining with (5), whose relative error tends to zero uniformly for \(\tau\ge t/4\), gives (1) for \(C_{\rm cl}\). The action penalty changes the asymptotic even at fixed \(n\). With the coupling removed by setting \(\lambda\equiv1\), (5) alone would give \(D e^t(1+o(1))\) and all transverse configurations would contribute equally.

Define the set of initial centers
\[
 {\cal T}_t=\{S\le t^{-2/3},\quad |U|\le\sqrt t\,e^{-\lambda t}\}.
                                                                    \tag{6}
\]
The two tail estimates give \(o(e^tP)\) for the integral of \(g_{\lambda t}^2\) off this set. Its probability is at most \(C\sqrt t\,\exp(-t+t^{1/3}/2)\) since \(W\le S/2\) there and \(U_p\) is bounded below. It is at least \(c e^{-t}(nt)^{-n}\) by taking \(J_j\le1/(nt)\) and \(|U|\le e^{-t}\), using the interior zero and the upper bound on \(U_p\). These bounds give \(\mu({\cal T}_t)=\exp(-t+o(t))\).

For \(0\le s\le t\) on this set, \(t|v-1|=o(1)\) and (3) gives
\[
 |q(s)|+|p(s)|\le C\left(\sqrt t\,e^{-3(t-s)/16}+e^{-3s/16}\right).
\]
Here \(|q|\le |y|\), \(|p|\le |z|\), and \(v\lambda\ge3/16\). The oscillator norm is at most \(\sqrt2\,t^{-1/3}\) at every time. Thus the full trajectories are uniformly close to the saddle, with distance tending to zero for \(8\log t\le s\le t-8\log t\). Equations (4) and (5) exhibit the mechanism. On a fixed rectangle of small \(|q|,|x|\) the bracket has magnitude comparable to \(e^{\lambda t}\), while the width in \(p\) costs \(e^{-\lambda t}\).

There is also a strict exponent gap for trajectories failing a fixed residence test. Fix \(0<\delta<1\). Enlarge (6) for large \(t\) by replacing its action bound by \(S\le\delta^2/8\), retaining the bound on \(U\). The probability of this larger tube is at most \(C\sqrt t\,\exp(-(1-\delta^2/16)t)\) by \(W\le S/2\). The preceding trajectory estimate still holds since \(\lambda\ge1/4\) makes \(t|U|=o(1)\). The oscillator norm is at most \(\delta/2\), so every such trajectory stays within distance \(\delta\) of the equilibrium on the indicated middle interval for large \(t\). Off the enlarged tube the integral is at most
\[
 C_\delta e^{(1-\gamma_\delta)t},\qquad
 \gamma_\delta=\min\{f(\delta^2/8)/4,c'',1/2\}>0 .
\]
Indeed use (5) and \(W\ge f(\delta^2/8)/4\) on the large-action part and the tail following (5) on the remaining part. Thus trajectories that fail this residence test have strictly smaller growth rate. The absolute subset estimate below transfers this gap to the quantum preparation as well.

## Quantum model and positive preparation

On the space of square-integrable wavefunctions of the \(n+1\) positions, use multiplication by position and \(-ih\) times differentiation for its conjugate momentum. Let
\[
 \widehat E=-\tfrac12 h^2\partial_q^2+\tfrac12\operatorname{sech}^2 q,\qquad
 \widehat J_j=\tfrac12(-h^2\partial_{Q_j}^2+Q_j^2).
\]
The first is positive and self-adjoint on the free kinetic domain by the bounded real perturbation theorem. The actions have the usual oscillator realization. For clarity, the lowering operator \(b_h=(X+h\partial_X)/\sqrt{2h}\) satisfies
\([b_h,b_h^*]=1\), and the action is \(h(b_h^*b_h+1/2)\).
The normalized Gaussian annihilated by \(b_h\), raised \(m\) times and divided by \(\sqrt{m!}\), gives an orthonormal eigenbasis indexed by \(m\ge0\). Indeed orthogonality and norms follow by the commutator, and the span consists of polynomials times the Gaussian. Orthogonality to this span forces the Fourier transform of the wavefunction times the Gaussian to vanish, by its entire power series. These eigenvectors define the self-adjoint spectral realization. All \(n+1\) operators strongly commute by their distinct tensor factors. Quantize (2) by their joint spectral calculus. Equivalently, on each oscillator number block the positive self-adjoint Hamiltonian is
\[
 \widehat H_m=\lambda(J^h)\widehat E+\sum_j\omega_j J_j^h+
                       (\textstyle\sum_j J_j^h)^2/(2n),\qquad
 J_j^h=h(m_j+1/2).
\]
The self-adjoint direct sum gives a global quantum integrable model. Mixed number differences of the scalar \(S^2/(2n)\) term equal \(h^2/n\) for two distinct single steps, and any single step changes the coefficient of the nonscalar \(\widehat E\). In particular its dynamics cannot factor into separate evolutions of the scattering coordinate and oscillators.

At a center \((u,w)\) use the normalized coherent state
\[
 \psi_{u,w}(X)=(\pi h)^{-1/4}
  \exp\left(-\frac{(X-u)^2}{2h}+\frac{iw(X-u)}h\right).
\]
Prepare the tensor product of these states at each center drawn from \(\mu\). This mixture is a trace-one positive state. In each oscillator, \(b_h\) has eigenvalue \((u+iw)/\sqrt{2h}\) on this vector. Expanding in the number basis, successive coefficients have ratio given by that eigenvalue divided by \(\sqrt{m+1}\) whenever the previous coefficient is nonzero, with the vacuum case immediate. Thus the conditional squared amplitudes are independent Poisson weights of means \(J_j/h\). In particular
\[
 \mathbb E|J_j^h-J_j|\le\sqrt{hJ_j}+h/2,\qquad
 \mathbb E|\lambda(J^h)-\lambda(J)|\le n(\sqrt h+h/2) .         \tag{7}
\]
The latter uses \(J_j\le1\) initially and \(|\partial_j\lambda|\le1/2\) on the positive orthant. This quantization has the indicated classical energy at fixed centers in the semiclassical limit. The action moments through order two converge by the same Poisson law. In the scattering state the mean kinetic energy is \(p^2/2+h/4\), and the bounded potential is averaged against a Gaussian of variance \(h/2\). Even for the stated growing \(n\), the mean energy error is \(O(nh)\) uniformly on the support. Indeed \(S^h=\sum J_j^h\) has mean \(S+nh/2\) and variance \(hS\), so the change in the expected quadratic action term is \(O(nh)\). For each of \(S^h,J_j^h\), Taylor expansion of \(f\) about the mean with \(|f''|\le2\) bounds the nonlinear averaging error by the variance. The shift in mean costs at most \(nh/2\) by \(|f'|\le1\). The scattering potential has bounded second derivative and the scattering and number expectations factor at each center.

Let \(A=B=\operatorname{Op}_h(a)\) on the scattering coordinate, acting as the identity on the oscillators. The Weyl convention is specified below. These are bounded self-adjoint operators. Set
\[
 A(t)=e^{it\widehat H/h}A e^{-it\widehat H/h},
 \qquad C_h(t)=\int\left\|\frac{[A(t),A]}{ih}\Psi\right\|^2\,d\mu ,
\]
where \(\Psi\) denotes the prepared product at each center. The commutator is block diagonal. Consequently its squared norm at a center is exactly the Poisson average of
\[
 \|K_{\lambda(J^h)t}\psi_{q,p}\|^2,\qquad
 K_s=\frac{[e^{is\widehat E/h}A e^{-is\widehat E/h},A]}{ih}        \tag{8}
\]
with the oscillator identity suppressed. No phase cancellation between distinct centers or number blocks is being assumed.

## Uniform quantum estimate in one pair

Here is a direct proof of the required propagation estimate. Write a Schwartz symbol \(u\) in the convention
\(u(x)=\int \widetilde u(k)e^{ik\cdot x}\,dk\) on the plane and set
\[
 W_h(k)\psi(X)= e^{ik_1(X+hk_2/2)}\psi(X+hk_2),
 \quad \operatorname{Op}_h(u)=\int\widetilde u(k) W_h(k)\,dk,
 \quad M_j(u)=\int(1+|k|)^j|\widetilde u(k)|\,dk .
\]
Integrals of the unitaries can be taken on vectors. The operator norm is at most \(M_0(u)\), real symbols are self-adjoint since \(W_h(k)^*=W_h(-k)\), and integration by parts gives
\[
 M_j(u)\le C_j\sum_{|\alpha|\le j+3}\int|\partial^\alpha u(x)|\,dx.
\]
Indeed \((1+|k|)^{j+3}|\widetilde u(k)|\) is bounded by a constant times this sum, and the inverse third power is integrable in two dimensions. Multiplication by \(V_0(q)=\operatorname{sech}^2(q)/2\) has the same representation with its one-dimensional Schwartz transform supported as a measure on \(k_2=0\).

For \(k\wedge l=k_1l_2-k_2l_1\), composition gives
\(W_h(k)W_h(l)=e^{-ih(k\wedge l)/2}W_h(k+l)\).
The normalized commutator multiplier is \(-2\sin(h(k\wedge l)/2)/h\), while the Poisson multiplier is \(-k\wedge l\). Taylor's inequality therefore gives
\[
 \left\|\frac{[\operatorname{Op}_h(u),\operatorname{Op}_h(w)]}{ih}
             -\operatorname{Op}_h(\{u,w\})\right\|
 \le \tfrac1{24}h^2 M_3(u) M_3(w) .                           \tag{9}
\]
This also applies to \(w=V_0\) with the measure interpretation. For \(w=p^2/2\) the difference is exactly zero on Schwartz vectors. Indeed with \(\widehat p=-ih\partial_X\),
\([\widehat p,W_h(k)]=hk_1 W_h(k)\), and the symmetrized product of \(\widehat p\) with \(W_h(k)\) equals \(\partial_{k_2}W_h(k)/i\). Integration by parts gives the symbol \(p\,\partial_q u\).

Put \(a_s=a\circ\phi_s\). The vector field \(X_E=(p,\operatorname{sech}^2 q\tanh q)\) has derivative norm at most 2, as the lower left entry is \((1-\tanh^2 q)(1-3\tanh^2 q)\), and bounded derivatives of every positive order. For \(s\ge0\) the flow satisfies
\[
 \sup_x\|D^j\phi_s(x)\|\le C_j e^{2js}\qquad(j\ge1).
\]
For \(j=1\) this follows by integrating the variational equation. For \(j>1\), the same linear equation has a forcing consisting of products of lower derivatives of total order \(j\) times bounded field derivatives. By induction the forcing is \(O(e^{2js})\). Convolution with \(e^{2(s-u)}\) on \(0\le u\le s\) gives the stated bound. The inverse flow has at most linear spatial growth for each fixed time by the same first derivative bound in reverse time. Thus \(a_s\) is Schwartz. Its spatial derivative of order \(j\) has both supremum and absolute integral bounded by \(C_j e^{2js}\) by the chain rule and area preservation, the latter following from zero divergence. These bounds also hold for \(\partial_s a_s=(X_E\cdot\nabla a)\circ\phi_s\) since \(X_E\cdot\nabla a\) is Schwartz. In particular
\[
 M_3(a_s)\le C e^{12s},\qquad M_1(g_s)\le C e^{10s},\qquad
 \sup(|g_s|+|\partial_s g_s|)\le C e^{2s}.                      \tag{10}
\]
The second estimate uses derivatives through order four of \(g_s=\{a_s,a\}\).

Because \(\partial_s a_s=\{a_s,E\}\), (9) and the kinetic identity show that
\(\partial_s\operatorname{Op}_h(a_s)-[\operatorname{Op}_h(a_s),\widehat E]/(ih)\)
has norm at most \(C h^2 e^{12s}\). For the domain justification, these Schwartz symbols have Schwartz kernels by Fourier inversion in momentum at the midpoint of the two spatial arguments. They map into the kinetic domain, and the commutator identities extend from Schwartz vectors by graph-norm density for the kinetic operator with bounded perturbation. The symbol family is differentiable in Schwartz seminorms on compact time intervals by the flow bounds and the same argument applied to two time derivatives. Differentiating \(e^{-is\widehat E/h}\operatorname{Op}_h(a_s)e^{is\widehat E/h}\) on that domain now gives the conjugated residual. Integration and unitarity bound the norm difference between the evolved \(A\) and \(\operatorname{Op}_h(a_s)\) by \(C h^2 e^{12s}\). Commuting once more with \(A\), dividing by \(ih\), and applying (9) gives
\[
 \|K_s-\operatorname{Op}_h(g_s)\|\le C h e^{12s}\qquad(0<h\le1).
\]

Finally the Gaussian integral for a coherent state with center \(x=(q,p)\) gives
\(\langle\psi_x,W_h(k)\psi_x\rangle=e^{ik\cdot x} e^{-h|k|^2/4}\)
by completing the square. Hence the norm of \((W_h(k)-e^{ik\cdot x})\psi_x\) is at most \(\sqrt{h/2}|k|\). Integration proves the classical limit for \(A\), and with (10) yields
\[
 \|(K_s-g_s(x))\psi_x\|\le C\sqrt h\,e^{12s},\qquad
 \left|\|K_s\psi_x\|^2-g_s(x)^2\right|\le C\sqrt h\,e^{24s}.
\]
For the last step use the difference of squared norms and the supremum bound in (10).

## Combining the estimates

At every initial center in the preparation, use (8) and the last inequality. Replacing \(g_{\lambda(J^h)t}^2\) by \(g_{\lambda(J)t}^2\) under the number average costs at most \(C n\sqrt h\,t e^{4t}\) by (7), (10) and the mean value theorem. Thus the absolute error between quantum and classical contributions integrated over **any** measurable set of centers is bounded by
\[
 C\sqrt h\left(e^{24t}+nt e^{4t}\right).
\]
It tends uniformly to zero on the stated window. Meanwhile \(e^tP\ge e^{t-n\log t}\) diverges uniformly. Applying the estimate to the whole ensemble and to the complement of (6) proves (1) and the asserted dominance for the actual quantum expectation. Since \(C_h(0)=0\) and \(h^2 C_h(t)\) still tends to zero throughout this window, this growth occurs early relative to the order-one commutator scale. No extrapolation to late times or assertion about chaotic mixing is needed.
