# Two independent sufficient conditions for a Planckian upper rate

Write θ=k_B T/ℏ in angular-frequency units. The following bounds use measurable spectral concentration or separately calibrated collision physics. They apply to the specified **current channel**. In the first theorem neither the optical spectrum nor a measured linewidth, by itself, says that scattering transfers energy between microscopic excitations.

## How much of the intraband weight really lives below the thermal frequency?

At zero magnetic field consider a scalar dissipative intraband response with a positive relaxation spectrum, as obtained by projecting a reversible linearized collision operator onto the current. Under the normalization of a Drude peak D/(γ−iω), write

    σ₁(ω)=∫ [γ/(γ²+ω²)] dW(γ),    D_tr=∫dW=(2/π)∫₀∞σ₁(ω)dω,
    Γ_int = D_tr/σ_dc = 1/E_W[1/γ].

Here E_W is expectation in the normalized weight, a possible ballistic delta function has been excluded, and 0<σ_dc<∞. Γ_int is the inverse integral relaxation time of the normalized current, or the pole decay rate for a single pole. It may differ from every actual pole in a multi-rate metal. Intraband normalization requires a physically identified conduction sector, with the same sector used in the dc measurement. Importance of calibrating this sector and individual poles is discussed in the [optical inverse analysis](optics.md).

Let η(Ω) be the fraction of this weight seen below a cutoff Ω. Direct integration and Jensen's inequality for the concave function u↦arctan(Ωu) give

    η(Ω) = (2/π) E_W[arctan(Ω/γ)]
          ≤ (2/π) arctan(Ω/Γ_int),
    Γ_int ≤ Ω cot(πη(Ω)/2).                                             (1)

Equality is achieved by a single Drude rate equal to the bound, so no tighter bound on Γ_int follows from this one weight fraction in the positive-relaxation class. At Ω=θ a measured fraction of at least one half gives Γ_int≤θ, independent of the carrier mass, material and detailed angular scattering. At Ω=aθ, η≥η₀ gives a material-independent C=a cot(πη₀/2) for the corresponding regime. A lower confidence bound on η may be used in (1). The theorem controls the entire residual-subtracted inelastic channel only if that channel has been identified independently. The integrated optical weight includes contributions from all its visible relaxation modes.

More generally if a fraction x of the optical weight lies in *rates* γ≥G, then η(Ω)≤1−x[1−(2/π)arctan(Ω/G)] and hence x≤[1−η(Ω)]/[1−(2/π)arctan(Ω/G)]. Approaching a zero rate for the remaining weight shows sharpness when the right-hand side is at most one. A small optically visible weight may therefore relax at speeds far above θ even with half the total optical weight below θ. The area test cannot certify an upper cutoff for all poles.

For a zero-centered peak not assumed to be a positive relaxation mixture, a weaker but direct bound Γ_int≤2Ω/[πη(Ω)] follows from σ₁(ω)≤σ_dc on the window. If finite-frequency resonances make that inequality fail there is no such implication. For example add a passive damped Lorentz oscillator centered well below Ω to a fixed Drude metal. The oscillator has zero dc conductivity and positive integrated weight which can be increased arbitrarily. Its broadening can be chosen small enough that almost all its weight is below Ω. Total weight divided by dc can then be arbitrarily large despite high η. An interband or polar resonance must be assigned according to the actual experimental definition.

## A thermal-midpoint estimator can saturate even for arbitrarily fast current

Define the thermal-frequency-weighted optical integral

    D_mid=(2/π)∫₀∞[(ω/2θ)/sinh(ω/2θ)] σ₁(ω) dω.

The Euclidean current correlation at imaginary-time midpoint supplies this windowed spectral integral up to known convention-dependent factors. For a dc-peaked sector σ₁(ω)≤σ_dc throughout its spectrum, the exact inequality is D_mid/σ_dc≤πθ since ∫₀∞ x/sinh(x) dx=π²/4, obtained by expanding in odd exponentials. A sequence of single Drude peaks with γ/θ→∞ tends to equality by dominated convergence. Its physical decay rate is γ and can greatly exceed the bounded estimator. Conversely if independent calibration guarantees D_mid≥f D_tr for f>0, the integral current rate satisfies Γ_int≤πθ/f. These statements illustrate why a thermal window in the *definition* of the estimator is a different hypothesis from a measured intraband fraction. [Schattner et al., current correlator in a quantum critical metal](https://pmc.ncbi.nlm.nih.gov/articles/PMC5441715/)

## From microscopic inelastic lifetimes to transport

Let C be a self-adjoint positive linearized collision operator obeying detailed balance in its equilibrium susceptibility inner product ⟨·,·⟩_μ. Let J denote the driving current vector. If J overlaps an exactly conserved mode, there is a ballistic component. For a finite dissipative rate use a current orthogonal to the kernel, or an explicitly identified projection with its projected weight; assume its inverse moment is finite. The current-channel rate satisfies

    Γ_int = ⟨J,J⟩ / ⟨J,C⁻¹J⟩ ≤ ⟨J,CJ⟩ / ⟨J,J⟩ .                     (2)

This is the harmonic-versus-arithmetic mean inequality on the spectral weights of C. For a single independently defined inelastic collision mechanism with q particles in and q out per elementary process, write the entropy-production form

    ⟨f,Cf⟩=(1/2)∫ dR [Σ_in f(k) − Σ_out f(k)]².

The positive equilibrium measure dR includes the forward/backward counts, blocking and phase-space factors. Define the single-slot loss frequency r(k) by ∫ r f² dμ=(1/2)∫dR Σ_all slots f(k)². With distinct collision slots this is the diagonal out-scattering rate of the same linearized equation, in the specified occupation convention. Cauchy–Schwarz on the 2q slots implies

    0 ≤ Γ_int ≤ 2q ∫ r(k)|J(k)|² dμ / ∫ |J(k)|² dμ.                  (3)

For mixtures of arities apply the estimate to each Dirichlet form separately. Angle and species dependence, unequal Fermi velocities and thermal occupations enter the weights. If the independently determined current-weighted inelastic loss rate is at most cθ, this yields the material-independent C=2qc for this kinetic class. The same microscopic event budget gives no nonzero lower bound on current decay: normal electron–electron collisions in a Galilean single band conserve the charge current even while each particle exchanges energy. Normal collisions can relax a compensated electron–hole current because it is not proportional to total momentum. On a lattice, Umklapp collisions can remove a conserved-momentum obstruction.

The coefficient 2q in the passage from loss to current is sharp for this class of collision forms: use equal weights on 2q slots, J=+1 on all incoming and −1 on all outgoing slots, and a single reversible collision (plus its inverse). The signed current is then an eigenvector and equality holds in both inequalities. This is a sharpness example for the algebraic kinetic estimate. It is not a microscopic proof that all electronic materials have a bounded loss rate. A photoemission width, a phase-decoherence time and an out-scattering rate cannot be substituted without checking their normalization and their relation to this collision kernel.

In a regular Fermi liquid with a fixed, finite coefficient of the T² transport rate (or the usual regime where T² times a logarithm applies), Γ_int/θ tends to zero as T→0 after removing residual elastic transport. For each such material an upper constant of one eventually holds; its crossover temperature is material-dependent. A clean compensated example with genuinely energy-exchanging collisions but no carrier-mass normalization is the weak-coupling Dirac fluid at charge neutrality. The leading-log result of Fritz et al. for four-flavor graphene has an intrinsic current pole with Γ/θ≈3.646α(T)² and σ_dc≈0.760(e²/h)/α(T)². Coulomb collisions relax electron–hole counterflow even though the total momentum is conserved. The calculation is asymptotic in 1/|ln α|. For sufficiently weak running coupling it certifies a subthermal scale and does not establish an order-one ceiling for arbitrary coupling or finite-density strange metals. [Fritz et al., Eqs. (3.36)–(3.38)](https://arxiv.org/abs/0802.4289)

[Calculation](verify_criteria.py) · [Recorded results](criteria_output.txt)

## Exactly when residual subtraction recovers the intrinsic rate

Even if the current, its total intraband weight and the carrier density are temperature independent, subtracting the residual resistivity need not isolate Γ_int of the inelastic kernel. Normalize J to unit susceptibility norm. With positive elastic and inelastic operators E,C the variational representation is

    Γ(K)= min_{⟨J,f⟩=1} ⟨f,Kf⟩,             Γ(E+C) ≥ Γ(E)+Γ(C).       (4)

For a positive definite K the minimizer is K⁻¹J/⟨J,K⁻¹J⟩. The same infimum convention or a positive regularization covers singular modes. In a finite positive definite model equality holds exactly when E and C have a common constrained minimizer. Commutation alone is insufficient. Thus when rates are compared at fixed weight, residual subtraction gives an *upper* estimate of the intrinsic isolated-kernel rate. It can overestimate it by an arbitrarily large factor. If elastic and inelastic mechanisms change weights, carriers or collision kernels on cooling, (4) does not by itself apportion the experimental resistivity.

For a concrete metal model take two conduction channels with optical weight fractions w and 1−w. Their elastic widths are ε and M; all inelastic widths equal γ=cθ. Independent intraband measurements of the residues and linewidths would see the same added γ at each pole. Yet

    Γ(E+C)=1/[w/(ε+γ)+(1−w)/(M+γ)],
    Γ(E)=1/[w/ε+(1−w)/M],            Γ(C)=γ.

In the scale-separated metallic interval ε≪γ≪wM the excess rate divided by γ tends to 1/w. This also follows by scaling ε/γ→0 and γ/(wM)→0. By choosing small w, the excess resistivity times the **correct full intraband weight** can look strongly super-Planckian and linear in T while *every* genuine inelastic pole shift in the model is sub-Planckian. The broad elastic width M can stay well below the band scale; shrink the tested temperature interval as w decreases. This particular example contains material-dependent elastic scattering; it diagnoses errors in assigning an experimental slope to an intrinsic mechanism, rather than refuting a bound on a clean metal.
