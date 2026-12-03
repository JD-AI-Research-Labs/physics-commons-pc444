# Two clean microscopic tests of a Planckian transport bound

A clean electron–phonon lattice can have a Drude peak much wider than the thermal frequency while its resistivity increases linearly with temperature. The phonons exchange little energy per scattering event. A clean array of interacting electronic wires gives a different test. Its transverse optical scaling function has a computable slowest pole. Its rate can be arbitrarily large in thermal units, but whenever the transverse resistivity increases with temperature, the same model obeys a sharp upper coefficient of π. Both statements concern specified transport limits of microscopic Hamiltonians. Write θ = k_B T/ℏ. In intermediate formulas temperature and angular frequency have energy units, k_B = ℏ = 1.

## A wide Drude peak in a degenerate electron–phonon metal

Take N identical electron flavors on an inversion-symmetric lattice and one Hermitian matrix of N² optical displacements on each site. For band energy ξₖ, oscillator stiffness K and mass M, use

    H_el = Σ_ka ξ_k c†_ka c_ka,       Ω₀ = √(K/M),
    H_ep = (α/√N) Σ_Rab X_R,ab c†_R,a c_R,b.

The identical local oscillators have harmonic kinetic and potential energy. Normalize their high-temperature covariance so that the summed electronic variance is α²T/K. There is no quenched disorder. Set λ = α²ν/K, with ν the one-flavor density of states at the Fermi energy. Take the thermodynamic normal-state and large-N limit at fixed λ first, and the adiabatic regime Ω₀/T ≪ 1. In this model phonon self-energy feedback and crossed electron self-energy diagrams are suppressed at large N. The lattice phonons scatter across the Brillouin zone. In the zero-wave-vector optical calculation the momentum-independent vertex kernel acts on an odd band velocity, so the vertex correction vanishes. The resulting finite intrinsic conductivity is explicit. [Werman and Berg, Eqs. (2), (4)–(8)](https://arxiv.org/pdf/1512.00041)

Use a Fermi surface away from band edges and singularities, with smooth electronic and velocity-weighted densities of states on an energy scale W_F. To leading order in Ω₀/T the momentum-independent saddle is

    Σ(z) = (λ T/ν) ∫ dξ ν(ξ)/[z−ξ−Σ(z)].

For λT ≪ W_F and frequencies of order λT the imaginary part on the real axis is −γ = −πλT [1+o(1)]. This follows from the approximate-identity Lorentzian sampled by the smooth DOS as γ/W_F → 0. Absorb the constant real part into the chemical potential. Its variation across this window is relatively o(1) under the same smooth-band assumption. In the special case ν constant on [−W,W], the band-center half-width solves γ = 2λT arctan(W/γ) exactly in the classical large-N saddle.

The conductivity pole follows from the optical bubble. With the convention A_ξ(u)=γ/{π[(u−ξ)²+γ²]}, the integral of the two electronic lines and that of the thermal occupation factor are

    ∫dξ A_ξ(u) A_ξ(u+ω) = (2γ)/{π[ω²+(2γ)²]},
    ∫du [f(u)−f(u+ω)]/ω = 1.

The second equality also holds for ω ≫ T. Pulling out the smooth transport DOS gives the complex Drude response for the leading scaling function. In angular-frequency units it is

    σ_xx(ω) = D_xx/(Γ−iω),       Γ/θ = 2πλ [1+o(1)],                 (1)

where D_xx = N e²ν⟨v_x²⟩_FS in the above natural units. The factor of two converts the one-particle half-width to the width of the product of two lines. Equivalently, the scaled real line shape is [1+(ω/Γ)²]⁻¹, whose causal transform with decaying high-frequency behavior is (1−iω/Γ)⁻¹. The pole and real-frequency half-width in this scaling function coincide. Use D_xx/N and σ/N when taking N → ∞.

For any fixed λ the classical limit can be taken as accurately as desired, keeping Ω₀ strictly positive before the limit, and the band separation can be taken as large as desired. Next increase λ along this family. For example take T/W_F = λ⁻³ and take Ω₀/T → 0 sufficiently fast at each λ. The width remains small versus W_F, hence a long mean free path is compatible with Γ/θ → ∞. In the normal-state window at fixed material parameters ρ ∝ T to leading order. These nested limits establish a broad *transport* pole in the scaled complex response. Uniform control of the ultimate late-time tail or of all poles of every finite-N quantum lattice does not follow from real-axis convergence. In particular a much narrower contribution of vanishing weight is not excluded by (1).

At finite Ω₀ an electron absorbing or emitting a phonon exchanges energy ℏΩ₀. Its ratio to k_B T vanishes in the controlled optical limit. The current can reverse substantially in one such collision. Thus a claim covering all temperature-induced phonon scattering or the width of every clean Drude metal fails here. A claim specifically about strong redistribution of thermal electronic energy remains a different question. Real materials can also suffer ordering or lattice instabilities as the coupling increases. The flavor limit in this construction is essential for controlling lattice feedback. Comparison with a bound on energy redistribution calls for an independent energy-sensitive measurement. [Werman and Berg](https://doi.org/10.1103/PhysRevB.93.075109) · [Hartnoll and Mackenzie, discussion of quasi-elastic scattering](https://arxiv.org/abs/2107.07802)

## Pure electrons and the nearest pole of transverse conductivity

Consider identical gapless spinless wires with a uniform nearest-neighbor transverse single-electron hopping amplitude t⊥. A vector potential enters that hopping by the Peierls phase. At zero field its derivative gives the transverse charge current proportional to i e a⊥ t⊥ Σ_j∫dx (ψ†_{j+1}ψ_j − h.c.). The leading nonzero bulk optical response is of order t⊥². Its Kubo kernel therefore factorizes into interacting single-chain Green functions evaluated at t⊥=0, with the diamagnetic subtraction fixed by gauge invariance. Define the Luttinger parameter K_L, η=(K_L+K_L⁻¹−2)/2, a=η/2 and x=ω/(4πθ). The infinite homogeneous, field-free array gives

    σ_dc^(2) = C(K_L) t⊥² T^(2η−1),       C(K_L)>0 for η>0,
    Re σ_perp^(2)(ω) / σ_dc^(2) = Θ_η(x),
    Θ_η(z) = [sinh(2πz)/(2πz)] [(a²+z²)/a²]
             × Γ(a+iz)² Γ(a−iz)² / Γ(a)⁴.                            (2)

Here the superscript includes the factor t⊥². The chiral weights of the hopping operator are 1+a and a, exchanged for the opposite movers. The thermal Fourier transforms produce the two Gamma-function factors, and Γ(1+a+iz) = (a+iz)Γ(a+iz) supplies the quadratic factor. The thermal commutator supplies the sinh. The original derivation gives the full real-frequency function and dc prefactor. [Lopatin, Georges and Giamarchi, Eqs. (58)–(61), (70), (75)–(76)](https://arxiv.org/pdf/cond-mat/0008066) · [Georges, Giamarchi and Sandler](https://arxiv.org/abs/cond-mat/0001063)

**Actual retarded pole of the scaling coefficient.** On the real line the sum of the retarded and advanced conductivities is 2σ_dc^(2)Θ_η. The advanced response is analytic in the open lower half-plane. Consequently 2σ_dc^(2)Θ_η(z) minus the advanced response gives the continuation of the retarded response across the real axis. Standard subtractions when the fixed-point spectrum grows at large frequency contribute contact polynomials and preserve all finite poles. This continuation also follows by taking the Cauchy transform of the spectral measure with sufficient polynomial subtractions and applying its boundary jump relation. In particular the nearest singularity of (2) below the real line is an optical decay pole, regardless of whether a Drude fit is appropriate.

The candidates are z_n=−i(a+n), n=0,1,… . At z₀ the double Gamma pole loses one power to a²+z². If η is noninteger, its remaining residue is

    Res_{z=−ia} Θ_η(z) = i sin(2πa) Γ(2a)² / [π a² Γ(a)⁴].           (3)

At positive integer η the additional zero of sinh cancels this first pole. The next candidate is then a double Gamma pole reduced by only one power by sinh, leaving a nonzero residue. The nearest rate in either case is

    Γ_perp/θ = 2πη,                 η>0 noninteger,
    Γ_perp/θ = 2π(η+2),             η a positive integer.             (4)

The noninteracting η=0 case has a ballistic contribution. As η tends to a positive integer the generic leading-pole residue tends to zero, so the change of *nearest visible pole* at the precise exceptional exponent is consistent with continuity of real-frequency response. Except at such cancellations, higher candidates have double poles. The line shape in (2) generally contains many modes. A half-width or integrated-weight estimator cannot in general be substituted for (4).

**A microscopic tuning parameter.** Take each wire to be the half-filled spinless chain with hopping t∥ and interaction V(n_j−½)(n_{j+1}−½). Put Δ=V/(2t∥). On the homogeneous gapless side −1<Δ<1 the exact Bethe-ansatz value is K_L=π/[2(π−arccos Δ)]. In particular, choose

    K_L = 1+η+√[η(η+2)],        Δ = −cos[π/(2K_L)].

Every finite η>0 is reached at Δ>−1 without static disorder, and the ground state of an individual wire remains gapless. For a sequence of noninteger η→∞, (4) is unbounded while σ_dc^(2) is strictly positive at every T>0. The order of limits matters. At each finite η take the thermodynamic limit and isolate the leading transverse hopping coefficient at a positive T in the normal state. Take both k_B T and ℏΓ_perp well below the chain's linear-dispersion cutoff. Make t⊥ sufficiently small at that T so that both coherent dimensional crossover and any induced ordering scales are lower than T. For example the running dimensionless single-electron hopping scales as (t⊥/E₀)(T/E₀)^(η−1) in energy units at the decoupled fixed point. Pair hopping generated at higher order can be relevant on the attractive side, so a fixed nonzero hopping cannot be held down to arbitrarily low T in this argument. There is no uniform cutoff as Δ approaches −1. [Pereira et al., Eqs. (3.16)–(3.17)](https://arxiv.org/pdf/0706.4327) · [Lopatin et al., scope of hopping expansion](https://arxiv.org/pdf/cond-mat/0008066)

**A sharp bound in the metallic-slope sector.** At fixed Hamiltonian parameters within this same scaling window let s=d ln ρ_perp/d ln T=1−2η. For noninteger η the rate and slope obey

    Γ_perp/θ = π(1−s).                                                (5)

Consequently s≥0 implies Γ_perp≤πθ. Equality holds for the flat leading resistivity at η=½, while strictly positive slopes approach the same supremum. In this range the exceptional positive integers cannot occur. The conclusion even survives a parallel sum of independent arrays with different η. At a given T the total s is a conductivity-weighted average of the individual 1−2η. If s≥0 there is at least one η≤½. The smallest η then supplies the nearest pole of the sum, since equal-η terms have the same normalized residue and positive dc coefficients and all larger η have their first pole farther away. Hence Γ_min/θ ≤ π(1−s) for that sum as well.

The fast examples have a transverse resistivity that rises on cooling. They are gapless electronic conductors along the wires and have a finite intrinsic transverse conductivity in the controlled temperature window. They do not establish arbitrarily fast energy redistribution in an isotropic, metallic-slope strange metal. Electron hopping excites the many-body continua of the interacting wires. The longitudinal fixed-point dynamics itself is integrable. The optical pole in (4) characterizes decay of transverse current following a weak field pulse, not a population-energy thermalization eigenvalue. The leading t⊥² coefficient is an exactly specified response observable of the decoupled fixed point. Subleading perturbations can introduce smaller-weight, longer-lived modes in a fixed microscopic sample. These qualifications distinguish (4) from a statement about all transport poles of a finite-hopping Hamiltonian.

## Reproduction

Run `python verify_microscopic.py` with SciPy from this directory. The calculation solves the finite-band self-consistency equation, integrates the two-Lorentzian optical bubble, and independently evaluates the real-frequency function using the Fourier integral of (2 cosh u)⁻²ᵃ. It checks the analytic pole residues, including the integer cancellations. For λ=256 the finite-band value 2γ/T is 1608.4464. At η=10.3 the purely electronic pole gives Γ_perp/θ=64.7168 with s=−19.6. At η=½ it gives π. The local verified interpreter was `python3` with SciPy 1.18.1. [Verification program](verify_microscopic.py) · [Recorded output](microscopic_output.txt)
