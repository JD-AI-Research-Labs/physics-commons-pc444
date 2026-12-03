# What the transport experiments measure

Write \(\alpha(T)=\hbar\Gamma(T)/(k_BT)\), with \(\Gamma\) in radians per second. A half-width quoted in cycles per second is \(\Gamma/(2\pi)\). In the single-pole convention \(\sigma(\omega)=D/(\Gamma-i\omega)\), an independent coherent weight gives \(\Gamma=D\rho\). Subtraction gives \(\Delta\Gamma=D[\rho(T)-\rho_0]\) only for a common fixed weight and additive residual rate. The measured resistivity and the identification of its intrinsic part have different uncertainties. Hartnoll and Mackenzie discuss the different transport, single-particle and many-body times. The 2025 community report asks for a more precise transport time and a derivation of a bound if one exists. It is a workshop synthesis. [Hartnoll and Mackenzie, RMP 94, 041002 (2022)](https://arxiv.org/abs/2107.07802) · [Alexandradinata et al., SciPost Phys. Comm. Rep. 8 (2025), pp. 18–19](https://doi.org/10.21468/SciPostPhysCommRep.8)

## A low-temperature comparison and its uncertainties

Legros et al. compared the normal-state resistivity slope per conducting plane, \(A_1^{\square}\), with the coefficient \(B=m^*k_B/(n e^2\hbar d)\) predicted for \(\alpha=1\) and plane spacing \(d\). Here are four independently recomputed ratios from their Table 1. Both input slopes have units of ohms per kelvin. The final column propagates the published input ranges by extremizing the ratio over their rectangle. It is a sensitivity interval. The published uncertainties include experimental systematics, so these rows cannot be combined as independent Gaussian measurements. For the electron-doped films the authors give film thickness as a source of roughly 15% uncertainty in the measured slope. [Legros et al., Table 1 and Methods](https://arxiv.org/pdf/1805.02512)

| Material, doping | Measured \(A_1^{\square}\) | Predicted \(B\) | Recomputed \(A_1^{\square}/B\) | Authors’ \(\alpha\) | Input-range sensitivity |
|---|---:|---:|---:|---:|---:|
| Bi2212, \(p=0.23\) | 8.0 ± 0.9 | 7.4 ± 1.4 | 1.081 | 1.1 ± 0.3 | 0.807–1.483 |
| Nd-LSCO, \(p=0.24\) | 7.4 ± 0.8 | 10.6 ± 3.7 | 0.698 | 0.7 ± 0.4 | 0.462–1.188 |
| PCCO, \(x=0.17\) | 1.7 ± 0.3 | 2.1 ± 0.1 | 0.810 | 0.8 ± 0.2 | 0.636–1.000 |
| LCCO, \(x=0.15\) | 3.0 ± 0.45 | 2.6 ± 0.3 | 1.154 | 1.2 ± 0.3 | 0.879–1.500 |

For Nd-LSCO the mass input averages over a logarithmically varying \(C_{\rm el}/T\). For the electron-doped family the study uses cyclotron-mass information, including quantum oscillations on a related compound. A separate angle-dependent magnetoresistance measurement on Nd-LSCO, fit to a Fermi surface and angular scattering model, gave an isotropic thermal coefficient \(1.2\pm0.4\) alongside anisotropic residual scattering. The evidence supports an order-one thermal rate in this regime. The central value of either estimate and its uncertainty do not determine a sharp upper constant. [Legros et al.](https://arxiv.org/pdf/1805.02512) · [Grissonnanche et al., Nature 595 (2021)](https://doi.org/10.1038/s41586-021-03697-8)

## Warm the same electron-doped family

Poniatowski et al. use \(n=9\times10^{27}\,\mathrm{m}^{-3}\) and \(m^*=3m_e\) for three LCCO films. They find a crossover near 50 K from approximately linear low-temperature resistivity to a superlinear regime described by \(T^2\). We digitized the original coloured curves in Fig. 2 and divided each vertical ordinate \(\hbar\Delta\Gamma/k_B\) by the horizontal temperature. These are secant ratios after residual subtraction. A derivative \(\hbar\,d\Gamma/(k_B\,dT)\) would be a different observable for a nonlinear curve. [Poniatowski et al., PRB 104, 235138 (2021), Figs. 1–3](https://arxiv.org/pdf/2109.00513v2)

| LCCO doping | 100 K | 200 K | 275 K | Figure-reading envelope at 275 K |
|---|---:|---:|---:|---:|
| 0.15 | 1.57 | 2.95 | 3.87 | 3.73–4.01 |
| 0.16 | 1.30 | 2.41 | 3.10 | 2.99–3.22 |
| 0.17 | 1.15 | 2.14 | 2.72 | 2.62–2.82 |

The high-temperature curves use zero field and the low-temperature portions use doping-dependent fields to expose the normal state. The original paper's separate optical check integrates PCCO conductivity for \(x=0.17,0.19\) up to 1 and 2 eV. Approximately temperature-independent integrated weight in this related compound supports the authors’ scaling choice. It does not resolve a low-frequency pole or its inelastic fraction in the three LCCO films. The authors argue for an electronic mechanism from the quadratic law and describe its origin as unknown. The finite-temperature ratios rule out a unit upper bound on this prescribed estimator. A finite data set cannot exclude every order-one coefficient. No experimental confidence interval for the microscopic rate follows from the width of the printed curves. [Original measurements and discussion, pp. 3–4](https://arxiv.org/pdf/2109.00513v2)

**Digitization.** The checker stores the measured image coordinates. With the optional original PDF it re-extracts the three embedded 6432-by-4923 RGB images. The common frame spans pixel centres 1149–5538 horizontally (0–325 K) and 4103–570 vertically (0 to 1400, 1200 or 1000 K). For each temperature it finds the median coloured pixel of the central column. The envelope includes the full coloured stroke over 29 adjacent columns (about ±1 K) with another 14 vertical pixels for calibration. It represents graphical readout only. The ordinate already contains the authors’ shared mass and density assumptions, whose uncertainty is absent from the digitization. Both the default and PDF-backed commands use the Python standard library. [Original PDF](https://arxiv.org/pdf/2109.00513v2)

```sh
python3 verify_evidence.py
python3 verify_evidence.py --pdf /path/to/2109.00513v2.pdf
```

## A directional mass calibration that can be bounded

Consider a two-dimensional inversion- and fourfold-symmetric dispersion, including its speed field. Take a Fermi contour enclosing area \(A\), with positive Fermi speed \(v\), perimeter \(L\) in wavevector space, degeneracy \(g\), and one uniform kinetic decay rate. Use a single electron or hole pocket and its carrier density. Assume the low-temperature independent-quasiparticle current \(e\mathbf v\) with no vertex modification. Then

\[
 n_{2D}=gA/(2\pi)^2,\quad m_c=\frac{\hbar}{2\pi}\oint\frac{ds}{v},\quad
 D_{xx}=\frac{g e^2}{(2\pi)^2\hbar}\oint\frac{v_x^2}{v}\,ds
       =\frac{g e^2}{2(2\pi)^2\hbar}\oint v\,ds.
\]

The cyclotron formula follows by differentiating the enclosed orbit area in energy. The Drude weight follows by integrating \(e^2v_x^2\delta(\epsilon-\epsilon_F)\) over momentum states. This same contour gives the thermodynamic density of states proportional to \(m_c\). Write \(m_{D,x}=n_{2D}e^2/D_{xx}\), \(I=L^2/(4\pi A)\), and let \(\langle\cdot\rangle\) denote arclength averaging. With independently measured speed limits \(0<v_-\le v\le v_+\),

\[
  1\le I\le \frac{m_c}{m_{D,x}}=I\langle v\rangle\langle 1/v\rangle
  \le I\frac{(v_++v_-)^2}{4v_+v_-}.
\]

The first inequalities are isoperimetry and Cauchy–Schwarz. For the last, \((v-v_-)(v_+-v)\ge0\) implies \(\langle v\rangle+v_-v_+\langle1/v\rangle\le v_-+v_+\). The arithmetic–geometric mean inequality finishes the proof. Thus if \(\Gamma_c=(n_{2D}e^2/m_c)\rho_{\square}\) is the thermodynamic-mass estimate, the measured shape factor and speed contrast bracket the true pole rate \(\Gamma=(m_c/m_{D,x})\Gamma_c\) under the stated assumptions. Circle and constant speed give equality throughout.

Even an exactly circular contour admits \(v(\theta)=v_0(1+u\cos4\theta)\) with \(0\le u<1\). A smooth dispersion realizing it near the orbit is \(\epsilon_F+\hbar v(\theta)(k-k_F)\), smoothly extended away from that annulus. Direct angular integration gives \(m_c/m_{D,x}=(1-u^2)^{-1/2}\), which is already 7.09 at \(u=0.99\). Taking temperature sufficiently low for each fixed \(u\) keeps the contour approximation valid. Circular shape alone therefore gives no finite calibration factor. Real bilayers, several pockets, energy dependence, anisotropic decay, and vertex corrections require their own current calibration. This example quantifies one possible bias and supplies no correction specific to the measured cuprates.

## How the scattering mechanism changes the comparison

- **Current and energy.** In a momentum-conserving Galilean one-component continuum, \(J=eP/m\) is conserved even when collisions redistribute quasiparticle energies. Momentum transfer to the lattice, disorder, another momentum sink, or a component of current orthogonal to conserved momentum changes this conclusion. A cooling experiment measures relaxation of an excess energy distribution into a bath. Equilibrium optical conductivity couples to an electric current. Equal time dimensions impose no equality between the two observables. [Hartnoll and Mackenzie, sections on transport and thermalization](https://arxiv.org/abs/2107.07802)
- **Electron–phonon equipartition.** When \(\hbar\omega_{\rm ph}\ll k_BT\ll E_F\), phonons can strongly relax current even though the energy transfer per collision is small on the thermal scale. At leading order the bare-band transport rate is \(2\pi\lambda_{\rm tr} k_BT/\hbar\). On an isotropic Fermi sphere the nonnegative scattering kernel for \(\lambda\) is reweighted by \(1-\cos\theta\) for \(\lambda_{\rm tr}\), giving the rigorous angular inequality \(0\le\lambda_{\rm tr}\le2\lambda\) within this model. Stability and the range of perturbation theory constrain how far increasing the coupling describes a metal. Holstein Monte Carlo supports a metallic stability crossover at strong coupling within the simulated regime. Quasielastic phonon results do not settle an upper bound restricted to large-energy-transfer electronic events. [Murthy et al., *A stability bound on the T-linear resistivity of conventional metals*](https://arxiv.org/abs/2112.06966)
- **Parallel conduction.** Time-domain THz and dc measurements on two FeTe$_{1-x}$Se$_x$ films resolve a narrow Drude-like contribution with a temperature-dependent width and a broad component whose approximately constant contribution is observable within the measurement window. The broad width is poorly constrained there. A narrow-channel width can have an order-one thermal slope even when the total dc resistivity has a different temperature dependence. Another study finds that optical plasma weight proportional to hole doping reconciles cuprate slope trends with a common high-temperature rate. Both results show why a weight measurement matters. [FeTeSe spectroscopy (2026)](https://doi.org/10.1038/s41567-026-03266-8) · [Shekhter et al., optical and transport comparison (2026)](https://doi.org/10.1038/s41467-026-75673-7)
- **Thermalization theorems.** Abiuso et al. derive a lower time bound for a process that can prepare Gibbs states for a nontrivial family of Hamiltonians. Applying that result to a measured current would require a link between the Gibbs-preparation task and the measured conductivity pole. Such a link is absent from the definition of a single-metal linear response. [Abiuso et al., *An information-theoretic proof of the Planckian bound for thermalization* (2026)](https://doi.org/10.1038/s41567-026-03397-y)
