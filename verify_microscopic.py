"""Check the clean-metal Drude limit and transverse Luttinger-liquid optical poles."""

import cmath
import math

import scipy
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gamma, loggamma


def flat_band_width(coupling, temperature, half_bandwidth):
    def gap_equation(width):
        return width - 2 * coupling * temperature * math.atan(half_bandwidth / width)

    return brentq(gap_equation, 1e-18, math.pi * coupling * temperature, xtol=1e-16)


def lorentzian_overlap_ratio(frequency):
    # The integration variable is the band energy measured in single-particle half-widths.
    def integrand(energy):
        return 1 / ((1 + energy**2) * (1 + (energy - frequency) ** 2))

    integral = quad(integrand, -math.inf, math.inf, epsabs=1e-13, epsrel=1e-13)[0]
    return 2 * integral / math.pi


def theta(eta, z):
    a = eta / 2
    thermal_factor = cmath.sinh(2 * math.pi * z) / (2 * math.pi * z) if z else 1
    beta_factor = cmath.exp(2 * (loggamma(a + 1j * z) + loggamma(a - 1j * z) - 2 * loggamma(a)))
    return thermal_factor * ((a + 1j * z) * (a - 1j * z) / a**2) * beta_factor


def real_theta_quadrature(eta, x):
    # Bilateral Fourier transform of (2 cosh u)^(-eta), reduced by evenness.
    def envelope(u):
        return math.exp(-eta * (u + math.log1p(math.exp(-2 * u))))

    normalization = quad(envelope, 0, math.inf, epsabs=1e-13, epsrel=1e-13)[0]
    # The discarded one-sided tail is at most exp(-48)/eta.
    transform = quad(lambda u: envelope(u) * math.cos(2*x*u), 0, 48/eta,
                     epsabs=1e-13, epsrel=1e-13, limit=200)[0]
    return math.sinh(2 * math.pi * x) / (2 * math.pi * x) * (1 + (2*x/eta)**2) * (transform/normalization)**2


def first_residue(eta):
    a = eta / 2
    return 1j * math.sin(2 * math.pi * a) * (gamma(2*a) / gamma(a)**2)**2 / (math.pi * a**2)


def extrapolated_residue(eta, index, step=1e-6):
    # Symmetric real offsets cancel the first regular correction to the residue.
    pole = -1j * (eta/2 + index)
    return step * (theta(eta, pole + step) - theta(eta, pole - step)) / 2


def main():
    print(f'SciPy {scipy.__version__}; k_B=hbar=1')
    print('Flat DOS [-1,1], T=lambda^(-3); leading large-N classical-phonon saddle')
    print(' lambda    2*gamma/T    gamma/(pi*lambda*T)')
    for coupling in (4, 16, 64, 256):
        temperature = coupling**-3
        width = flat_band_width(coupling, temperature, 1)
        print(f'{coupling:7} {2*width/temperature:14.8f} {width/(math.pi*coupling*temperature):22.9f}')
        assert 1 / (1 + 2 * coupling * temperature) <= width / (math.pi * coupling * temperature) + 1e-13 <= 1 + 1e-12
    overlap_error = max(abs(lorentzian_overlap_ratio(x) - 1/(1+(x/2)**2)) for x in (0, 0.3, 1, 2, 4, 8))
    print(f'Max absolute Lorentzian bubble line-shape error: {overlap_error:.3e}')
    assert overlap_error < 2e-13

    print('Clean electronic transverse response (leading weak hopping)')
    print('   eta     XXZ Delta   rho slope s   first rate/T   residue rel.err   real-shape error')
    for eta in (0.2, 0.5, 1.3, 5.3, 10.3):
        k = 1 + eta + math.sqrt(eta * (eta + 2))
        delta = -math.cos(math.pi / (2 * k))
        recovered_k = math.pi / (2 * (math.pi - math.acos(delta)))
        assert abs(recovered_k / k - 1) < 1e-12
        residue_error = abs(extrapolated_residue(eta, 0)/first_residue(eta)-1)
        shape_error = max(abs(real_theta_quadrature(eta, x)/theta(eta, x).real-1) for x in (0.08, 0.35, 0.7))
        slope = 1 - 2 * eta
        rate = 2 * math.pi * eta
        print(f'{eta:6.1f} {delta:13.9f} {slope:13.5f} {rate:14.8f} {residue_error:17.3e} {shape_error:18.3e}')
        assert residue_error < 1e-8 and shape_error < 1e-9
        assert abs(rate - math.pi * (1 - slope)) < 1e-12

    print('Integer-eta cancellation: numerical residues of Theta at x=-i(a+n)')
    for eta in (1, 2, 3):
        first = extrapolated_residue(eta, 0)
        second = extrapolated_residue(eta, 1)
        alternate = extrapolated_residue(eta, 1, step=3e-6)
        print(f'eta={eta}: |Res_0|={abs(first):.3e}, Im Res_1={second.imag:.9f}, first rate/T={2*math.pi*(eta+2):.7f}')
        assert abs(first) < 1e-8 and abs(second) > 1e-3
        assert abs(second / alternate - 1) < 1e-8


if __name__ == '__main__':
    main()
