"""Finite-frequency moment certificates and a detailed-balance band check, stdlib."""
from fractions import Fraction as F
from itertools import combinations
import math


def multiply(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return out


def solve(matrix, rhs):
    a = [list(row) + [v] for row, v in zip(matrix, rhs)]
    for i in range(len(a)):
        k = max(range(i, len(a)), key=lambda j: abs(a[j][i]))
        a[i], a[k] = a[k], a[i]
        pivot = a[i][i]
        assert pivot != 0
        a[i] = [x/pivot for x in a[i]]
        for k in range(len(a)):
            if k != i:
                factor = a[k][i]
                a[k] = [x-factor*y for x, y in zip(a[k], a[i])]
    return [row[-1] for row in a]


def measured(atoms, omega):
    real = sum(w*x/(x*x+omega*omega) for x, w in atoms)
    imag = sum(w*omega/(x*x+omega*omega) for x, w in atoms)
    return real, imag


def moments(atoms, frequencies, include_weight):
    n = 2*len(frequencies) + int(include_weight)
    rows, values = [], []
    for j, omega in enumerate(frequencies):
        p = [F(1)]
        for k, other in enumerate(frequencies):
            if k != j:
                p = multiply(p, [other*other, 0, 1])
        real, imag = measured(atoms, omega)
        for coeff, value in [(p, imag/omega), ([F(0)]+p, real)]:
            rows.append(coeff + [F(0)]*(n-len(coeff)))
            values.append(value)
    if include_weight:
        q = [F(1)]
        for omega in frequencies:
            q = multiply(q, [omega*omega, 0, 1])
        rows.append(q)
        values.append(sum(w for _, w in atoms))
    return solve(rows, values)


def determinant(a):
    if not a:
        return 1
    return sum((-1)**k*entry*determinant([r[:k]+r[k+1:] for r in a[1:]])
               for k, entry in enumerate(a[0]))


def psd(a):
    for k in range(1, len(a)+1):
        for inds in combinations(range(len(a)), k):
            if determinant([[a[i][j] for j in inds] for i in inds]) < 0:
                return False
    return True


def feasible(y, a, b):
    m = len(y)//2

    def matrix(size, polynomial):
        return [[sum(c*y[i+j+k] for k, c in enumerate(polynomial))
                 for j in range(size)] for i in range(size)]

    if len(y) % 2:
        return psd(matrix(m+1, [1])) and psd(matrix(m, [-a*b, a+b, -1]))
    return psd(matrix(m, [-a, 1])) and psd(matrix(m, [b, -1]))


def check_optical_samples():
    atoms = [(F(1), F(1, 2)), (F(3), F(1, 2))]
    omega = F(1)
    reference = measured(atoms, omega)
    assert reference == (F(2, 5), F(3, 10))
    y = moments(atoms, [omega], True)
    y0, y1, y2 = y
    assert y == [F(3, 10), F(2, 5), F(7, 10)]
    assert feasible(y, F(1, 2), 2) and not feasible(y, F(1, 2), F(1999, 1000))
    assert feasible(y, 0, F(7, 4)) and not feasible(y, 0, F(1749, 1000))
    assert feasible(y[:2], 0, F(4, 3)) and not feasible(y[:2], 0, F(1333, 1000))
    print("omega=1: R=2/5, I=3/10; sharp max-rate lower bounds "
          "4/3 (unknown W), 7/4 (W=1), 2 (W=1, lower cutoff 1/2)")
    for fast in [F(2), F(3), F(17), F(10**6)]:
        slow = (fast*y1-y2)/(fast*y0-y1)
        high = (y1-slow*y0)/(fast-slow)
        new = [(slow, (y0-high)*(1+slow**2)), (fast, high*(1+fast**2))]
        assert all(w > 0 for _, w in new)
        assert sum(w for _, w in new) == 1 and measured(new, omega) == reference
        print(f"  identical complex datum and sum: rates {float(slow):.8f}, "
              f"{fast}; fast optical weight {float(new[1][1]):.8f}")
    # Add an inverse moment on a calibrated support [1/2,3]:
    # endpoint measures have a node at 1/2 (upper dc) or at 3 (lower dc).
    for endpoints, weights, step in [((F(1,2), F(2)), (F(1,6), F(5,6)), F(1,1000)),
                                     ((F(1), F(3)), (F(1,2), F(1,2)), F(-1,1000))]:
        a, b = endpoints
        wa, wb = weights
        dc = wa/a + wb/b
        t = dc-y1  # omega=1
        assert feasible([t]+y, F(1,2), 3)
        assert not feasible([t+step]+y, F(1,2), 3)
    print("known W and cutoff [1/2,3]: exact dc interval [2/3,3/4], "
          "integral rate interval [4/3,3/2]; without cutoffs (0,8/5)")
    for include_weight in [False, True]:
        y = moments(atoms, [F(1), F(2)], include_weight)
        assert feasible(y, 1, 3) and not feasible(y, 0, F(2999, 1000))
    phases = [(q*measured(atoms, q)[0]/measured(atoms, q)[1]) for q in (1, 2)]
    assert phases[0] < phases[1]
    print(f"two complex frequencies: lowest possible upper edge=3, "
          f"phase widths={phases[0]}, {phases[1]}")
    # Whitened current u=e1, two independent positive memory kernels.
    delta, g, fast_scale = F(1, 4), F(1, 2), F(200)
    total_visible = 2*delta+g
    fast, fast_fraction = delta+(g+fast_scale)/2, g/(g+fast_scale)
    assert total_visible == 1 and fast > 100 and fast_fraction > 0
    z = F(3, 5)
    diagonal1, diagonal2 = delta+g/2+z, delta+fast_scale/2+z
    projected_inverse = diagonal2/(diagonal1*diagonal2-g*fast_scale/4)
    assert projected_inverse == (1-fast_fraction)/(z+delta) + fast_fraction/(z+fast)
    print(f"two positive memory kernels: total visible width {total_visible}, "
          f"isolated fast pole {fast} with optical weight {fast_fraction}")


def check_pauli_kernel():
    n_energy, n_directions = 12, 4
    ef = 6.0  # energies in units k_B T
    f_bottom = 1/(1+math.exp(-ef))
    f_top = 1/(1+math.exp(ef))
    shifts = range(n_energy//3, 2*n_energy//3+1)
    states = [(q, d) for q in range(n_energy) for d in range(n_directions)]
    quantile = [(q+.5)/n_energy for q, _ in states]
    f = [f_bottom-u*(f_bottom-f_top) for u in quantile]
    energy = [ef+math.log((1-p)/p) for p in f]
    weight = [p*(1-p) for p in f]
    # The quantile grid has equal equilibrium collision weights w(k) dk.
    volume = [1/w for w in weight]
    velocity = [math.sqrt(2*e)*math.cos(2*math.pi*d/n_directions)
                for e, (_, d) in zip(energy, states)]
    energy_mode = [math.cos(2*math.pi*u) for u in quantile]
    energy_factor = 1 - sum(math.cos(2*math.pi*s/n_energy) for s in shifts)/len(shifts)
    separation = min(abs(energy[i]-energy[j]) for i,(r,_) in enumerate(states)
                     for j,(s,_) in enumerate(states) if (s-r)%n_energy in shifts)
    assert separation >= 4/3*math.tanh(ef/2)
    total = .73
    max_error = 0.0
    for fraction in (0.03, .4, 1.0):
        kernel = [[total*((1-fraction)*int(r==s)/n_directions +
                          fraction*int((s-r)%n_energy in shifts)/(len(shifts)*n_directions))
                   for s, _ in states] for r, _ in states]
        collision = [[(total if i==j else 0)-value for j, value in enumerate(row)]
                     for i, row in enumerate(kernel)]
        for i, row in enumerate(kernel):
            assert abs(sum(row)-total) < 1e-14
            for j, value in enumerate(row):
                if value:
                    # Bare transition density per physical final-state volume.
                    wij = weight[i]*value/(f[i]*(1-f[j])*volume[j])
                    wji = weight[j]*kernel[j][i]/(f[j]*(1-f[i])*volume[i])
                    assert abs(math.log(wij/wji) + energy[j]-energy[i]) < 2e-13
            assert abs(sum(c*x for c,x in zip(collision[i], energy_mode))
                       - total*fraction*energy_factor*energy_mode[i]) < 2e-14
        for frequency in (.19, 1.3, 9.0):
            mat = [[c - (1j*frequency if i==j else 0) for j,c in enumerate(row)]
                   for i,row in enumerate(collision)]
            response = solve(mat, velocity)
            value = sum(v*h for v,h in zip(velocity,response))/sum(v*v for v in velocity)
            max_error = max(max_error, abs(value-1/(total-1j*frequency)))
    assert max_error < 2e-13
    print(f"48-state Pauli kernels: detailed balance verified; three inelastic fractions, "
          f"three frequencies, maximum optical error {max_error:.2e}")
    print(f"minimum inelastic transfer {separation:.8f} k_B T; "
          f"rigorous continuum lower bound {4/3*math.tanh(ef/2):.8f} k_B T")


if __name__ == "__main__":
    check_optical_samples()
    check_pauli_kernel()
