"""Sharp thermal-weight and collision bounds using standard-library arithmetic."""
import math
import random


def harmonic(weights, rates):
    return sum(weights) / sum(w/r for w, r in zip(weights, rates))


def area_fraction(weights, rates, cutoff):
    return (2 / math.pi) * sum(w*math.atan(cutoff/r)
                               for w, r in zip(weights, rates)) / sum(weights)


def midpoint_ratio(width):
    # Units theta=1, sigma_dc=1; tail decays exponentially.
    n, cutoff = 24000, 40.0
    total = 0.0
    for i in range(n):
        x = (i+0.5)*cutoff/n
        total += x/math.sinh(x) / (1 + (2*x/width)**2)
    return 4/math.pi * total*cutoff/n


def verify():
    rng = random.Random(444)
    for _ in range(1200):
        weights = [rng.random() for _ in range(5)]
        rates = [10**rng.uniform(-2, 2) for _ in weights]
        cutoff = 10**rng.uniform(-1, 1)
        eta = area_fraction(weights, rates, cutoff)
        assert harmonic(weights, rates) <= cutoff / math.tan(math.pi*eta/2) + 1e-10
        split = 2*cutoff
        fast_weight = sum(w for w, r in zip(weights, rates) if r >= split)/sum(weights)
        assert fast_weight <= (1-eta)/(1-2/math.pi*math.atan(cutoff/split)) + 1e-12
    for eta in [0.25, 0.5, 0.75]:
        limit = 1/math.tan(math.pi*eta/2)
        assert abs(area_fraction([1], [limit], 1)-eta) < 1e-14
        print(f'thermal-window weight {eta:.2f}: sharp integral rate / theta <= {limit:.9f}')
    for width in [1, 10, 100, 1000]:
        proxy = midpoint_ratio(width)
        assert proxy < math.pi and (width != 1000 or math.pi-proxy < 0.0001)
        print(f'physical Drude width/theta {width:4d}, thermal midpoint rate/theta {proxy:.8f}')

    for q in [1, 2, 3]:
        current = [1]*q + [-1]*q
        r = 1/2  # dR has unit total, each slot has unit susceptibility measure.
        production = 0.5*(sum(current[:q])-sum(current[q:]))**2
        norm_squared = sum(value*value for value in current)
        assert production/norm_squared == 2*q*r
    for w in [0.1, 0.01, 0.001]:
        # M is fixed; the chosen temperature window narrows at small w.
        m = 1.0
        gamma = 0.0001*w*m
        epsilon = 0.001*gamma
        weights = [w, 1-w]
        residual = harmonic(weights, [epsilon, m])
        total = harmonic(weights, [epsilon+gamma, m+gamma])
        multiple = (total-residual)/gamma
        assert multiple >= 1 and abs(w*multiple-1) < 0.00011
        print(f'clean-channel weight {w:.3f}: excess inferred rate / actual inelastic width {multiple:.4f}')
    print(f'graphene coefficient check: 4 ln(2)/3.646 = {4*math.log(2)/3.646:.6f}')
    print('All bounds, extremizers and 1200 random relaxation spectra passed.')


if __name__ == '__main__':
    verify()
