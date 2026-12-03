"""Reproduce the published slope ratios, Fig. 2 digitization, and contour example."""

import argparse
import hashlib
import math
from pathlib import Path
import re
import statistics
import zlib


# Legros et al., Table 1. Sheet resistivities in ohms per kelvin.
# Each pair contains the central value and the uncertainty printed by the authors.
SLOPES = [
    ('Bi2212', (8.0, 0.9), (7.4, 1.4)),
    ('Nd-LSCO', (7.4, 0.8), (10.6, 3.7)),
    ('PCCO', (1.7, 0.3), (2.1, 0.1)),
    ('LCCO', (3.0, 0.45), (2.6, 0.3)),
]

# Poniatowski et al., arXiv:2109.00513v2, page 3, Fig. 2.
# PDF image-object number, temperature-equivalent top of y axis (kelvin),
# triples of (top pixel, center-column median pixel, bottom pixel) at 100,200,275 K.
PANELS = [
    (0.15, 211, 1400, [(3658, 3707, 3758), (2544, 2614.5, 2691), (1333, 1416.5, 1501)]),
    (0.16, 212, 1200, [(3669, 3719, 3769), (2619, 2686.5, 2754), (1507, 1591, 1665)]),
    (0.17, 213, 1000, [(3645, 3696, 3747), (2522, 2589.5, 2657), (1379, 1458.5, 1546)]),
]
TEMPERATURES = (100, 200, 275)
PDF_SHA256 = 'bf9cdbeccce99da2736e5a66210ada8e50239094abe27a885895c092a327b7b9'


def read_figure(pdf, object_number):
    # This extractor targets one checksum-identified PDF, not arbitrary PDF files.
    pattern = rb'\n' + str(object_number).encode() + rb' 0 obj\s*<<(.*?)>>\s*stream\r?\n'
    header = re.search(pattern, pdf, re.DOTALL)
    length = int(re.search(rb'/Length\s+(\d+)', header[1])[1])
    image = zlib.decompress(pdf[header.end():header.end() + length])
    assert len(image) == 6432 * 4923 * 3
    readings = []
    for temperature in TEMPERATURES:
        column = round(1149 + (5538 - 1149) * temperature / 325)
        top, bottom = 4103, 570
        for x in range(column - 14, column + 15):
            rows = []
            for y in range(570, 4104):
                index = 3 * (y * 6432 + x)
                color = image[index:index + 3]
                if max(color) - min(color) > 45:
                    rows.append(y)
            top = min(top, rows[0])
            bottom = max(bottom, rows[-1])
            if x == column:
                center = statistics.median(rows)
        readings.append((top, center, bottom))
    return readings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pdf', type=Path, help='optional original arXiv:2109.00513v2 PDF')
    args = parser.parse_args()
    pdf = args.pdf.read_bytes() if args.pdf else None
    if pdf is not None and hashlib.sha256(pdf).hexdigest() != PDF_SHA256:
        raise ValueError('This extractor requires the Fig. 2 source version identified in evidence.md')

    print('Legros Table 1: measured / predicted, rectangular input sensitivity')
    for material, (a, da), (b, db) in SLOPES:
        print(f'{material:8} {a/b:.3f}  [{(a-da)/(b+db):.3f}, {(a+da)/(b-db):.3f}]')

    print('\nPoniatowski Fig. 2: x, T/K, alpha, figure-reading envelope')
    for doping, object_number, axis_height, readings in PANELS:
        if pdf is not None:
            assert read_figure(pdf, object_number) == readings
        for temperature, (top, center, bottom) in zip(TEMPERATURES, readings):
            scale = axis_height / ((4103 - 570) * temperature)
            alpha = (4103 - center) * scale
            lower = (4103 - bottom - 14) * scale
            upper = (4103 - top + 14) * scale
            print(f'{doping:.2f} {temperature:3} {alpha:.3f}  [{lower:.3f}, {upper:.3f}]')

    print('\nUnit-radius circular Fermi contour: u, quadrature m_c/m_D, exact')
    angles = [2 * math.pi * i / 20000 for i in range(20000)]
    for u in (0, 0.8, 0.99, 0.9999):
        speed = [1 + u * math.cos(4 * angle) for angle in angles]
        density_of_states = statistics.fmean(1 / v for v in speed)
        directional_weight = 2 * statistics.fmean(
            v * math.cos(angle)**2 for v, angle in zip(speed, angles))
        result = density_of_states * directional_weight
        exact = 1 / math.sqrt((1 - u) * (1 + u))
        assert math.isclose(result, exact, rel_tol=1e-11)
        print(f'{u:.4f}  {result:.9f}  {exact:.9f}')


if __name__ == '__main__':
    main()
