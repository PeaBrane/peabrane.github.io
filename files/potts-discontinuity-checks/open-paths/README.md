# Arithmetic for the open paths in dimensions 4 through 24

Yan Ru Pei, 21 December 2026. Supplement to version 4 of *Discontinuity of the Potts transition and decay of critical connectivities*. [Paper and current version](https://peabrane.github.io/files/potts-discontinuity.html)

The programs check the hypotheses of the open-path criterion in Section 6 of the paper, with the parameters of its appendix. They need Python 3 with numpy and scipy. The recorded output was produced with Python 3.13.5, numpy 2.2.6 and scipy 1.16.0. The first program takes about 20 seconds and the second about one.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B bounds.py > reproduced.txt
cmp reproduced.txt bounds.txt
python3 -B direct.py > reproduced-direct.txt
cmp reproduced-direct.txt direct.txt
```

## Reading the files

* rows.csv has one row per dimension with the number of colors q, the leaf length n, the field strength z and the first separations Δ. Later separations are ⌈9Δ/5⌉.
* bounds.txt gives upper bounds for F, I, ϱ, the rates R (rate) and R₀ (zero) and the derivative D (slope), rounded up. The lower bounds χ (chi) and 0.999 z log q (stay) are rounded down. PASS means that every hypothesis holds at this q. The paper then extends the conclusion to all larger integers q.
* bounds.py uses 34-digit decimal arithmetic with outward rounding. The Green function at larger distances is an upper Riemann sum of positive terms in double precision, enlarged by a relative 10⁻⁹.
* direct.py recomputes the quantities in double precision with separate code for the walks, the spheres and the leaves. Its values are not rounded outwards and serve as a comparison only. Every upper bound in bounds.txt is at least the value in direct.txt, up to the last printed digit.

The files one level up belong to the criterion used in versions 2 and 3.
