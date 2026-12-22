# Arithmetic for Discontinuity of the Potts transition and decay of critical connectivities

Yan Ru Pei, 21 December 2026. [Paper and current version](https://peabrane.github.io/files/potts-discontinuity.html)

These two standard-library programs check the induced-path criterion in the paper, using different walk recurrences and different enclosures. Run from this directory on a POSIX system with Python 3.13. No network access or third-party packages are needed. The programs have a 55-second time limit.

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB check.py > reproduced.csv
cmp reproduced.csv rows.csv
python3 -IB enclose.py > reproduced.txt
cmp reproduced.txt decimal.txt
```

The first program prints intentional rejections to standard error. It checks that changing the rounded threshold in either direction, dropping the walk tail in dimension four or omitting a dimension would be detected.

## Reading the files

* Each output has 36 data rows, one per dimension from 4 through 39. The lengths n are 14, 22 and then d squared. U1 through U4 bound the walk Green function at the displacement with that many distinct unit coordinates.
* In rows.csv, H is the entropy bound, g the energy bound, and X an upward rounding of H g / 0.999². The final column is the smallest integer whose logarithm exceeds this rounded X. This is a sufficient condition for one fixed construction. It does not estimate a physical critical number of colors.
* check.py counts walks by inserting one coordinate. It uses integer and rational arithmetic, dyadic range reduction and a series with a remainder bound for logarithms. enclose.py multiplies positive coefficient series with directed decimal rounding at 45 significant digits. In decimal.txt the g column precedes H. Its cost is an independent upper bound. The two computations agree on d, n and q in all rows.
* This table first accompanied version 2. The two programs check the baseline criterion in the appendix. Its thresholds agree with the version 3 theorem in dimensions 6 through 24.
* Version 3 uses additional estimates to reach 638 colors in dimension 4 and 163 colors in dimension 5. In dimension 5 the bound for 163 through 246 is stretched exponential. The table gives exponential decay from 247. Separate arguments cover dimension 3 from 170 colors and all dimensions from 25 for every integer q ≥ 3.

To cite this supplement, give the author, paper title, date and the permanent link to this directory at the Git revision used.
