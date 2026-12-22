# Constants for "Counting cuts of the cubic lattice with spanning trees"

Yan Ru Pei, 22 December 2026. [Paper and current version](https://peabrane.github.io/files/cut-counts.html)

`constants.py` checks the numerical inequalities in the proof of Theorem 1.4 with interval arithmetic and computes the table of growth rates in the introduction. It needs Python 3 with mpmath. The recorded output was produced with Python 3.13.5 and mpmath 1.3.0, in about two seconds.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B constants.py > reproduced.txt
cmp reproduced.txt constants.txt
```

The first lines of `constants.txt` are upper bounds for the spanning-tree entropy h_d and for the rate exp(h_d/(d−1)). They use exact return probabilities of the simple random walk up to 400 steps. Dropping the later terms only increases the bound. The next lines are the rates that follow from the generating function of Balister and Bollobás, for a parameter Y close to the best one. Then come the conditions of the Potts criterion, Proposition 7.1, for d = 3, q = 157 and for d = 4, q = 222. Each line prints an upper bound for the smaller side and a lower bound for the larger side. The program stops at the first comparison that fails.
