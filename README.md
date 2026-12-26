# PC-90019 · A nonlinear Wilson bound and overlap measures on the binary four-torus

[Proof (PDF)](PC90019-B5-RC2.pdf) · [LaTeX](PC90019-B5-RC2.tex) · [Log](log.md) · [Selected trace](trace/README.md)

For the isospin-3/2 overlap kernel at r=M=1 on the two-site-per-axis four-torus, the zero current works on every component with represented defect strictly below e and full gap strictly above h. All 16 spin structures are included. Apply the strongest matching row.

| Floor h | New sufficient e | Explicit e in #6451 | Relative gain |
|---|---:|---:|---:|
| (0,1) | .06346 | .059 | 7.56% |
| [.587,1) | .06688 | .05925 | 12.88% |
| [.71,1) | .07150 | .05925 | 20.68% |
| [.73,1) | .07226 | .05925 | 21.96% |
| [.75,1) | .07300 | .05925 | 23.21% |

A scalar shift of the signed corner polynomial from #6451 replaces 2d by 16d/(8+d) per commutator in the four-unitary Wilson estimate. An anisotropic contraction on SU(2) holonomies transports a fixed-cap seam gap across 185 certified intervals. Neither the sharp threshold nor other lattice periods are resolved.

## Reading by claim

| Claim | Paper | Evidence |
|---|---|---|
| Theorem 1, four finite-dimensional unitaries | §§1–2, 6 | verify.py, shifted polynomial and compare.py, local expansion |
| Lemma 1, five seam gaps | §§2–3, 6 | cap polynomial and [185 rational triples](cover.txt) |
| Theorem 2, all components and spin signs | §§4–5 | path and transfer tests plus the written real-bundle argument |
| Fixed comparisons with earlier estimates | §7 | compare.py, [expected comparisons](compare.txt) |

The earlier fixed caps require 4e ≤ .237. Even the lowest new cutoff gives 4e = .25384. With the same certified seam gap .1549 the old first-row bulk input reaches the transfer equality near .063200401. Section 7 also tests the older holonomy estimate and a uniform isotropic refit. These are controlled comparisons of sufficient tests.

## Reproduce

In an environment with CPython 3.12.16 and SymPy 1.14.0, run **`python3 -I check.py`**. On a fresh system create a virtual environment first.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I check.py
```

The runner verifies SHA256SUMS, parses the historical JSONL without executing it, and compares both outputs against [verify.txt](verify.txt) and [compare.txt](compare.txt). Exact rational tests decide signs. Floating point is used only for display. An exception or mismatch exits nonzero. This is an author-supplied check. There is no official checking program. Build the paper separately by running `pdflatex -halt-on-error PC90019-B5-RC2.tex` twice with a standard TeX Live installation. Check the distributed files before rebuilding, since a local PDF build may change its hash.

## Sources and contribution

[Statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/11) · [Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/767) · [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/1659) · [Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/5323) · [Earlier result](https://github.com/OpenRSI-Foundation/physics-commons/issues/6451) · [Fixed baseline](https://github.com/hyungyu-kim-physics/pc-90019-wilson-overlap-release/tree/31044efa4c9deb4008e47c667c4e01c141e514df)

Hyungyu Kim selected the goal and requested adversarial verification. AI developed the proof, wrote the text and code, and performed the second calculation. No external review is claimed.

Classical comparisons in §1.3 refer to [Hernández, Jansen and Lüscher](https://arxiv.org/abs/hep-lat/9808010), [Neuberger](https://arxiv.org/abs/hep-lat/9911004) and [Adams](https://arxiv.org/abs/hep-lat/9907005).
