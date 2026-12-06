# Exact constant-numerator stabilization thresholds through degree eight for the Belgian chocolate plant

**Ruiqi Wang**

[Read the manuscript (PDF)](manuscript.pdf) · [Edit the LaTeX source](manuscript.tex)

For the plant $(s^2-1)/(s^2-2\delta s+1)$, fix a controller $y/x(s)$ whose numerator is a nonzero real constant and whose denominator is monic of degree $n$. The paper studies the positive parameters $\delta$ for which both $x$ and the closed-loop polynomial $(s^2-2\delta s+1)x+(s^2-1)y$ have all roots in the open left half-plane.

| Denominator degree | Strictly feasible positive parameters |
| --- | --- |
| 4 and 5 | $0<\delta<\cos(\pi/10)$ |
| 6 and 7 | $0<\delta<\sqrt{11/12}$ |
| 8 | $0<\delta<d_8$, with $0.95940993354298<d_8<0.95940993354300$ |

The manuscript gives the defining polynomial for $d_8$, the constructions below each endpoint and the corresponding upper bounds. The accompanying programs reproduce the finite calculations in the proofs.

## Follow-up results, 6 December 2026

Ruiqi Wang · Xi’an Jiaotong-Liverpool University

| Research package | Main result | Start after extracting |
| --- | --- | --- |
| [Ten-pole gain threshold and order pairing](Belgian_Chocolate_Gain_Threshold_Certificates.zip) | At $d=24/25$, the exact symmetric gain-radius supremum at degree ten is about $3.8291943933\times10^{-9}$. The minimum degree jumps from ten to twelve at this threshold. For $0<d<1$, each even order $n\geq4$ and its successor have the same feasible radii. | `README.md` and `evidence/checks.md` |
| [Stable-controller gain margins and controller complexity](Control_Gain_Margin_Complexity_Research.zip) | For a fixed real biproper scalar plant with one simple positive real pole, one simple nonreal conjugate pair of right-half-plane zeros and all other poles and zeros strictly stable, the gap to the limiting symmetric gain radius is $\Theta(\max\{N^{-2},M^{-3}\})$. The budgets are total controller degree $N$ and open-right-half-plane controller zeros $M$, counted with multiplicity. The bounds hold for sufficiently large budgets. | `README.md` and `core/stable_controller_budget.md` |

Both archives include proof notes, explicit controllers, verification scripts, expected output and a SHA-256 manifest. Extract each archive into its own folder, install SymPy 1.14.0, and run `python run_checks.py` in that folder. The scripts reproduce the finite calculations. The asymptotic estimates have analytic proofs in the second archive. These research results have not been independently peer-reviewed.

## Classification and exact order-six results

[Download the research package](Gain_Margin_Classification_and_Exact_Order_Six.zip). For the stated class of real rational plants, the proof record classifies whether bounded-order stable controllers can approach the optimal gain margin. For the benchmark Q(s)=(s²−2s+2)/(s²−1), the package gives a degree-six stable minimum-phase controller and certificates excluding degrees at most five over the complete gain interval [0.72, 1.28]. It includes proof notes, code and replay output. The general proofs have not undergone independent peer review.

## Reproduce the computations

Tested with Python 3.12 and SymPy 1.14.0. From the repository root, run

```sh
python -m pip install -r requirements.txt
python verify.py
```

A successful run ends with `All 7 verification scripts passed.` The checks use assertions. Run Python with optimization disabled, including when executing a single script.

| Script | Calculation |
| --- | --- |
| [verify_seam.py](scripts/verify_seam.py) | Rational interval certificate for the sixth-order controller at $\delta=\cos(\pi/10)$. |
| [verify_construction.py](scripts/verify_construction.py) | Two rational sixth-order controllers checked by polynomial division, Hurwitz determinants and the Routh array. |
| [verify_six_cone.py](scripts/verify_six_cone.py) | Fifteen generator inequalities for the sixth-order upper bound and its two singular generators. |
| [verify_seven.py](scripts/verify_seven.py) | An independent calculation of the seventh-order coefficient obstruction, including 138 polynomial sign checks. |
| [verify_octic_family.py](scripts/verify_octic_family.py) | Eighth-order construction, resultant, algebraic root isolation, initial root ordering, perturbation signs and all 18 Hurwitz determinants for the rational witness at $\delta=0.9594099$. |
| [verify_octic_upper.py](scripts/verify_octic_upper.py) | Coefficient inequalities, the crossing polynomial, the resultant and discriminant signs for the eighth-order upper bound. |
| [verify_identities.py](scripts/verify_identities.py) | Coefficient identities at orders five through seven and the fifth-order asymptotic constant. |

To print the exact controller coefficients and all Hurwitz determinants for the two sixth-order witnesses, run `python scripts/verify_construction.py --full`.

## Build the manuscript

Compile the self-contained LaTeX source twice in a TeX Live installation for resolved cross-references.

```sh
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
```
