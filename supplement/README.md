# Reproducing the numerical bounds

Keep this directory immediately below the directory containing Paper2_v037.tex. From that parent directory run

    python -B supplement/verify.py

Python 3.10 or later, standard library only. Keep assertions enabled. The runner checks a SHA-256 digest of the manuscript text with line endings normalized. A change to the text requires reviewing the affected checks before updating the digest. No TeX installation is required to verify the arithmetic. The expected transcript is results.txt. Decimal output is for display. Comparisons use exact fractions or outward rational bounds.

| File | Link to the paper | Scope |
|---|---|---|
| example.py | Sections 1 and 10.1 | Routh columns over quadratic extensions, including the default at order three. Also checks sample cutoffs and the three straight lines. |
| bounds.py | Sections 6 to 9 | Selected coefficient, derivative, moment and step estimates. Compares the eighth-order product at the inadmissible uniform point and the admissible boundary. |
| tables.py | Sections 9.3 and 9.4 | Reads the exclusion and cost tables. Checks 22 root brackets, nine intervals, nine comparison rows and the detailed six-stage calculation. |
| budget.py | Sections 2 and 10.2 | Three-stage witness, 45 terminal enclosures, uniqueness on the common list, the three minimal caps and the printed percent intervals. The integers displayed for terminal values and excess ratios are scaled by 10^10 before rounding. |

The scripts rely on the mathematical reductions and interval monotonicity arguments in the text. Some input bounds are constants in the code. These checks neither parse the proofs nor certify theorems by sampling. Source tables are identified by their column structure. Run verify.py in the supplied layout before editing the source.
