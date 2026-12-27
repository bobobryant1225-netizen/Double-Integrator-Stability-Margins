# Worst-case stability margins and ordered switching for lag chains with two prescribed moments

**Author review draft v0.37** · Author details and the AI disclosure await final review. This draft has not undergone external peer review.

[Read the manuscript](Paper2_v037.pdf) · [LaTeX source](Paper2_v037.tex) · [Verification notes](supplement/README.md)

How much actuator lag can destabilize a double integrator when only two moments of the lag distribution are known? The manuscript studies the worst allocation over finite cascades, how the minimizing chain changes with feedback gains, and the error from limiting cascade order.

## Reproduce the numerical checks

With Python 3.10 or newer, run from this directory with assertions enabled.

```sh
python -B supplement/verify.py
```

Compare the output with [the reference transcript](supplement/results.txt). The scripts check the source digest and selected numerical bounds. They do not verify every proof. Typesetting the source separately requires the SIAM LaTeX class siamart251216 and its dependencies.
