# Odd waves along a floating strip

[15-page note](proof.pdf) · [Source](proof.md) · [Research record](log.md) · [Redacted technical events](trace.jsonl)

At fixed alongshore wavenumber, if an odd guided mode exists, can it disappear as the strip widens? We ask this at positive detuning. See §1 for the exact weak problem and §2 for physical units. §§3–11 give results for review, including a single onset at matching and for sufficiently small positive detuning at each fixed stiffness and Poisson ratio. We have not settled arbitrary positive detuning.

![Numerical comparison bands and signs at four selected widths](width.png)

## Reproduction

Tested with Python 3.12.3. Keep assertions enabled. In an environment of your choice:

```sh
python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
python verify.py
python algebra.py
python audit.py
python compare.py 1/40 1/40000 3/10 488 492 16 1536
```

- `verify.py` needs only the standard library. It checks the signed integral bound and the squared trace ratio in 512 rational cells (§8); printed floats summarize exact comparisons.
- `algebra.py` checks the Lyapunov equation, eight coefficient lists and both rational forms at orders 2, 4, 6 and 8 with SymPy.
- `audit.py` checks finite-width errors, seven invalid parameter sets, eight benchmark decisions and one inconclusive comparison. It also compares 64 ball results with a separate floating-point solver. Only the ball calculation certifies the benchmark decisions.
- `compare.py p eta nu a1 a2 order bits` uses only python-flint and the standard library. Enter integers, decimals or fractions. Require p > 0, 0 < eta < 1, 0 < nu <= 1/2 and 0 < a1 < a2 (scaled **half**-widths). Order 0 uses the elementary local comparison; positive orders are even, as in §§12–13. Use at least 64 bits. The two printed balls enclose the comparison scores separately. ODD means existence; NONE means absence in the odd sector only.

**The last example is a negative control:** expect NONE then ODD and exit 1, not a loss. Only ODD then NONE with CERTIFIED LOSS and exit 0 would certify a counterexample. UNRESOLVED, arithmetic exceptions, nonzero exits and NO LOSS CERTIFICATE cannot establish a loss. If the balls are too wide increase bits. If the model gap straddles one increase order and precision. No termination guarantee at exact equality.

## Optional numerical checks

```sh
OPENBLAS_NUM_THREADS=1 python modal.py
OPENBLAS_NUM_THREADS=1 python box.py
OPENBLAS_NUM_THREADS=1 python figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

These scans, direct water discretizations and graphs are illustrative. The PDF build uses Pandoc and TeX Live with the fonts in layout.tex. See the [log](log.md) for methods and limitations.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions including supervision and computing resources. Original text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
