# Nontight frames can outperform all tight frames for statistical restricted isometry

**Kenan Jiang** · Preprint

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [In the collection](https://github.com/LabmemJiang/math/tree/main/nontight-statistical-rip)

At certain sampling and dimension ratios, deterministic real nontight frames have success probabilities tending to one, while the supremum over real and complex tight frames tends to zero. Both estimates are exponential. One example has $k/n\to0.387$, $m/n\to0.4927$ and distortion $0.9965$. The paper gives four explicit examples and proves the tight-frame obstruction directly.

See also the [tight-frame threshold](https://github.com/LabmemJiang/math/tree/main/statistical-rip).

## Reproduce the calculations

Use Python 3.9 or later with the standard library. The script checks the four parameter choices, the Gram matrix tests and the interval bounds in the appendix by exact rational arithmetic. Run from the repository root.

```sh
python -B -I verify_separation.py
```

## Build the paper

The source uses the AMS article class and includes the bibliography. With TeX Live, run the command twice from the repository root. Replace `OUTPUT_DIRECTORY` with an existing directory outside the repository.

```sh
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=OUTPUT_DIRECTORY main.tex
```
