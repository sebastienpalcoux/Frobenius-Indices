# Indices of Frobenius subalgebras in tensor categories

**Sebastian Burciu and Sébastien Palcoux**

*GPT-6.3 Astra assisted with the research and preparation of this manuscript. Complete human verification is pending.*

[Read the manuscript (PDF)](manuscript/Frobenius_Indices_through_q14.pdf) · [LaTeX source](manuscript/Frobenius_Indices_through_q14.tex) · [Verification guide](verification/README.md) · [Computational certificate](verification/certificate.json)

For a unital inclusion of Frobenius algebras $Y \subseteq X$ in a complex fusion category with $X$ connected, the Frobenius–Perron index $\operatorname{FPdim}(X)/\operatorname{FPdim}(Y)$ is a totally positive cyclotomic integer. The paper compares these indices with those of irreducible finite-depth subfactors and proves agreement through $q_{14}=3+2\cos(\pi/7)$.

## Reproduce the finite computations

With Python 3.10 or later, run the following from the repository root. The scripts use only the standard library. Leave assertions enabled.

```sh
python3 verification/verify_all.py
```

The [verification guide](verification/README.md) matches the calculations to the results in the paper. The [run log](verification/verification.txt) records the output. For a quick independent check of the root intervals and tree data, run `python3 verification/check_certificate.py`.

## Build the paper

The source contains the bibliography and vector diagrams. Run pdfLaTeX three times in the manuscript directory to resolve all cross-references.

```sh
cd manuscript
for pass in 1 2 3; do
    pdflatex -halt-on-error Frobenius_Indices_through_q14.tex
done
```
