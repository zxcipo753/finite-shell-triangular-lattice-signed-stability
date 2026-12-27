# A finite-shell proof of universal optimality, signed perturbation rigidity, and linear defect stability for the triangular lattice

Peiwei Wu and Qian Peng  
December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

Read the [paper](main.pdf) or consult the [LaTeX source](main.tex). The [checker](verify.py) uses only the Python standard library. [Citation metadata](CITATION.cff) includes a preferred citation for the manuscript.

## Results

1. **Universal optimality and periodic equality.** The proof interpolates sixty triangular shells and estimates the variation of the remaining interaction in physical space. It recovers the extended energy comparison for completely monotone functions of squared distance, with disk or square density taken in the corresponding windows. Periodic rigidity requires a nonzero potential and finite reference energy.
2. **Signed perturbations.** In side-one units the unique periodic minimizer at density \(D=2/\sqrt3\) persists for \(G_t+W\) with \(\|W\|_*\le 10^{-80}\gamma(t)\). The radial perturbation can have either sign. The radius depends on the Gaussian scale. The window argument uses positivity and does not establish the signed assertion.
3. **Linear defect stability.** For \(0<\varepsilon\le1\) the fraction of centers failing the full closed six-neighbor test is at most \(3\cdot10^{27}\varepsilon^{-2}\delta_t/c_t\). The rotation may vary by site. At small excess, choosing \(\varepsilon=(\delta_t/c_t)^{1/3}\) bounds both the matching tolerance and the exceptional fraction above by \((\delta_t/c_t)^{1/3}\) and \(3\cdot10^{27}(\delta_t/c_t)^{1/3}\), respectively.

The paper gives an alternative proof of the energy theorem of OpenAI (manuscripts dated [September 23](https://github.com/openai/math/tree/main/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026) and [September 26, 2026](https://github.com/openai/math/tree/main/preprints/An-atomic-certificate-for-triangular-lattice-universal-optimality-September-26-2026)) and the global periodic uniqueness theorem of [Faulhuber and Petersen](https://arxiv.org/abs/2611.06278). It uses [Eriksson's cutoff and six-frame method](https://doi.org/10.5281/zenodo.25637665) and compares the exponents for [Cynamon's closed-neighborhood observable](https://doi.org/10.5281/zenodo.24094654). Section 1 details the scope of these results.

## Reproduction

From this directory, use Python 3.8 or later with assertions enabled and Tectonic installed.

~~~sh
OMP_NUM_THREADS=1 python3 verify.py
tectonic main.tex
~~~

A successful check exits with status zero and prints a final line beginning with **PASS**. The certificate requires no external data or network access. Tectonic may fetch TeX resources on its first run.

| Paper | What the program checks |
| --- | --- |
| Sections 2–3 | It enumerates the shells, encloses the two 120 by 120 systems by rational interval elimination and tests all 240 coefficient bounds through order 900 and the affine tail. |
| Section 3.1 | It tests all 120 value and negative-derivative columns in ordinary powers, then repeats the sign checks using the residual enclosure. Both validations use the same candidate and share the shell list, the enclosure of the Fourier scale and the sign routine. |
| Sections 4–7 | It checks rational bounds for the cutoff, sampling kernel, geometric constants, dyadic summation, dilation estimate, signed loss and defect count. |

The analytic arguments establish the interpolation identities and error propagation, Poisson summation, sampling, the geometric comparison and its multiplicities, equality, and the limits for windows and mixtures. The program does not enumerate competitors or provide a Lean formalization. The paper contains no sharp Fourier certificate or result for renormalized energies or jellium.
