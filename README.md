# How much does periodic restart save a team of Brownian searchers?

A team of $N$ independent Brownian particles searches for a fixed target on a line. The first hit ends the search. If the entire team has missed the target at the end of a fixed period, all the particles return instantly to their starting point and try again. How long should the team wait before restarting?

**Every finite team has a unique optimal restart period.** With ten searchers, the optimum saves about 0.1504% of the mean first-passage time. With fifty searchers, the fractional saving is only $7.36\times10^{-23}$. The optimal period grows with team size even as the gain falls faster than exponentially.

[Read the manuscript (PDF)](output/pdf/collective_restart.pdf) · [LaTeX source](paper/collective_restart.tex) · [Numerical verification](verify.py)

## Model and results

All particles start at distance $x_0>0$ from the target and diffuse with generator $D\partial_{xx}$. Each restart renews all paths. The clock uses only elapsed time and whether a particle has hit the target. For $N=1,2$ the mean time under free diffusion is infinite, and every finite positive restart period gives a finite mean. For $N>2$ the free mean is finite and the optimal period strictly improves it.

Measure time in units of $t_b=x_0^2/(4D)$. Let $\mu_N$ be the free mean in these units and set $b=N\mu_N/2$. At large $N$ the optimal period in physical units is $t_b[b-2/3-4/(15b)+O(b^{-2})]$. The fraction $G_N$ of the free mean saved at the optimum satisfies

$$
G_N\sim\frac{2}{N}\left(\frac{4}{\pi b}\right)^{N/2}.
$$

| Searchers | Optimal period in units of $t_b$ | Fraction of mean time saved |
|---:|---:|---:|
| 3 | 2.000261 | 0.379267 |
| 10 | 2.803562 | 0.00150373 |
| 20 | 4.172231 | $1.63062\times10^{-7}$ |
| 50 | 7.925720 | $7.35632\times10^{-23}$ |
| 100 | 13.38496 | $1.42224\times10^{-54}$ |

The known asymptotic $\mu_N\sim1/\log N$ gives the leading physical period $x_0^2N/(8D\log N)$. Use the exact free mean in $b$ when approximating the fractional gain to relative accuracy. The exponent $N/2$ amplifies errors in the base.

## Relation to earlier work

Bhat, De Bacco and Redner derived the renewal integral for this model and observed the nearly flat many-searcher curve. General sharp-restart theory supplies the slow-restart criterion and the hazard-rate condition at a stationary point. Lawley derived the leading free-diffusion timescale for the fastest searcher. The manuscript proves uniqueness of the optimum for every finite team and derives both the large-team period and the maximum fractional gain, including its prefactor. [Original model, Section 5](https://arxiv.org/pdf/1605.08812) · [Sharp-restart criteria](https://arxiv.org/abs/2003.14116) · [Extreme first-passage statistics](https://doi.org/10.1103/PhysRevE.101.012413)

## Reproduce the results

From the repository root, using Python 3.12 in a virtual environment, run

~~~sh
python -m pip install -r requirements.txt
python verify.py
~~~

The script compares the original renewal integral, an independent integral for the free mean, and a positive tail integral for the gain. For $N=100$ it also recomputes the gain by directly subtracting the two means at 105 decimal digits of working precision. A successful run ends with `All checks passed.`

The PDF is included. To rebuild it with Tectonic, run

~~~sh
tectonic --outdir output/pdf paper/collective_restart.tex
~~~

This is an AI-assisted working manuscript. The analysis, manuscript and verification code were developed with OpenAI Codex. The analytical and numerical checks are internal. The work has yet to undergo external peer review.

## Citation and automated verification

[![Reproduce paper](https://github.com/R1kieL/collective-brownian-sharp-restart/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/R1kieL/collective-brownian-sharp-restart/actions/workflows/reproduce.yml?query=branch%3Amain)

**Manuscript.** *How much does periodic restart save a team of Brownian searchers?* (2026). AI-assisted working manuscript, v0.2. The manuscript has no author byline. [Versioned PDF](https://github.com/R1kieL/collective-brownian-sharp-restart/blob/v0.2/output/pdf/collective_restart.pdf) · [Manuscript BibTeX](CITATION.bib)

**Code.** GitHub’s **Cite this repository** exports the citation for the v0.2 verification code, credited to R1kieL. The manuscript and figures carry CC BY 4.0 and the Python code carries MIT. [Machine-readable citation](CITATION.cff) · [License](LICENSE)

On pushes to `main` and on pull requests, Actions checks the original renewal integral and the high-precision gain, then compiles the paper from source. It compares the extracted text and every page rendered at 96 dpi with the committed PDF. A successful run provides the rebuilt manuscript, its SHA-256 checksum and the build environment for 30 days. The versioned PDF above remains available independently of these runs.
