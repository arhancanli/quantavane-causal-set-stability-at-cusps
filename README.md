# Volume-kernel causal set d'Alembertians at light-cone cusps: stability in flat space or a continuum limit, not both

**Arhan Canli** (Quantavane). Preprint, version 1.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed, and not checked by anybody outside the project. The proofs are not formalized in a proof assistant.

In causal set theory spacetime is a discrete partial order. Benincasa and Dowker (2010) gave a discrete d'Alembertian with four layers, and Aslanbeigi, Saravani and Sorkin (2014) a family with any number of layers. The mean of such an operator over random sprinklings of density ρ is an integral over the past of a point x, with a kernel that depends only on the volume V of the causal interval. This paper studies the limit of large ρ in four-dimensional curved spacetimes when the past light cone of x has a cusp in the support of the field.

## Results
All statements are about one class of operators: kernels f(ρV) of the interval volume alone, that decay at least like (ρV)^(-5) and have the right limit □ in Minkowski space, in four dimensions. All finite sums of layers with this limit, and the means of their smeared versions, belong to the class.

1. **Theorem 1 (flat space).** Let c₁ be the factor in front of the integral and M(z) = ∫ s^(z-1) f(s) ds. For 1 < z < 3/2 the number c₁M(z) is an integral of -g over spacelike momenta with a positive weight, where g is the symbol of the flat operator. So if the flat operator has no exponentially growing solution e^(γt), in particular if it is stable, all these c₁M(z) are positive. **For finitely many layers the identity is due to A. M. Khedayr** in another form; the structure behind it was stated before by Y. Umemoto, and for special kernels by S. Kaneko.
2. **Theorem 2 (the law at cusps).** At cusps of the light cone the mean is ρ^(3/14) times c₁M(9/7) times an explicit positive integral over the curve of cusps, plus (□ - R/2)φ(x), plus o(1). This holds in every globally hyperbolic spacetime, if all points of the cone in the support of the field are regular or simple cusps. The exponent 3/14 was known (for the action: q5m-ai/causal-sets).
3. **Corollary 3 (the alternative).** Every kernel that is stable in flat space diverges at simple cusps. The limit at cusps is □ - R/2 if and only if M(9/7) = 0, and every kernel with this property has growing solutions in flat space. The simplest one has five layers; that five layers are never stable is a theorem of Umemoto. The divergence survives small changes of the metric and of x. The implication goes in one direction only: an unstable operator need not have the right limit at cusps.
4. **Theorem 4 (no scaling needed).** The kernel need not have the form f(ρV). Take any family of volume kernels without growing solutions, such that each flat symbol agrees with that of □ to leading order at small momenta and the symbols tend to that of □. Then the moment that belongs to 9/7 tends to infinity. With a uniform bound on ∫ v^(3/2) |K'(v)| dv the mean diverges at simple cusps, for fields that vanish near x.
5. **Theorem 5 (a focus at which every kernel fails).** In a spacetime with null dust there is a point at which all these kernels, whatever their layers, converge to the same wrong finite value.
6. **Theorem 6.** For operators smeared over a nonlocality length the statements hold in mean square on a single sprinkling, if the length goes to zero slowly enough.

## The idea
A term v^z in the volume of the shell {V < v} below x contributes ρ^(3/2 - z) M(z). The right limit in flat space forces M to vanish at 1/2, 1 and 3/2. A cusp has z = 9/7, in between. A kernel can also be given a zero at 9/7. But c₁M(9/7) is an integral of -g over Z > 0 with a positive weight, so it can only vanish if g changes its sign there, and a zero of g at Z > 0 is a solution that grows like e^(γt).

## What it does not say
- It does not say that causal set theory is wrong, and it says nothing about its dynamics or about a quantum theory. It concerns the mean of one class of operators, or the mean square for smeared ones, for smooth fields of compact support.
- Operators that use more than the volume V are not covered. An example is the local operator of Boguñá and Krioukov ([arXiv:2506.18745](https://arxiv.org/abs/2506.18745)).
- For regions smaller than the distance to the first caustic nothing changes. At finite density nothing is infinite.
- "Growing solution" refers to exponentials in flat space, for the averaged operator.
- An operator with growing solutions need not have the right limit at cusps. The operator with four layers is not stable and does not have this limit.
- Theorem 5 is about special points of a special spacetime. The points for which it is shown have measure zero. Whether some kernel has the right limit for almost every x in every spacetime is not known to us.
- Nothing is proved here about averages over x in general metrics. If all points of the light cones in the support are regular or simple cusps, see Proposition 1 of the later paper [causal-set-action-at-cusps](https://github.com/arhancanli/quantavane-causal-set-action-at-cusps).
- Nothing is proved here about the action (for causal intervals in general spacetimes see the later paper [causal-set-action-at-cusps](https://github.com/arhancanli/quantavane-causal-set-action-at-cusps)), about dimensions other than four, or about single sprinklings when the nonlocality length is not much larger than the discreteness length.

## Earlier work
- The family of operators, the conditions on the layers, the symbol g and the criterion of stability are due to Aslanbeigi, Saravani and Sorkin ([arXiv:1403.1622](https://arxiv.org/abs/1403.1622)).
- **The identity of Theorem 1.** For finitely many layers it is the Mellin inversion of a formula of A. M. Khedayr ([zenodo.25580591](https://doi.org/10.5281/zenodo.25580591), dated 23 December 2026, published on 24 December, proof of Proposition 1), with the same constant. S. Kaneko had used the same representation for special kernels ([zenodo.23091783](https://doi.org/10.5281/zenodo.23091783), 2 October 2026). Y. Umemoto ([zenodo.24782332](https://doi.org/10.5281/zenodo.24782332), 4 December 2026) states the structure for every polynomial layer function: the kernel in momentum space is a polynomial in the dilation operator, given by the moments of f, applied to one fixed kernel; for the spin-2 kernel of the action Umemoto also uses that a vanishing integral against a power forces a change of sign. What we did not find in these papers, as far as we have read them, is the conclusion that an operator without growing solutions has c₁M(z) > 0 on the whole interval 1 < z < 3/2, part (b) for the d'Alembertians, kernels that are not polynomials times e^(-s) (Umemoto mentions this possibility and does not pursue it), and the use in curved spacetime. At the two ends of the interval the conclusion is Umemoto's necessary condition for stability.
- The limit □ - R/2 is due to Benincasa and Dowker, and to Belenchia, Benincasa and Dowker ([arXiv:1510.04656](https://arxiv.org/abs/1510.04656)), who assume that every point of the cone in the support lies on one null geodesic. Belenchia ([arXiv:1510.04665](https://arxiv.org/abs/1510.04665)) proved it near x for the whole family and conjectures that it extends to fields with larger support. Theorems 2 and 5 show that the hypothesis on null geodesics cannot be dropped for any operator of the family.
- For the **action** the exponent 3/14 was found before us, for one curved spacetime and four layers: public repository [q5m-ai/causal-sets](https://github.com/q5m-ai/causal-sets), [pull request 164](https://github.com/q5m-ai/causal-sets/pull/164), 13 October 2026. [Pull request 184](https://github.com/q5m-ai/causal-sets/pull/184) there notes that a logarithm v^b ln v gives a finite term although v^b is killed. This is the mechanism behind Theorem 5.
- Y. Umemoto proved that no operator with five layers is stable and that the symbol must not have opposite signs at the two ends of the half line ([zenodo.24748879](https://doi.org/10.5281/zenodo.24748879), 2 December 2026). Stable operators with six layers were found by S. Kaneko ([zenodo.23091783](https://doi.org/10.5281/zenodo.23091783)) and proved by A. M. Khedayr ([zenodo.24459340](https://doi.org/10.5281/zenodo.24459340)) and Umemoto.
- That one more condition on the layers can remove a divergent term is not a new idea: according to its abstract, a preprint of N. Ma ([zenodo.25144326](https://doi.org/10.5281/zenodo.25144326), 13 December 2026) removes in this way a logarithm in the mean action of flat causal diamonds in dimension four.
- For four layers and one lens the law at cusps is in our paper [causal-set-caustics](https://github.com/arhancanli/quantavane-causal-set-caustics); a remark there extends it to finitely many layers. The case without conjugate points is in [causal-set-continuum-limit](https://github.com/arhancanli/quantavane-causal-set-continuum-limit).

Section 10 of the paper lists what was searched, what was read and what was not. The search is not complete, and we make no claim of priority. If you know other earlier work, please open an issue and it will be credited.

## Versions
- **1.1** (24 December 2026): pointers to [causal-set-action-at-cusps](https://github.com/arhancanli/quantavane-causal-set-action-at-cusps). The theorems, the proofs and the programs are unchanged.
- **1.0** (24 December 2026): first version.

## What a reader should check
The proof of Theorem 1 is one page and can be checked alone. The long part is Theorem 2: Lemma 10 (the volume near a cusp, two terms) and Lemma 11 (uniform behaviour at the edge). In Theorem 5 the number α\* (Lemma 14) is an elementary but long calculation. The positive constant J in Theorem 2 comes from causal-set-caustics; its sign is computer-assisted (interval arithmetic). The proofs also use Theorem 3 and Lemmas 1, 4 and 8 of causal-set-continuum-limit.

## Programs
Python 3.12: `pip install numpy==2.5.4 python-flint==0.9.0`. Each program ends with a line that begins with `RESULT` and returns the exit code 1 if a check fails. No theorem depends on them. The sign of J depends on `certJ.py` in causal-set-caustics.

| Program | What it does | Control, must give the opposite answer |
|---|---|---|
| `exact.py` | conditions for four, five and six layers, the numbers of Lemma 14, the exponents, in rational arithmetic | `exact.py wrong`: two changed coefficients |
| `symbol.py` | both sides of the identity of Theorem 1 for five kernels, the sign of g, two symbols in closed form, floating point | `symbol.py wrong`: a kernel that is not normalised |
| `sumrule.py` | the identity of Theorem 1 for five kernels in high precision, tolerance 1e-14; the zero of the five-layer symbol. Quadrature errors are estimated, not enclosed | inside: a kernel with one wrong coefficient |
| `focus.py` | the constant of Theorem 5 in a model of the volume, not in the spacetime itself, for four and for five layers, floating point: 0.01743 and 0.01737 for the expected 0.01743; `focus.py 4`: the constants at a cusp, 0.03185 and -0.0001 for the expected 0.03185 and 0. The error estimates are too small for five layers, see the note in the program | `focus.py wrong`: one changed coefficient, the two kernels then disagree |

`run_and_check.sh` runs a program and requires the expected RESULT line in its output. The workflow `Checks` runs everything, the workflow `Paper` compiles the text.

## Use of AI
Artificial intelligence was used for assistance: in finding and writing the proofs, in the programs, in the literature search, in the internal checks and in the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
