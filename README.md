# Radiation of a scalar field from Kerr black holes of any subextremal spin: signs of the rates and an adiabatic theorem

**Arhan Canli** (Quantavane). Preprint, version 1.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
A Kerr black hole radiates energy and angular momentum into a quantum field. Here the field is the simplest one, a free massless scalar field. F_E and F_J are the mean fluxes of energy and angular momentum to infinity at late times, m and J are mass and angular momentum of the hole, α = J/m², Ω is the angular velocity of the horizon. By scaling F_E = e(α)/m² and F_J = j(α)/m. Which statements about these rates can be *proved* for every spin |α| < 1, and what do they say about a hole whose mass and spin follow them?

## What was known
The physical facts were known from numerical work. D. N. Page (1976) found, for fields with spin, that the horizon area of a hole that rotates fast enough grows at first, because heat flows into the hole. C. M. Chambers, W. A. Hiscock and B. E. Taylor (arXiv:gr-qc/9703018, gr-qc/9801044) found for the scalar field that J/m² tends to about 0.555 from both sides if mass and angular momentum follow the rates (1997), and that the area of a nearly extremal hole grows at first for this field too (1998). That rotating holes amplify waves and emit particles goes back to Ya. B. Zel'dovich, A. A. Starobinskii and W. G. Unruh, the thermal radiation to S. W. Hawking.

## Results
- **The late-time state.** For every |α| < 1 all Hadamard states that are regular at null infinity on a first slice tend to Unruh's state. F_E and F_J are absolutely convergent sums over modes, and F_E > 0.
- **Near extremality the horizon area grows.** There are α₂ < 1 and c > 0 with F_E − Ω F_J ≤ −c/m² for α₂ ≤ α < 1. Then the area of the horizon grows and J/m² falls, if mass and angular momentum follow the rates.
- **The equations of the rates.** Every solution of dμ/du = −e(α)/μ², dJ/du = −j(α)/μ with 0 < α(0) < 1 has a limit of α = J/μ² for μ → 0, strictly between 0 and 1, at a zero of 2αe − j. The step at small α uses interval arithmetic from our preprint on slow rotation.
- **One zero lies between 0.55 and 0.56**, with interval arithmetic on a computer: 2αe − j > 3·10⁻⁷ at α = 0.55 and < −2·10⁻⁷ at α = 0.56. A solution that starts with α between these two values stays there.
- **Slowly changing Kerr metrics.** On Kerr metrics whose parameters change slowly, with |α| ≤ ᾱ < 1, for a time in which the mass changes by a factor, the stress tensor of the field follows the one of Unruh's state of the momentary metric. If the total fluxes of energy and angular momentum in the semiclassical Einstein equation agree on both sides, then the parameters must follow the equations of the rates.

## What is not shown
- **These metrics are not approximate solutions of the semiclassical Einstein equation near the hole.** The correction of the metric that would be needed there is not found. Only the two balance laws, for energy and angular momentum, hold up to small errors.
- That there is only one zero of 2αe − j. A solution that starts outside [0.55, 0.56] could in principle have another limit; floating-point numbers show only one, near 0.556.
- The statement on the limit is about the equations of the rates. For a hole they mean something only while the mass is large compared with the Planck mass.
- Only mean values. Fluctuations of mass and spin are not treated.
- Light, neutrinos and gravitational waves. For them Page's numbers say that J/m² falls towards zero.
- Exact solutions, stability, the collapse of a rotating star, the end of the process, the values of the constants.

## How it works
A wave with frequency ω and azimuthal number q takes the heat ω − qΩ out of the hole. For ordinary waves this is positive, for amplified ones, 0 < ω < qΩ, it is negative. Near extremality the temperature goes to zero and the ordinary waves are frozen out, uniformly in the number of modes, while one amplified wave keeps passing the barrier.

For slowly changing metrics waves have to be controlled for a very long time without losing derivatives. We follow the scheme of M. Dafermos, G. Holzegel, I. Rodnianski and M. Taylor (arXiv:2410.03639): finitely many wave packets, each either trapped near one known radius or amplified and cut in two by a barrier. We claim no novelty for this scheme. The low-order part comes from the theorem of M. Dafermos, I. Rodnianski and Y. Shlapentokh-Rothman (arXiv:1402.7034).

## Relation to our other preprints
[quantavane-slow-evaporation-rotating](https://github.com/arhancanli/quantavane-slow-evaporation-rotating): slow rotation, with the correction of the metric at first order in J. [quantavane-slow-evaporation-flat](https://github.com/arhancanli/quantavane-slow-evaporation-flat): no rotation (the paper quotes the numbers of [version 2.0](https://github.com/arhancanli/quantavane-slow-evaporation-flat/tree/v2.0)). [quantavane-kerr-radiation-lower-bound](https://github.com/arhancanli/quantavane-kerr-radiation-lower-bound): any rotation, a Kerr metric that does not change, a lower bound in every state. The proofs here use all three.

The search for earlier work was limited; the last section before the appendix says what was looked at. We make no claim of priority.

## Programs
Python 3.12. All programs contain controls, that is wrong statements that must fail. Only the first one is part of a proof.
- `programs/kerr_interval.py` (python-flint, that is the interval arithmetic of the library Arb by F. Johansson) proves the two signs, as described in Appendix A. One thread, less than three minutes.
- `programs/check_alg.py` (standard library only) checks the identities used in the proofs in exact rational arithmetic. A few seconds.
- `programs/kerr_flux.py` (numpy, scipy) computes the fluxes at eight spins in floating-point arithmetic without error bounds, with another method, and compares them with the table of Taylor, Chambers and Hiscock. About one minute.

```
cd programs
pip install numpy==2.5.4 scipy==1.18.1 python-flint==0.9.0
./run_and_check.sh python3 kerr_interval.py
./run_and_check.sh python3 check_alg.py
./run_and_check.sh python3 kerr_flux.py
```

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
