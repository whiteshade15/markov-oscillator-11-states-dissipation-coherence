# An 11-state Markov oscillator below the dissipation–coherence bound

Cyrus White (whiteshade15), 28 December 2026. Found and checked with the help of an AI assistant (Claude). Not peer reviewed.

## Setting

A continuous-time Markov chain on n states has jump rates k_ij ≥ 0 (i ≠ j), with k_ij > 0 exactly when k_ji > 0, and is irreducible. Let π be its stationary law and

    σ = Σ_{i≠j} π_i k_ij ln( π_i k_ij / (π_j k_ji) )

its dissipation. Assume that, among the non-zero eigenvalues of the generator, the largest real part is attained only by one simple non-real pair −γ ± iω, with ω ≥ γ > 0. Put R = σγ/ω².

Oberreiter, Seifert and Barato conjectured R ≥ 1 (Phys. Rev. E 106, 014106, 2022; not read here, quoted from the two sources below). The conjecture is known to be false:

- S. K. Jason, Zenodo doi:10.5281/zenodo.21461547 (read): a 12-state, 13-link example with R = 0.90117…; the best 11-state system reported there has R = 1.0214 and is called a near miss.
- N. Shiraishi, arXiv:2609.34352v1 (read): a family with 3L states, L large.

The question taken from the problem list Left to Solve (chemistry, "dissipation-coherence-eleven-states") is whether 11 states are enough.

## Result

The system in `witness11.json` has 11 states and 12 two-way links, with integer rates. Each entry `[i, j, a, b]` means: rate a from state i to state j, rate b from j to i. It satisfies all the conditions above and

    R = 0.99627785440937… < 1,
    γ = 405812.8037…,  ω = 406015.9184…,  ω/γ = 1.0005005…,
    σ = 404707.1279…,
    the next eigenvalue has real part 707.95 below −γ.

So 11 states are enough.

## Check

    pip install python-flint
    python3 verify.py witness11.json

Expected last line: `OK: R < 1 certified`. The program solves the stationary law over the rationals, computes the exact characteristic polynomial, isolates all its roots in certified complex balls (Arb) and encloses σ and R.

A second, independent checker written by a separate reviewer is in `relecture/` (`check.py`; exact fractions, Sturm sequences and the argument principle, no flint). It gives the same values, with 1 − R ≥ 0.0037 and ω − γ ≥ 203.1.

## How it was found

Start from Jason's 12-state example. Remove a state of degree 2 (replace it by the equivalent link), insert a state on another link, and optimise all rates numerically under the constraints. Two rounds of this move. The support is again a "theta" graph: two states of degree 3 joined by three paths. Searches from random starting points failed.

## Limits

- The margins are thin. R is 0.37 % below 1, ω exceeds γ by 0.05 %, and the competing eigenvalue is 0.17 % of γ away. Adding 6 to the single rate 4→3 (192143) destroys the example; changing every rate by ±1 does not.
- The direction convention matters: with a and b swapped, R = 3.01.
- Novelty is not established. Searches on Zenodo, OpenAlex and arXiv found no earlier example with at most 11 states, but two sources could not be read: a blog post cited by Shiraishi as an earlier numerical candidate, and Sci. Rep. doi:10.1038/s41598-026-84159-x.
- Nothing is claimed for 10 states or fewer, and no claim of minimality is made.
- The official checker of the problem list does not exist yet, so this answer has not been accepted there.
