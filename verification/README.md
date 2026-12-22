# Verification of the finite calculations

These programs accompany *Indices of Frobenius subalgebras in tensor categories* by Sebastian Burciu and Sébastien Palcoux.

Run `python3 verify_all.py` from this directory with Python 3.10 or later. No external packages are required. Keep the files together and leave assertions enabled. The [runner](verify_all.py) executes 14 calculation programs and one certificate checker. The [run log](verification.txt) gives their output.

## What the certificate checks

The [certificate](certificate.json) records all 13 candidate polynomials with coefficients in ascending order and rational isolating intervals for every real root. It also records the incidence data, Gram characteristic polynomials and selected eigenvectors of the two trees in Lemma 4.14. Even vertices are numbered from zero. Each array of neighbors represents a distinct odd vertex, even if two arrays coincide.

Run `python3 check_certificate.py` to check this data without using the enumeration programs. The [checker](check_certificate.py) tests sign changes, orders the largest roots, reconstructs the trees, computes characteristic polynomials from power traces and verifies the eigenvectors. Exhaustiveness requires the arguments of Section 4 and Appendix A together with the enumeration programs below. The certificate covers the finite data only.

## Guide to the programs

| Location in the paper | Files | Computation |
| --- | --- | --- |
| Proposition 4.1 | [check_interval.py](check_interval.py) | Root isolation and order through the closed endpoint |
| Appendix A | [trace_bound.py](trace_bound.py) | Auxiliary polynomial at both endpoints and all nine stationary points |
| Appendix A | [small_primes.py](small_primes.py), [large_primes.py](large_primes.py) | Conductor primes from 11 through 37, coefficient patterns, rational polytope bounds and the two-frequency test |
| Appendix A | [lattice.py](lattice.py) | Trace form in degree 48 and identification of the 221 surviving vectors |
| Sections 3 and 4.2–4.6 | [check_residues.py](check_residues.py), [check_q9.py](check_q9.py) | Rooted graphs and reductions at 7, 13 and 17 |
| Sections 4.7–4.9 | [path_residues.py](path_residues.py), [local_checks.py](local_checks.py) | Initial weights, branches, cycles and residue comparisons |
| Sections 4.10–4.11 | [cubic_graphs.py](cubic_graphs.py) | Exact enumeration of the two rooted trees and checks on eigenvectors and formal codegrees |
| Proposition 4.17 | [check_scope.py](check_scope.py) | Necessary spectral conditions for indices in the cosine sequence from 15 through 23 |
| Sections 9 and 10 | [check_rank_six.py](check_rank_six.py), [check_center.py](check_center.py) | Rank-six fusion ring, character and center computations |
| Propositions 10.5 and 10.6 | [verify_two_counts.py](verify_two_counts.py) | Checks of both counting formulas through the twentieth power |

The proofs of the counting formulas for arbitrary powers are independent of these numerical checks.
