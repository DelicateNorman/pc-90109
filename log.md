# PC-90109 — UTC 2026-12-16

03:22–03:23. No posted solution in the all-state search for #1237.
Read the statement and downloaded the Seron, Pioge, unified,
December entangled-input, Chalmers, Lavi and Schubr sources to
the local literature directory. The relevant inequality is
per(H o S) <= per(H) for correlation S. Scaling PSD H to a contraction
does not affect a strict ratio. POT failure alone (already at order
5) is insufficient: the internal vectors must be a product.
Start with two poles plus q roots, S the conjugate Gram, for
q=3,4,5; check exact coefficients before trying deformations.

03:23–03:24. poles.py reproduces the known q=5 ratio 1237/1152.
The q=3,4 ratios are 13/16 and 14/15, from the permutation and
occupation expansions. Schubr Section 8, Thm 1.9 has the q=4 H.
Numerical permutation-module check separates its blocks: nontrivial
maxima appear to be 9,15,21 on (5,1),(4,2),(3,3), respectively,
against permanent 15. Thus the simple sufficient bound p33<=p51 for
central squared product projection masses merits testing. The related
claim compares two ordinary immanants of S, since both shapes have
dimension 5. Check algebra and literature, especially Pate. No general
exclusion claimed.

03:26–03:41. The central immanant LP was too loose, even though a
numerical product search did not violate the proposed comparison.
Switched to noncentral squares of partial contractions, using a
2|4 split. Corrected a spectral-projector normalization (the zero
Schur-power eigenvalues must vanish, not contribute). A small integer
octahedral seed passed an initial 90-word-module calculation with gap
1/6. Trying all triples of qubit bases: when axes coincide, their
small eigenvalues required block rescaling. Near a common axis use
a separate small-overlap argument; away from it seek a finite cover.

03:42–03:55. Float candidates passed on 52 boxes after inspecting
the compulsory one-point block and the two-colour obstruction.
Packed 6500 denominator-2^21 Gaussian integer witnesses. verify.py
verified Bernstein control matrices including the shift 2^-34.
replay.py checked all 65000 nontrivial Specht blocks by fraction-free
elimination, independently constructing the spatial coefficients.
The five-site family (two bases plus a ray) appears to obey POT itself.
Checked the six exact sign polynomials in five.py, including the
rank restriction for the second compound. Preliminary four-site
grid signs allow a direct check of the needed orthogonal-pair case.

03:55–03:57. Four-site orthogonal-pair charts passed 1228 scalar
Bernstein checks. In symbolic.py independently expanded Gaussian
polynomials (imaginary unit squared is -1), used traces of powers
and Newton identities instead of characteristic interpolation, and
compared all 2063 scalar controls from the two orders. Checked
the near-pole endpoint q=1/32: the normalized lower margin is
1245/32768 times the loss of internal triple symmetry.

03:57–04:05. Recovered each contracted product using components
instead of permutation sums in audit.py. Compared every crossing
count in two and three internal dimensions. Rejected deletion of
each of the 52 boxes, duplication, and four damaged coefficient
tables, including conjugating the octahedral control. Added
explicit transposition-invariance checks and full rank modulo
1000003 in replay.py and repeated that verification; outputs
identical. Audited the parity reductions, analytic small-angle
bound, equality argument and principal-submatrix expansion.
The extension does not require invoking the external order-four
computer proof: four.py checks the cases used here. Read Schubr's
vertex-cover and octahedral results and Li's partial-swap proof.
No unrestricted exclusion or claim about the global minimum.

For discovery, the floating search minimized positive-part residuals
on the triple module with a coefficient penalty. Near coincident
bases, the initially separate small-gap subspace was rescaled and
each cut's coefficients centered. The exploratory scripts are in
the tool history; rounded tables, not solver claims, are the proof
inputs. See README.md for all check commands.
