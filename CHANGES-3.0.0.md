# Changes in version 3.0.0

**Passive quantum memory with periodic Pauli checks**  
*Bounded lifetime under scalar noise in two dimensions and a decidability boundary in four*

Theorems A–E remain in place. Theorem 12 bounds the lifetime of every planar preparation under the scalar bath. Theorems F and G separate two decision problems. Theorem H quantifies the cost of prolonging storage in three dimensions. The statement register gives the text and location of 59 numbered statements and records nine further deductions and finite calculations.

## Results and scope

- **Theorem 12 and Corollary 1.1, page 6.** The bound holds at a fixed positive temperature and a fixed Bell margin above one half. It includes joint writing and reading across polynomially many independent layers with uniform bounds and a common pool. Embedding chains as rows gives the one-dimensional result. The archive number is explained where the theorem is stated.
- **Theorem F, page 7.** In dimension four, joint satisfaction on every large torus permits a computable period test at sufficiently low temperature. Success requires a write and a single reader for the whole interval. The decision rule covers unrestricted writes and thermal writes on 2-primary sites. Proposition 13.3 extends the thermal decision rule to other finite abelian site types for rational thresholds strictly between one half and three quarters. Off the promise, the computation still tests the index and can give the wrong storage answer. Jointly satisfiable lists in d ≥ 5 are not covered by these theorems.
- **Theorem G, page 7.** Allowing frustration gives undecidability in each dimension from four up, for either size test and either write class, at low temperature or at any prescribed positive rational inverse temperature. Co-halting completeness is restricted to recognizable families with a single varying displacement. Corollary 17.6 compares two lists on the same qubits with the same label span in four dimensions.
- **Theorem H, page 77.** Bounded excess free energy gives constant lifetime on cubic three-tori under the scalar bath. For arbitrary writes the upper bound is of order L² divided by log L. The theorem also specifies the improvements for locally invariant writes and for pools without planar components. Whether the optimal lifetime can diverge remains open.

## Proof revisions

| Pages | Changes |
|---|---|
| 9–13 | Lemma 1.2 states the centered Gibbs Poincaré inequality, its reversible GNS gap case and the entropy-decay convention. The applications identify the dynamics and the write class. The introduction refers to the twirl (8) for the index. |
| 25–33 | Section 7.4 derives and labels the right multiplication estimate (45) by deleting incident terms. Lemmas 16.5 and 17.3 use this bound for commutator costs. |
| 34–42 | Section 9 specifies the record cutoff and the cost of repetition. Lemmas 10.3–10.5 bound the cost of restoring seams, pull the observed region back through the common part of the cut, then charge recent updates to a single sequence of entropy decreases. |
| 43–52 | Section 11 separates forced collars from low-cost translations and specifies the simultaneous loop averages. Lemma 12.2 constructs local potentials, matches seams and descends to physical labels. Lemma 12.3 requires the test to annihilate the quotient subgroup as well as detect small cycles. The two-output argument completes Theorem 12. |
| 52–57 | Theorem 13.2 specifies the transport graph and successful encoder. Proposition 13.3 defines the optimal thermal overlap and identifies the centrality used in the upper bound. Section 14 gives the terminating module computation, the divisor classes and the quantifiers needed for both size tests. |
| 57–64 | Sections 15–16 specify the conversion to positive penalties, matched pictures, the finite controller and the classical winding test. Lemma 16.5 localizes the changes in the decoder and bounds the microscopic cost. |
| 65–69 | Lemmas 17.1–17.5 give the pinned expansion, the cut and recoloring of boundary clusters, the weighted projection equations for private pairs, a covering estimate for islands in the written state and conditional pinching. The conclusion assembles Theorems 15.1 and G. |
| 70–76 | Theorem 18.1 concerns classifiers halting on every input list. Simulation suffices on the two terminating types. The proof treats the exact family and both perturbation estimates separately. Lemma 18.2 and Corollary 18.3 detail parity sampling and conditioning. Theorem 18.4 gives the connected expansion, local intertwining and temperature adjustment under the cited Rational bank lemma. |
| 76–89 | Lemma 19.2 sums the two-scale costs before telescoping. Lemma 19.5 proves the connectivity and translate estimates for sparse representatives. Lemma 19.8 integrates the period conditions and clears denominators before reduction. Lemma 19.9 constructs balanced windings by dual circulation and rounds the paths with the required displacements. The proof of H combines these bounds. |

## Notation and presentation

The abstract and its plain-text copy give the temperature, the scalar bath, the planar classical example and the four-dimensional promise. Table 1 distinguishes the scalar bath from complete contact (6) and identifies the symbols for results and bounds. Figure 1 names the offset scales in its caption. The reference system, ring and reward have distinct roles, and the power improvement in H uses the same exponent as the proof.

The index throughout is the matrix size in (8). For the four-dimensional face code Appendix A gives log₂|𝓑/𝓑₀| = 12 and log₂ r_L = 6. Corollary 17.6 points to this calculation. The method section explains the assistance described on the title page.

## Citations

| Page | Change and source |
|---|---|
| 1, 3 | The abstract and its plain-text copy specify low temperature for the Ising example. Stengele, Caha, Capel and Warzel [50] recall an earlier conjecture in [Section 1, p. 2](https://arxiv.org/pdf/2609.39959v1#page=2). The introduction separates its local topological order assumption from the hypotheses here. |
| 9 | The proof of Lemma 1.2 cites Kastoryano and Temme [34], [Theorem 22, (105)](https://arxiv.org/pdf/1207.3261v2#page=22), for the entropy-to-trace-norm estimate. |
| 9 | Hayakawa et al. [32], [Theorem 2(i)–(ii), pp. 10–11](https://arxiv.org/pdf/2609.39802v1#page=10), give a gap uniform in graph size for every fixed nontrivial finite group at 0 ≤ βJ < log(5/3), with uniformity through βJ = log 3 for S₃. The graphs are finite, simple, three-regular and of girth at least six. |
| 9 | The CSS comparison specifies the two-dimensional toric model. In [51], [Corollary 1.7 and the following paragraph](https://arxiv.org/pdf/2510.03090v2#page=11) give the star-sector estimate and its three-dimensional toric application. [Section 6.3, pp. 39–40](https://arxiv.org/pdf/2510.03090v2#page=39) gives the proof. |
| 9 | In Yin, Li, Placke and Khemani [60], [Supplement, Theorem 1, (1.5)–(1.7)](https://arxiv.org/pdf/2611.29689v1#page=11) gives O(N) single-site heat-bath mixing when every nonempty identity relation has length at least (log N)^d (log log N)^(d+1). [Supplement, Theorem 11, (6.1)–(6.4)](https://arxiv.org/pdf/2611.29689v1#page=21) gives O(log N) mixing for bounded-diameter heat-bath blocks under the induced-relation condition. The citations now sit next to the respective claims. |
| 10 | The Bravyi–Haah lifetime bound [8] is [equation (7), p. 9](https://arxiv.org/pdf/1112.3252v1#page=9). The comparison with Xu and Xu describes partial self-correction as compatible with rapid asymptotic mixing at fixed temperature. |
| 14, 17–19 | Haah [30] introduces the module description in [Section 1](https://arxiv.org/pdf/1204.1063v4#page=5) and uses it in Sections 4 and 8. The fractal construction is in [Section 5](https://arxiv.org/pdf/1204.1063v4#page=23). The two subgroup counts in Section 3.4 now refer to quotient orders. |
| 46 | Lemma 11.4 credits [Liggett, Schonmann and Stacey](https://doi.org/10.1214/aop/1024404279) [39] for domination by product measures. Its proof gives the stated constants. |
| 62, 64 | Corollary 16.2 cites Gheissari and Sinclair [27], [Claim 3.4 and Lemma 3.5](https://arxiv.org/pdf/2106.11296v4#page=11) for the magnetization hitting-time estimate. The proof gives the winding readout for the scalar bath. Lemma 16.5 now identifies each normalized jump operator in the second use of (45). |
| 89 | The Bravyi–Terhal barrier is an upper bound. The discussion distinguishes the gate restrictions for stabilizer Hamiltonians and topological subsystem codes in Pastawski and Yoshida [46], [Theorem 5 and Corollary 4](https://arxiv.org/pdf/1408.1720v1#page=10). |
