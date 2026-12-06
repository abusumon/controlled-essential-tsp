# Correlation length of TSP move landscapes: literature check (5 Dec 2026)

Question: the reports state random-walk correlation length / n of about 0.25 (swap), 0.33 (insertion) and 0.50 (2-opt).
Which values are supported by a source, exactly where, and which are not?

Sources were read in full text (PDF) unless marked otherwise. Page numbers are the printed page numbers. Nothing below is filled
in from memory; items that could not be read are marked as such.

## Summary

| Move (our name) | Literature name | Our measured median l/n (Euclidean / Manhattan) | Value in the literature | Status |
|:--|:--|:--|:--|:--|
| swap | transposition, node exchange, 2-exchange | 0.246 / 0.245 | r(1) = 1 - 4/n exactly, so l = -1/ln(1-4/n) ~ n/4 | **Supported, exact** for every symmetric instance (elementary landscape). Sources 1, 2, 3. |
| 2-opt | inversion, reversal, 2-opt | 0.484 / 0.483 | r(1) = 1 - 2/(n-1) (all reversals) or 1 - 2(n-1)/(n(n-3)) (2-opt without adjacent edges), so l ~ n/2 | **Supported, exact** for every symmetric instance. Sources 1, 2, 3. |
| insertion | node re-insertion, shift | 0.329 / 0.326 | l/n = 1/3 | **Only weakly supported.** Stated by Merz & Freisleben (2001) from a rule of thumb (number of changed edges), not derived; not in Stadler's table of elementary landscapes; not in Whitley et al.'s list of elementary TSP landscapes. No exact derivation found. |
| or-opt | or-opt | 0.327 / 0.324 | none | **No source found.** |

Our measured values agree with the exact theory per instance: the ratio measured / theoretical correlation length has median 0.999
(swap) and 0.992 (2-opt) on the 30 Euclidean instances, 0.995 and 0.985 on Manhattan, and lies between 0.93 and 1.08 on every
symmetric instance (`results/extensions/correlation_length_vs_theory.csv`; theory: swap r(1) = 1 - 4/n, 2-opt r(1) =
1 - 2(n-1)/(n(n-3)), which matches our 2-opt neighbourhood that excludes adjacent edges). On the ATSP instances swap still matches
(median ratio 1.007) but 2-opt does not (median 0.34, range 0.011 to 1.01), as source 1 predicts (see "Asymmetric TSP" below).

Recommendation for the paper: cite swap and 2-opt as exact results (Stadler, 1995/1996; Grover, 1992; Whitley et al., 2008). For
insertion, write that the measured value is close to n/3, the value Merz and Freisleben (2001) give from the number of changed edges,
and do not call it a theoretical result. The earlier drafts cite "Stadler & Schnabl (1992)" for n/4 and n/2; that attribution is
second-hand (via Merz & Freisleben) and the 1992 paper itself was not read (see source 5). Source 1 is the safer citation.

## Sources and exact locations

**1. P. F. Stadler, "Towards a Theory of Landscapes", Santa Fe Institute Working Paper 1995-03-030** (read in full).
Published version (as cited in source 2, ref. [102]): in *Complex Systems and Binary Networks*, edited by R. López-Peña,
R. Capovilla, R. García-Pelayo, H. Waelbroeck and F. Zertuche (Springer-Verlag, Berlin, New York, 1995). Page range of the published
version not verified.
- p. 2, sect. 2.1, Figure 1: defines the two TSP move types, transpositions (i,k)pi (exchange of two cities, our swap) and inversions
  [i,k]pi (reversal, "2opt move").
- p. 41, sect. 4.1.4: defines the correlation length as l = -1/ln r(1).
- p. 43, Table 2 ("Elementary Landscapes"): symmetric TSP, move set Transposition: K = 4/n, 1 - lambda ~ 4/n; move set Inversions:
  K = 2/(n-1), 1 - lambda ~ 2/n. The note under the table says the K values for TSP "are taken from [57]" (= Grover 1992, source 4).
  With r(1) = 1 - K (Lemma, p. 43): l = -1/ln(1 - 4/n) ~ n/4 and l = -1/ln(1 - 2/(n-1)) ~ (n-1)/2.
- p. 48, sect. 4.4.1, Theorem 13: the symmetric part f^sigma and the antisymmetric part f^alpha of any TSP are elementary landscapes on
  the Cayley graphs with transpositions and with inversions as generators; transpositions: Delta f^sigma + 2(n-1)(f^sigma - fbar) = 0;
  inversions: Delta f^sigma + n(f^sigma - fbar) = 0. Proof referred to Stadler & Happel (submitted, ref. [126]).
- p. 49: "the nearest neighbor correlations of the symmetric and antisymmetric components of a TSP with transpositions are
  r(1) = 1 - 4/n and r(1) = 1 - 4/(n-1), respectively"; with inversions "a symmetric mode with nearest neighbor correlation
  r(1) = 1 - 2/(n-1) and an antisymmetric contribution with a vanishingly small contribution r(1) = -2/(n-1) ~ 0". Also: canonical
  (adjacent) transpositions "do not lead to an elementary landscape".
- p. 42: the correlation length scales linearly with n in almost all model landscapes; "The only notable exception occurs for
  asymetric TSPs with inversions [127]" (= Stadler & Schnabl 1992).
- p. 47: "For the TSP with transpositions we have xi = 1/4".
- No value for insertion / shift / node re-insertion appears in Table 2 or sect. 4.4.1.

**2. P. Merz and B. Freisleben, "Memetic Algorithms for the Traveling Salesman Problem", *Complex Systems* 13 (2001) 297–345**
(read in full; year and pages as printed on p. 297).
- p. 312, Eq. (3): l = -1/ln(|r(1)|).
- p. 314, sect. 3.2.2: "In [104] Stadler and Schnabl performed a landscape analysis of random TSP landscapes considering different
  neighborhoods: the 2-opt and the node exchange neighborhood." For the symmetric TSP both are AR(1); Eq. (7): r(s) ~ exp(-s/l) =
  exp(-b/n * s), "with n denoting the number of nodes/cities ... and b denoting the number of edges exchanged between neighboring
  solutions. Thus, for the 2-opt landscape, the normalized correlation length xi = l/n is 1/2, for the node re-insertion landscape xi
  is 1/3, and for the node exchange landscape xi is 1/4."
  Note: the insertion value follows from Eq. (7) with b = 3; the same paragraph says Stadler and Schnabl studied only 2-opt and node
  exchange, so the 1/3 is Merz and Freisleben's application of the rule, not a cited derivation.
- pp. 314–315, Eq. (8): for an asymmetric TSP, reversals "yield a random walk correlation function of the form
  r(s) ~ 1/2 delta_{0,s} + 1/2 exp(-4s/n)" (attributed to [104]).
- Ref. [104] (p. 344): P. F. Stadler and W. Schnabl, "The Landscape of the Travelling Salesman Problem," *Physics Letters A*, 161
  (1992) 337–344.
- Ref. [1] (p. 336), cited on p. 312 for the autocorrelation coefficient: E. Angel and V. Zissimopoulos, "Autocorrelation
  Coefficient for the Graph Bipartitioning Problem," *Theoretical Computer Science* 191 (1998) 229–243 (a graph-partitioning paper,
  not a TSP source).

**3. L. D. Whitley, A. M. Sutton and A. E. Howe, "Understanding Elementary Landscapes", GECCO'08, July 12–16, 2008, Atlanta, Georgia,
ACM** (read in full; start page 585 per the ACM file name p585.pdf, end page not verified).
- sect. 2.2: list of elementary landscapes: "The symmetric Traveling Salesman Problem under 2-exchange [9], 2-opt and 3-exchange, [5]."
  ([9] = Grover; [5] = Codenotti and Margara, not read.) Insertion/shift is not in the list.
- sect. 2.2, derivation for 2-opt: E[f(y)] = f(x) + (k/d)(fbar - f(x)) with k = n - 1 and d = n(n-3)/2, i.e. r(1) = 1 - k/d
  = 1 - 2(n-1)/(n(n-3)) ~ 1 - 2/n.

**4. L. K. Grover, "Local search and the local structure of NP-complete problems", *Operations Research Letters* 12 (1992) 235–243**
(NOT read; bibliographic data from source 1, ref. [57], and from search-engine abstracts). Source of the K values in source 1,
Table 2; shows that the TSP satisfies a difference ("wave") equation for certain neighbourhoods.

**5. P. F. Stadler and W. Schnabl, "The landscape of the traveling salesman problem", *Physics Letters A* 161 (1992) 337–344**
(NOT read; abstract only). Abstract: the landscapes are AR(1) for symmetric TSPs; for asymmetric problems a random contribution can be
superimposed on AR(1) behaviour. Exact values are quoted second-hand in sources 1 and 2.

**Not used / not accessible**
- E. Angel and V. Zissimopoulos, "On the classification of NP-complete problems in terms of their correlation coefficient", *Discrete
  Applied Mathematics* 99 (2000) 261–277: existence confirmed by search only; full text not read, so no value is taken from it.
- A Springer chapter "Quasi-elementary Landscapes and Superpositions of Elementary Landscapes" (DOI 10.1007/978-3-642-34413-8_20)
  reportedly treats the shift operator as quasi-elementary; the page redirected to a login, so nothing is taken from it. This is the
  most likely place for an exact insertion/shift result and is worth checking through a library.

## Asymmetric TSP and our effective asymmetry (our reasoning, not from the sources)

Source 1 (p. 48) splits any distance matrix W into a symmetric part and an antisymmetric part W^alpha and shows (p. 49) that under
inversions the antisymmetric part is essentially uncorrelated (r(1) ~ 0), while under transpositions both parts are smooth. This
explains why our ATSP 2-opt correlation length collapses while swap does not. It also connects to our effective asymmetry: the
potential part h_i - h_j of W^alpha contributes nothing to any tour length, so only the remainder (our alpha_eff) can add the
uncorrelated mode. Instances with small alpha_eff (p43) should therefore keep a 2-opt correlation length close to the symmetric value.
This link is our inference, not a statement in the sources. Our own data support it
(`correlation_length_vs_theory.csv` with `atsp_asymmetry.csv`, 19 ATSP instances): the ratio of measured to symmetric-theory 2-opt
correlation length is 0.995 on p43 (alpha_raw 0.86, alpha_eff 0.002), 0.79 to 1.01 on the four instances with alpha_eff < 0.04, and
0.011 to 0.016 on the four rbg instances (alpha_eff 0.24 to 0.26). Spearman correlation of this ratio with alpha_eff: rho = -0.68
(p = 0.0014); with alpha_raw: rho = -0.48 (p = 0.039).
