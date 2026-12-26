# Six maximal supergravities with compact gauge groups in three to eight dimensions have no de Sitter critical points

**Arhan Canli** (Quantavane). Preprint, 26 December 2026, version 2.0: `paper/main.tex`, `paper/main.pdf`. The proofs are by hand, two programs check the steps. Not peer reviewed.

Version 2.0 adds the contractions [SO(p) × SO(r)] ⋉ N of SO(8) in four dimensions (Section 8 of the paper, and below). The theorem on the six theories is unchanged.

## The question
In a supergravity theory the vacuum energy is the value of the scalar potential V at a critical point. The theories with the largest amount of supersymmetry have a fixed set of scalar fields, 70 in four dimensions. If the gauge group is compact, can the vacuum energy be positive (a de Sitter vacuum) or zero?

**The theorem.** For the six theories of the table, all scalars, and the classical potential:
- every critical point has V < 0;
- at every point of field space there is a direction ν, given explicitly, with ν·∇V > γ V. So |∇V| > γ V wherever V > 0 (canonical fields, Planck mass 1).

| dimension | gauge group | scalars | γ | is γ the best constant? | critical points |
|---|---|---|---|---|---|
| 3 | SO(8) × SO(8) | 128 | 2 | open | V < 0 |
| 4 | SO(8), every dyonic parameter c | 70 | 15/√71 = 1.780 | open; at most √6 = 2.449 for c = 0 | V < 0 |
| 5 | SO(6) | 42 | 38/√498 = 1.702 | open; at most 4/√3 = 2.309 | V < 0 |
| 6 | SO(5) | 25 | 23/√157 = 1.835 | open; at most √5 = 2.236 | none |
| 7 | SO(5) | 14 | 8/√5 = 3.577 | yes | two, V < 0 |
| 8 | SO(3) | 7 | √(38/3) = 3.559 | yes | none |

The decimals are cut off and not rounded. No symmetry of the critical point is assumed. In all six cases γ is at least 2/√(D − 2), where D is the dimension.

**How much of it was known.** For D = 5 to 8, and for D = 4 with c = 0, the absence of de Sitter critical points was known or follows at once from known results. These theories are consistent truncations of supergravity in ten or eleven dimensions on compact spaces, and the no-go theorem for such compactifications applies (Gibbons; Maldacena, Núñez). An argument of Obied, Ooguri, Spodyneiko and Vafa also gives gradient bounds, with the smaller constants 1.603, 1.460, 1.414, 1.341, 1.414 for D = 4 to 8. **For D = 4 with c not equivalent to 0 and for D = 3 this argument is not available:** there is no lift to a locally geometric background (Lee, Strickland-Constable, Waldram), and no generalised Scherk-Schwarz lift (Inverso, Rovere). For these two cases we found only sectors and numerical lists in the literature.

## The proof in short
1. **A formula for V.** Write a point of the scalar manifold G/K as k·exp(−H)·K, with k in K and H in a maximal abelian space. Then V = Σ p_j V_j(H), up to a positive factor. The weights p_j do not depend on H and are never negative. For D = 4 there are 72 terms, and each V_j has the form 2 Σ m_i² − (Σ m_i)² with eight positive numbers m_i, like the known potential on SL(8)/SO(8). This works because the embedding tensor lies, at one point, in a small representation of K.
2. **One direction for all terms.** For H in a Weyl chamber there is a fixed vector Y such that half the derivative of V_j along Y is greater than κ V_j, for every j. This is an elementary inequality for the numbers m_i. So the same holds for V. For D = 4 the vector is (−29; 15, 7, 4, 2, 1, 0, 0) and κ = 30.
3. **Normalisation.** The bound is 2κ/|Y|, which for D = 4 is 60/√1136 = 15/√71.

That V < 0 at critical points for D = 4 needs only the largest root of E7 as a direction, and a proof of a few lines.

## Contractions in four dimensions
The SO(8) theories have contractions, among them ISO(7), electric or dyonic, and CSO(p,0,8−p). They are given by two semidefinite symmetric 8 × 8 matrices θ and ξ with θξ = 0. Their ranks p and r satisfy p + r ≤ 8, and the gauge group is [SO(p) × SO(r)] ⋉ N with N nilpotent.

**How much of the sign was known.** Most of it.
- For p + r < 8 and for p = r = 4 a scaling argument of G. Dall'Agata and G. Inverso ([arXiv:1112.3345](https://arxiv.org/abs/1112.3345)) gives V = 0 at every critical point.
- For p + r = 8 the theories lift to ten or eleven dimensions on spheres or products of two spheres: G. Inverso, H. Samtleben, M. Trigiante ([arXiv:1612.05123](https://arxiv.org/abs/1612.05123)); for ISO(7) A. Guarino, D. L. Jafferis, O. Varela ([arXiv:1504.08009](https://arxiv.org/abs/1504.08009)). The no-go theorem of J. Maldacena and C. Núñez ([arXiv:hep-th/0007018](https://arxiv.org/abs/hep-th/0007018)) then excludes de Sitter points, also for massive type IIA supergravity.

**The theorem.** For the classical potential of all 70 scalars:
- V < 0 at every critical point, except for the ranks (2,0), (0,2), (2,2). There V ≥ 0 everywhere, and the critical points are known Minkowski vacua.
- |∇V| > (15/√71) V = 1.780 V wherever V > 0, and |∇V| ≥ (4/√5) V = 1.788 V if p ≤ 5 and r ≤ 3 or the other way round.
- Critical points with V < 0 exist exactly for the ranks {8,0}, {7,1}, {6,2}, {5,3}.

| ranks (p,r) | gauge group | critical points |
|---|---|---|
| (8,0) | SO(8) | V < 0, many known |
| (7,1) | ISO(7), dyonic | V < 0, many known |
| (6,2) | [SO(6) × SO(2)] ⋉ N | V < 0, several known; the paper gives an explicit form of the one with SO(3) × SO(3) symmetry (arXiv:1302.6057), which is unstable |
| (5,3) | [SO(5) × SO(3)] ⋉ N | V < 0, one given in the paper, SO(3) symmetry; numerically all masses of the 70 scalars are above the Breitenlohner-Freedman bound |
| (4,4) | [SO(4) × SO(4)] ⋉ N | none |
| (2,0), (2,2) | CSO(2,0,6), [SO(2) × SO(2)] ⋉ N | V = 0, known |
| all others with p ≥ r | | none |

If only θ is semidefinite and ξ is any symmetric matrix, the statement on the sign still holds for p = 3, 4, 5 with r ≤ 3 and for p = 6 with r ≤ 2, for example for [SO(5) × SO(2,1)] ⋉ N.

**The idea.** A contraction is a limit in which some of the numbers m_i in the 72 functions go to zero. The formula for V survives with fewer numbers in each function, and so does the direction in which V grows. If only two equal numbers are left, the function is zero. This is why the rank 2 is exceptional.

**Critical points known before.**
- (6,2): A. Borghese, A. Guarino, D. Roest ([arXiv:1302.6057](https://arxiv.org/abs/1302.6057)) have the point with SO(3) × SO(3) symmetry and its masses. D. Berman, T. Fischbacher, G. Inverso, B. Scellier ([arXiv:2201.04173](https://arxiv.org/abs/2201.04173)), D. Berman, T. Fischbacher, G. Inverso ([arXiv:2111.03002](https://arxiv.org/abs/2111.03002)) and N. Bobev, F. F. Gautason, J. van Muiden ([arXiv:2111.11461](https://arxiv.org/abs/2111.11461)) have supersymmetric ones.
- (7,1): A. Guarino, O. Varela ([arXiv:1508.04432](https://arxiv.org/abs/1508.04432)), A. Guarino, J. Tarrío, O. Varela ([arXiv:1907.11681](https://arxiv.org/abs/1907.11681)), N. Bobev, T. Fischbacher, F. F. Gautason, K. Pilch ([arXiv:2011.08542](https://arxiv.org/abs/2011.08542)).
- On SL(8)/SO(8): H. Kodama, M. Nozawa ([arXiv:1210.4238](https://arxiv.org/abs/1210.4238)).
- The Minkowski vacua: arXiv:1112.3345; F. Catino, G. Dall'Agata, G. Inverso, F. Zwirner ([arXiv:1307.4389](https://arxiv.org/abs/1307.4389)).
- (5,3): we did not find a critical point in the literature we looked at, but the search was limited (Section 11 of the paper).

## What was known before about the six theories
- **The theories:** H. Nicolai, H. Samtleben (D = 3, [arXiv:hep-th/0010076](https://arxiv.org/abs/hep-th/0010076), [arXiv:hep-th/0103032](https://arxiv.org/abs/hep-th/0103032)); B. de Wit, H. Nicolai (D = 4, 1982); G. Dall'Agata, G. Inverso, M. Trigiante (D = 4 with the parameter c, [arXiv:1209.0760](https://arxiv.org/abs/1209.0760)); M. Günaydin, L. J. Romans, N. P. Warner (D = 5, 1986); P. M. Cowdall (D = 6, [arXiv:hep-th/9810041](https://arxiv.org/abs/hep-th/9810041)); M. Pernici, K. Pilch, P. van Nieuwenhuizen (D = 7, 1984); A. Salam, E. Sezgin (D = 8, 1985).
- **The potentials:** B. de Wit, H. Samtleben, M. Trigiante ([arXiv:0705.2101](https://arxiv.org/abs/0705.2101)); E. Bergshoeff, M. Nielsen, D. Roest ([arXiv:hep-th/0404100](https://arxiv.org/abs/hep-th/0404100)).
- **The lifts:** B. de Wit, H. Nicolai (1987), H. Nicolai, K. Pilch ([arXiv:1112.6131](https://arxiv.org/abs/1112.6131)) and later work for D = 4, c = 0; A. Baguet, O. Hohm, H. Samtleben ([arXiv:1506.01385](https://arxiv.org/abs/1506.01385)) for D = 5; M. Cvetič, H. Lü, C. N. Pope, A. Sadrzadeh, T. A. Tran ([arXiv:hep-th/0005137](https://arxiv.org/abs/hep-th/0005137)) for D = 6; H. Nastase, D. Vaman, P. van Nieuwenhuizen ([arXiv:hep-th/9911238](https://arxiv.org/abs/hep-th/9911238)) for D = 7; A. Salam, E. Sezgin for D = 8.
- **No lift:** K. Lee, C. Strickland-Constable, D. Waldram ([arXiv:1506.03457](https://arxiv.org/abs/1506.03457)) for D = 4 and c not equivalent to 0 (c = 1, for example, is equivalent to c = 0, see arXiv:1209.0760); G. Inverso, D. Rovere ([arXiv:2410.14520](https://arxiv.org/abs/2410.14520)) for D = 3.
- **No de Sitter from smooth compactifications:** G. W. Gibbons (1985), J. Maldacena, C. Núñez ([arXiv:hep-th/0007018](https://arxiv.org/abs/hep-th/0007018)); see also G. W. Gibbons, C. M. Hull ([arXiv:hep-th/0111072](https://arxiv.org/abs/hep-th/0111072)).
- **Gradient bounds:** G. Obied, H. Ooguri, L. Spodyneiko, C. Vafa ([arXiv:1806.08362](https://arxiv.org/abs/1806.08362)); D. Andriot, L. Horer ([arXiv:2208.14462](https://arxiv.org/abs/2208.14462)).
- **The statement in print, without a proof at that place, for D = 4:** R. Kallosh, A. Linde, S. Prokushkin, M. Shmakova ([arXiv:hep-th/0110089](https://arxiv.org/abs/hep-th/0110089)); W. H. Baron, G. Dall'Agata ([arXiv:1410.8823](https://arxiv.org/abs/1410.8823)). G. Dall'Agata and G. Inverso ([arXiv:1112.3345](https://arxiv.org/abs/1112.3345)) give a heuristic argument for the groups SO(p,q) and say that a conclusive a priori argument is missing.
- **Critical points:** M. Cvetič, G. W. Gibbons, C. N. Pope ([arXiv:hep-th/0401151](https://arxiv.org/abs/hep-th/0401151)); H. Kodama, M. Nozawa ([arXiv:1210.4238](https://arxiv.org/abs/1210.4238)); A. Borghese, A. Guarino, D. Roest ([arXiv:1209.3003](https://arxiv.org/abs/1209.3003), [arXiv:1302.6057](https://arxiv.org/abs/1302.6057)); I. M. Comsa, M. Firsching, T. Fischbacher ([arXiv:1906.00207](https://arxiv.org/abs/1906.00207)); D. Berman, T. Fischbacher, G. Inverso, B. Scellier ([arXiv:2201.04173](https://arxiv.org/abs/2201.04173)); N. Bobev, T. Fischbacher, F. F. Gautason, K. Pilch ([arXiv:2003.03979](https://arxiv.org/abs/2003.03979)) for D = 5; M. Pernici, K. Pilch, P. van Nieuwenhuizen, N. P. Warner (1985), all points for D = 7; T. Fischbacher ([arXiv:hep-th/0201030](https://arxiv.org/abs/hep-th/0201030)) and T. Fischbacher, H. Nicolai, H. Samtleben ([arXiv:hep-th/0207206](https://arxiv.org/abs/hep-th/0207206)) for D = 3. All known points of the six theories are anti-de Sitter.

## What is not shown
- Other gaugings. The groups SO(p,q) are not covered; for SO(4,4) and SO(5,3) in D = 4 and SO(3,3) in D = 5 de Sitter critical points exist. The contractions are covered in four dimensions only, and for semidefinite matrices, apart from the cases above; for [SO(4) × SO(2,2)] ⋉ N there are Minkowski vacua. Gaugings outside SL(8) and other embedding tensors for compact groups are not covered. For D = 9 and SO(2) the statement would be false, because V = 0 occurs.
- Quantum corrections, higher derivatives, string theory in general.
- Time-dependent solutions. A short phase of accelerated expansion is not excluded.
- The best constant for D = 3 to 6 and for the contractions, and how many critical points there are.
- Anything about the dark energy of our universe.
- The search for earlier work has gaps, which are listed in Section 11 of the paper. There is no statement of priority.

## The programs
Python 3 with NumPy, a few seconds for the first program and less than a minute for the second:

    python3 -m pip install numpy
    python3 programs/verify.py [SEED]
    python3 programs/verify_contractions.py [SEED]

**The six theories: `verify.py`.** For D = 4 it builds E7(7) in the 56-dimensional representation and the embedding tensor of SO(8) with the parameter c, and computes V from its definition. It compares V with the known potential on SL(8)/SO(8), with the known masses at the SO(8) point, and with the printed potential of the G2 sector in arXiv:1209.0760. It checks the roots, the 576 weights and both directions in exact integer arithmetic, the formula for V at 72 points, and the theorem at the same points without the formula. For D = 5 to 8 it checks the frames and the directions exactly, and for D = 5 the formula at 20 points. For D = 3 it finds the 135 frames and tests the inequality exactly in 8100 cases. Controls have to fail: the de Sitter points of SO(4,4) and SO(5,3), a weight with the wrong sign, a root that is not the largest one, and a simpler claim that we believed for a while and that is false.

**The contractions: `verify_contractions.py`.** It builds the embedding tensor for θ and ξ and computes V from its definition. It checks the combinatorial steps in exact integer arithmetic, the formula for V at 58 points for all pairs of ranks, the gradient bounds also at points that were not made with the formula, and the critical points with their masses. Controls have to fail, among them a θ of signature (4,1).

Every check prints a line that begins with RESULT and ends with ok or FAIL and a remark; the exit code is 1 if one of them fails. The proofs do not depend on the programs. Only the masses at the (6,2) and (5,3) points and the statement on supersymmetry at the (5,3) point are numerical. A test at some points is no proof.

## How it was made
AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content. Nobody outside the project has checked it.

## License
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
