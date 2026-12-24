---
name: zero-sum-potts-epistasis
description: Infer bacterial 20-state zero-sum gauge Potts / Direct Coupling Analysis (DCA) models on multi-subunit protein complexes to test pure 2-body epistatic compatibility stripped of 1-site AT/GC bias.
---

# Zero-Sum Gauge Potts / DCA Epistatic Compatibility Skill

Use this protocol to break the single-site independence assumption of Markov substitution models and test whether an endosymbiont or deeply diverged lineage shares conserved **2-body compensatory residue couplings** with candidate ancestral clades after mathematically removing **all 1-site AT/GC and hydrophobicity marginals**.

## Theoretical Basis
A Potts Hamiltonian assigns sequence $S = (a_1,\dots,a_L)$ statistical energy:
$$E(S) = -\sum_i h_i(a_i) - \sum_{i<j} J_{ij}(a_i, a_j)$$
Projecting each $20\times 20$ amino-acid coupling block into the **zero-sum gauge** (Ekeberg et al. 2013):
$$J_{ij}^{\text{ZS}}(a,b) = J_{ij}(a,b) - \bar{J}_{ij}(a,\cdot) - \bar{J}_{ij}(\cdot,b) + \bar{J}_{ij}(\cdot,\cdot)$$
forces $\sum_a J_{ij}^{\text{ZS}}(a,b) = \sum_b J_{ij}^{\text{ZS}}(a,b) = 0$, pushing all single-site marginal frequencies (including AT/GC drift) into the discarded fields $h_i(a)$.

## Step-by-Step Procedure (`scripts/09_frontier_methods.py`, Frontier 3)

1. **Train Strictly on Outgroup/Ingroup Reference Clades (Withhold Focal Clade):**
   * Partition proteins by physical molecular machine (e.g., Complex I, OXPHOS Complexes II–V, Ribosome SSU+LSU) so inter-subunit and intra-subunit contacts are modeled within coherent complexes.
   * Withhold all focal test sequences (e.g., Mitochondria) during Potts training so couplings reflect purely bacterial structural/evolutionary constraints.
   * Filter to polymorphic columns with `<25%` gaps and `<95%` single-residue conservation (cap at `<= 320` moderate-entropy columns per complex for fast exact CPU covariance inversion), apply `80%` identity sequence reweighting, and regularize with pseudocount $\lambda = 0.5$.

2. **Extract Top APC-Corrected Zero-Sum Pairs:**
   * Invert regularized covariance $C_{ij}(a,b) = f_{ij}(a,b) - f_i(a)f_j(b)$, project $-C_{ij}^{-1}$ over the 20 standard amino acids into $J_{ij}^{\text{ZS}}$, compute Frobenius norms $\|J_{ij}^{\text{ZS}}\|_F$ for $|i-j| \ge 5$, apply Average Product Correction (`APC`, Dunn et al. 2008), and retain the top $1.5 \times L_{\text{kept}}$ positive-APC pairs.

3. **Benchmark Focal Clade Against Random-Pair Nulls:**
   * Compare empirical focal-clade coupling score $\sum_{(i,j)} w_{ij}^{\text{APC}} J_{ij}^{\text{ZS}}(m_i, m_j)$ against 200 random non-coevolving column-pair draws ($Z$-score check; expect $Z \gg +10$ if 3D bacterial fold epistasis is preserved).

4. **Score Chimeric 2-Body Compatibility and Respect Rate-Variance Limits:**
   * Score each candidate sister taxon $b$ via **chimeric coupling compatibility** $\frac{1}{2}[J_{ij}^{\text{ZS}}(m_i, b_j) + J_{ij}^{\text{ZS}}(b_i, m_j)]$ weighted by $w_{ij}^{\text{APC}}$.
   * **Audit Warning:** Do *not* rely on raw excess pair identity $\mathbb{I}[m_i=b_i \land m_j=b_j] - p_{\text{1-site}}^2$ across clades of unequal divergence, because across-site rate variance inflates $\mathbb{E}[p_k^2] - \mathbb{E}[p_k]^2$ at large distances. Also note that $J_{ij}^{\text{ZS}}$ reflects bacterial training-set representation and phylogenetic covariance alongside physical contacts.
