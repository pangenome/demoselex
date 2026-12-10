# CLUES / CLUES2 against our data: what it needs, what we have, and what breaks

Status: research note, no results yet. Sources: Stern, Wilton & Nielsen (PLoS Genetics 2019);
Vaughn & Nielsen (MBE 2024, "CLUES2"); repos `standard-aaron/clues`, `avaughn271/clues2`.

## 1. What CLUES actually estimates

An approximate **full likelihood** for the selection coefficient *s*, integrating over two
latent layers: the unobserved allele-frequency trajectory *X* (Wright-Fisher dynamics over
discretised frequencies) and the unobserved genealogy *T*. It works backwards from today's
frequency: for each candidate *s*, which past frequency paths are consistent, and how well
does each path explain the observed data. The genealogy matters because it supplies the
**drift variance** — the coalescence rate through time, i.e. *N*_e(t). So it reads the
coalescent not as a signal of its own but as the variance of the process being fitted.

CLUES2 (2024) adds: (a) ancient genotypes and ancient haplotypes as emissions, and (b) ARGs
inferred **on ancient data** as the tree layer. That second point matters for our architecture
(see section 5).

## 2. The input contract, precisely

Step 1 produces **posterior samples of pairwise coalescence times at the SNP**, split into
*derived* and *ancestral* lineages. Notable simplification: **the tree topology is not needed**,
because lineages are exchangeable within each class. A `--times` file is 2 lines per importance
sample: coalescence times of derived lineages, then of ancestral lineages. `M=1` is allowed and
the single tree is treated as observed truth.

CLUES2 also accepts, in any combination:
- `--ancientHaps` — haploid ancient data: sampling time (generations), log-likelihood of
  ancestral allele, log-likelihood of derived allele; **sorted by sampling time**.
- `--ancientSamps` — diploid genotype likelihoods: time, then logL(0/0), logL(0/1), logL(1/1).
- `--popFreq` — modern derived frequency, strictly in (0,1).
- `--N` **or** `--coal`. `--N` is **haploid** Ne (number of haplotypes = inverse coalescence
  rate, matching Relate's convention). `--coal` is a coalescence-rate-through-time file in
  Relate's format.
- `--tCutoff`, `--df` (450 default), `--timeBins` (epochs → one *s* per epoch), `--CI`, `--h`.

Ancient-times variant: a `--times` file prefixed by two semicolon-separated lines giving the
sampling times of ancient derived and ancestral lineages.

## 3. What we can supply, and it is more than expected

| CLUES2 wants | we have |
|---|---|
| coalescence times within derived/ancestral classes | **directly read from our dated tree at the SNP**: carrier-clade internal node times, and the ancestral-class times — no new machinery |
| `--coal` (Ne(t), Relate format) | **generated from our own ARG**, so the drift prior and the data are self-consistent instead of borrowed |
| `--ancientHaps` | placed ancients: sampling time = date_bp/28; two log-likelihoods from pseudo-haploid calls with a QV→likelihood mapping. Exactly the "one haplotype draw" case CLUES2 wants |
| `--popFreq` | modern cohort, per lineage |
| posterior tree samples | **not available from tsinfer/tsdate** (point estimates only). Either run Relate or SINGER at the locus for multiple samples, or run CLUES2 with `M=1` and accept understated uncertainty |

That last row is the one real data decision: Relate/SINGER output would give proper importance
sampling. Worth settling early because it sets data volume.

## 4. Where our data breaks its assumptions

1. **Biallelic with a known ancestral state.** Ours are multi-allelic copy-number states.
   Handle by dichotomising (state *k* vs rest); *s* then applies to a state contrast, not a
   mutation, and must be described that way.
2. **Infinite sites — the severe one.** CLUES2's conversion scripts **flip the allelic states of
   the minimum number of leaves needed to enforce infinite sites**, and print the count and
   leaf indices. For a genuinely recurrent allele this silently manufactures a single origin:
   carriers on a second background get flipped to non-carriers (or the reverse). CLUES2 will
   still return an *s* and a trajectory. So the number of forced flips is an unlabelled measure
   of how badly the premise fails — and it is not reported in the inference output.
3. **One selected allele with one trajectory.** Recurrent states have several parallel
   lineages. See section 5.
4. **Mixture.** If carriers are not a clade at all, there is no "derived class" and the model
   has no referent.

## 5. The bridge: what our exact test supplies

1. **Precondition certification.** The clade-consistency test decides, exactly and without
   sampling, whether a single origin is admissible — i.e. whether infinite sites holds. Gate
   CLUES2 on it, and report the flip count deliberately rather than discovering it in a log.
2. **Per-origin decomposition.** Where a state is recurrent, the test returns the origins. One
   CLUES2 run **per origin**, each with its own carrier set and frequency series, gives one *s*
   per origin. The scientifically interesting outcome is then not "the allele is selected" but
   "origin 1 rose, origins 2 and 3 did not" — a distinction no single-allele method can make.
3. **Refusal.** Where carriers are a mixture, do not run CLUES at all, and say so.

This is the paper-shaped claim: **CLUES assumes the thing we can test, and where the assumption
fails we can still answer the question by decomposing into origins.**

## 6. First probe (before any theory)

1. Reproduce a literature result: run CLUES2 on **LCT** (documented *s*) with our ARG-derived
   `--times` at `M=1` and a `--coal` file from our own ARG. If the sign, magnitude and
   trajectory look sane, the plumbing works.
2. Run it on one of the **5 certified single-origin classes** (TTC28 ×2, MAP3K2, SPATA5, MEI4)
   with ancient haplotype series from placed ancients. These are the only classes where
   infinite sites provably holds, so any anomaly is plumbing, not biology.
3. Then the synthetic recurrent allele: duplicate a real mutation onto a second background,
   generate frequency series, and measure (a) how far CLUES's single-origin estimate is from
   truth, and (b) whether per-origin runs recover the per-origin coefficients. This is the
   experiment that justifies the whole project.

## 7. Open questions to resolve from the papers/code

- Does CLUES2 require Relate/SINGER output, or can a tskit tree sequence be converted directly?
  (The `--times` format is only per-class coalescence times, which suggests a direct converter
  is easy to write — possibly easier than adopting Relate.)
- How are ancient samples handled when their lineages are not in the ARG (our architecture:
  ancients placed, not inferred)? CLUES2's ancient-**times** route assumes ancients are in the
  tree; the ancient-**haps** route does not. The latter is our case.
- Parameterisation traps: CLUES2 uses fitnesses 1, 1+hs, 1+s (h=0.5 additive) and N = haploid
  size. The original CLUES differs. Any comparison must state which.

## 8. Consequence for the wider plan

CLUES2's ancient-times route builds a locus-scale ARG **including ancients** — the
serial-sample ARG we ruled out genome-wide. At locus scale it is tractable and already
implemented. So the two architectures are complementary: our modern-only ARG supplies
placement, dates, and the origin decomposition; CLUES2 supplies *s* and trajectories from a
locus-scale ARG that includes the ancient samples. They meet at the per-origin carrier set.
