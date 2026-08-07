# macdonald2022

Reproduction of:

> MacDonald, J. et al. (2022). *LDblocks_GRCh38*.
> <https://www.biorxiv.org/content/10.1101/2022.03.04.483057v2>
> (published reference repository: [jmacdon/LDblocks_GRCh38](https://github.com/jmacdon/LDblocks_GRCh38))

- **Reference panel:** 1000 Genomes GRCh38 biallelic SNV release (2018-12-03), GRCh38/hg38 coordinates.
- **Genetic maps:** deCODE (Halldorsson et al. 2019, *Science*) for
  `EUR`/`EUR_symmetric`; pyrho (Spence & Song 2019) for
  `pyrho_{AFR,EAS,EUR,SAS}` and their `_corrected` siblings. See
  "Recombination map provenance" below for exact sources.

## Populations

| Code | 1000G subpopulations | `Ne` | Note |
| --- | --- | --- | --- |
| EUR | TSI, IBS, CEU, GBR | 11418 | FIN excluded per MacDonald |
| AFR | YRI, LWK, GWD, MSL, ESN | 17469 | ASW, ACB excluded per MacDonald |
| EAS | CHB, JPT, CHS, CDX, KHV | 14269 | |
| SAS | GIH, PJL, BEB, STU, ITU | 11418 (fallback) | No HapMap II SAS-specific `Ne` is documented anywhere; see caveat below |

`Ne` is the HapMap Phase II per-population effective population size used by
SHAPEIT/legacy ldetect for the Wen & Stephens shrinkage estimator.

## Recombination map provenance

### deCODE (`EUR`, `EUR_symmetric`)

- **Original source:** Halldorsson, B. V. et al. (2019). Characterizing
  mutagenic effects of recombination through a sequence-level genetic map.
  *Science*, 363(6425), eaau1043. Supplementary data S3
  (`aau1043_datas3.gz`), an interval-rate map (`Begin, rate_cM_Mb,
  cumulative_cM_at_End` per interval) — requires journal access to download.
- **Used directly:** MacDonald et al.'s own already-interpolated deCODE map,
  fetched from their published data repository:
  `https://raw.githubusercontent.com/jmacdon/LDblocks_GRCh38/master/data/deCODE_interpolated_maps/`.
  This is the file actually fed to `ldetect run --genetic-map` for both `EUR`
  and `EUR_symmetric` — not a re-interpolation of the raw Science supplement.
- **Why not re-interpolate ourselves:** `ldetect-lite` can re-derive this map
  from the raw interval-rate source (`ldetect interpolate-maps --mode
  interval`, correcting a real off-by-one interval-anchoring bug found in
  MacDonald's own `interpolate.R` — see
  `notes/findings/macdonald2022-reproduction.md`), but using MacDonald's
  published, already-interpolated map directly is what makes `EUR`
  reproduce their blocks almost exactly; a re-interpolated version is not
  included as a separate track here since it isn't needed for this map (see
  "Known divergences" below — `EUR` is already near-exact). There is
  therefore no map-interpolation `_corrected` sibling for deCODE, unlike
  pyrho below.
- **`EUR` vs `EUR_symmetric`:** identical inputs and map, differing only in
  `ldetect run --filter-window` (`scipy-periodic` vs `symmetric`) — isolating
  the Hann-window question on its own, independent of any map differences.
  `EUR` matches MacDonald's actual published output, since their run also
  used the genuinely periodic window (post-1.1.0 scipy). `symmetric` is
  `ldetect-lite`'s own CLI default instead — it's the formula Berisa &
  Pickrell's supplement specifies for the *original* LDetect algorithm, not
  a claim about what MacDonald et al. used. `EUR_symmetric` shows what a
  from-scratch analysis on this data would look like under that default; see
  "Known divergences" below for how much the window choice alone moves the
  boundaries here.

### pyrho (`pyrho_{AFR,EAS,EUR,SAS}` and their `_corrected` siblings)

- **Original source:** Spence, J. P. & Song, Y. S. (2019). Inference and
  analysis of population-specific fine-scale recombination maps across 26
  diverse human populations. *Science Advances*, 5(10), eaaw9206. Raw
  per-population HapMap-format rate maps, hg38 liftover, published at
  Zenodo record [11437540](https://zenodo.org/records/11437540)
  (`hg38_maps.tar.gz`, files named
  `{pop}_recombination_map_hapmap_format_hg38_chr_{chrom}.txt`; columns:
  chromosome, position, rate cM/Mb, cumulative cM).
- **`pyrho_{AFR,EAS,EUR,SAS}`** uses MacDonald's own published,
  already-interpolated pyrho maps directly (not the raw Zenodo source),
  fetched from
  `https://raw.githubusercontent.com/jmacdon/LDblocks_GRCh38/master/data/pyrho_interpolated_maps/`,
  with `--filter-window scipy-periodic`. These maps carry forward a real bug
  in MacDonald's own `interpolate_pyhro.R` that makes them genuinely,
  severely non-monotonic in genetic position — see "Known divergences" below
  and `notes/findings/macdonald2022-reproduction.md` for the mechanism.
  `scipy-periodic` matches MacDonald's actual run (post-1.1.0 scipy), so
  this is the set that matches their published output.
  Population→source-map mapping: AFR←GWD, EAS←CHB, EUR←IBS, SAS←GIH.
- **`pyrho_{AFR,EAS,EUR,SAS}_corrected`** changes *two* things at once
  relative to its non-`_corrected` sibling, not one: it re-derives the map
  ourselves from the *raw* Zenodo hg38 rate maps above, via `ldetect
  interpolate-maps --mode hapmap` (a direct port of the HapMap-style
  cumulative-cM interpolation, without MacDonald's R-script bug, producing a
  genuinely monotonic map), **and** it uses `--filter-window symmetric`
  instead of `scipy-periodic`. Each change alone would be a reasonable
  "what does a from-scratch analysis look like" comparison; combined, the
  two compound into a much larger divergence from MacDonald's published
  blocks than either change would produce in isolation — see "Known
  divergences" below for how large. Do not treat this set as "the
  recommended track for new analyses" without reading that section first;
  if you specifically want the monotonic-map fix without also changing the
  window, you'll need to run `ldetect run` yourself with
  `--filter-window scipy-periodic` against the `pyrho_interpolated_from_raw`
  map (see `ldetect-lite`'s `examples/MacDonald2022/config.yaml`,
  `pyrho_interpolation: corrected`).

`ldetect-lite` also implements a `macdonald-pyrho` interpolation mode that
deliberately *reproduces* MacDonald's R-script bug from the raw Zenodo maps,
as a diagnostic to confirm the bug is understood correctly; it is not used
for either set above (both use the sources described above directly) and is
not included in this dataset.

## Directory structure

```
EUR_LD_blocks.bed, EUR_block_comparison.tsv                       # deCODE, scipy-periodic
EUR_symmetric_LD_blocks.bed, EUR_symmetric_block_comparison.tsv   # deCODE, symmetric
pyrho_{AFR,EAS,EUR,SAS}_LD_blocks.bed                             # pyrho, published map, scipy-periodic
pyrho_{AFR,EAS,EUR,SAS}_block_comparison.tsv
pyrho_{AFR,EAS,EUR,SAS}_corrected_LD_blocks.bed                   # pyrho, re-interpolated map + symmetric
pyrho_{AFR,EAS,EUR,SAS}_corrected_block_comparison.tsv
ld_neighborhood/
  <block set>/chr*.{svg,tsv}, genomewide.{svg,tsv}   # LD-separation diagnostics on our blocks, per block set above
  published/<block set>/...                          # same diagnostic on the published reference BED
```

`pyrho_SAS` and `pyrho_SAS_corrected` are included here even though neither
is part of `ldetect-lite`'s default `active_block_sets` for this example —
see "Known issues" below for why both sets' numbers should be treated as
unreliable on top of (not instead of) the general `pyrho`/`pyrho_corrected`
caveats above.

## Block sets at a glance

See "Recombination map provenance" above for the full detail behind each row
and "Known divergences" below for the actual numbers.

| Block set | Map | Filter window | Matches MacDonald's actual output? |
| --- | --- | --- | --- |
| `EUR` | deCODE (MacDonald's published, already-interpolated) | `scipy-periodic` | Yes — near-exact |
| `EUR_symmetric` | same deCODE map as `EUR` | `symmetric` | No, by design — isolates the window choice alone |
| `pyrho_{AFR,EAS,EUR,SAS}` | pyrho (MacDonald's published, already-interpolated, bug-carrying) | `scipy-periodic` | Yes — high concordance (SAS unreliable; see "Known issues") |
| `pyrho_{AFR,EAS,EUR,SAS}_corrected` | pyrho (our own re-interpolation, monotonic) | `symmetric` | No, by design — two changes at once, large divergence |

None of the `_symmetric`/`_corrected` sets are replications of the published
papers. They're what `ldetect-lite` produces on this data today; read the
caveats in "Recombination map provenance" above before treating either as
"the recommended set for new analyses" — especially `pyrho_*_corrected`,
whose divergence from MacDonald's published blocks is now large (see below).

## Known divergences from the published blocks

Post-fix comparison summary for `EUR` and `pyrho_{AFR,EAS,EUR,SAS}` (2026-07-28);
`EUR_symmetric` and the `_corrected` pyrho sets added 2026-08-06. See
`ldetect-lite`'s `notes/findings/macdonald2022-reproduction.md` for the full
investigation:

| block set | ours | ref | mean recall | mean Jaccard | mean bp-Jaccard | worst chromosomes |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `EUR` (deCODE) | 1362 | 1361 | 1.000 | 0.999 | 1.000 | chr7 (edge-block convention only) |
| `EUR_symmetric` | 1362 | 1361 | 0.923 | 0.857 | 1.000 | chr1 (0.752), chr6 (0.786) |
| `pyrho_AFR` | 1582 | 1580 | 0.979 | 0.963 | 0.993 | chr13 (0.630) |
| `pyrho_AFR_corrected` | 1582 | 1580 | **0.403** | **0.257** | 0.975 | uniformly poor on every chromosome (0.16–0.56) |
| `pyrho_EAS` | 1115 | 1121 | 0.926 | 0.876 | 0.981 | chr4 (0.336), chr1 (0.431), chr19 (0.618) |
| `pyrho_EAS_corrected` | 1120 | 1121 | **0.212** | **0.120** | 0.974 | uniformly poor on every chromosome (0.09–0.33) |
| `pyrho_EUR` | 1334 | 1336 | 0.947 | 0.913 | 0.981 | chr17 (0.415), chr19 (0.477) |
| `pyrho_EUR_corrected` | 1336 | 1336 | **0.419** | **0.272** | 0.970 | uniformly poor on every chromosome (0.19–0.59) |
| `pyrho_SAS` | 1266 | 1267 | **0.429** | **0.276** | 0.967 | uniformly poor on every chromosome (0.31–0.61) |
| `pyrho_SAS_corrected` | 1267 | 1267 | **0.314** | **0.190** | 0.969 | uniformly poor on every chromosome (0.18–0.44) |

`pyrho_{AFR,EAS,EUR}` are high-concordance but not exact genome-wide. Three
verified mechanisms explain most of the residual gap:

1. **Genetic-map deserts** (e.g. chr9's ~17 Mb low-recombination desert) —
   legacy ldetect emits one large unsplit block across the desert;
   `ldetect-lite` places a breakpoint inside it (same genome-wide breakpoint
   budget, different placement).
2. **Non-monotonic genetic-map bug in covariance windowing** — MacDonald's
   published pyrho maps are severely non-monotonic; a real (now-fixed)
   `ldetect-lite` bug silently miscomputed the covariance pair window on some
   affected chromosomes. Fixing it sharply improved chr9 in all three
   populations (e.g. AFR chr9 Jaccard 0.600→0.944).
3. **Razor-thin local-search margins** — in flat, low-signal stretches, tiny
   legitimate numerical differences in the covariance computation (which
   cannot be checked against legacy — no published intermediates exist) are
   enough to flip which of two near-tied candidate boundaries wins; verified
   directly by replaying `LocalSearch` on MacDonald's own boundary, which is
   reachable and evaluated but loses by a median margin of only ~0.02%.

`EUR_symmetric` and `pyrho_*_corrected` are not attempts to match the
published blocks — they deliberately use a different Hann filter window
(and, for pyrho, a different map interpolation) than whatever actually
generated the published output, so a real divergence here is expected, not a
bug. `EUR_symmetric` isolates how much the window choice alone moves
boundaries, holding the map fixed: a real but moderate effect (recall 0.923,
mean Jaccard 0.857). `pyrho_*_corrected` combines that same window change
with the re-interpolated map, and the two compound: recall drops to
0.21–0.42 across all four populations, uniformly across nearly every
chromosome rather than concentrated in a handful of outliers (contrast with
`pyrho_{AFR,EAS,EUR}`'s few-weak-chromosomes pattern above). This is
consistent with the window change dominating the map fix's effect at this
data's breakpoint density, not with either individual change being wrong —
but it does mean `pyrho_*_corrected` should not be read as "`pyrho_*` with
the map bug fixed"; it changes more than that (see "pyrho" above for how to
get the map fix in isolation).

## Known issues

- **Missing SAS `Ne`.** No HapMap II-calibrated effective population size
  for South Asian populations is documented anywhere in the SHAPEIT/ldetect
  lineage (unlike EUR/AFR/EAS, each of which has a literature-traceable
  value). `pyrho_SAS` therefore falls back to the EUR value (`Ne=11418`),
  which is very likely wrong. The `smc++`-inferred demographic-history `Ne`
  reported for GIH by the pyrho paper itself (Spence & Song 2019) was
  investigated as a substitute and ruled out — it measures a different
  quantity on a different scale than the SHAPEIT/HapMap `Ne` values used
  here (10-20x apart, and not even consistently ordered the same way across
  populations), so it can't be plugged in as-is.

  Consequence: `pyrho_SAS` shows uniformly poor recall/Jaccard across
  *every* chromosome (recall 0.31–0.61 genome-wide, mean 0.429), a
  qualitatively different genome-wide-bias failure mode from the other three
  populations' handful-of-outlier-chromosomes pattern — consistent with a
  wrong LD-decay parameter rather than the map-desert/near-tie mechanisms
  above. This is unrelated to, and compounds with, `pyrho_SAS_corrected`'s
  own much larger divergence from the window/map changes described above.
  Both SAS sets are excluded from the pipeline's default active block sets
  for this reason; they're included here for completeness, generated by
  requesting them explicitly.

  Status: open, deprioritized pending direct confirmation from MacDonald et
  al. of what `Ne` (if any) they actually used for AFR/EAS/SAS. Both
  `pyrho_SAS` and `pyrho_SAS_corrected` should be treated as unreliable until
  this is resolved — on top of, not instead of, `pyrho_SAS_corrected`'s own
  window/map caveats above. See `ldetect-lite`'s
  `notes/findings/macdonald2022-reproduction.md` ("`pyrho_SAS`'s `Ne`
  fallback") for the full investigation.

## Postprocessing

`*_LD_blocks.bed` applies small-block merging (`min_snps_per_block: 100`)
and centromere-block removal (dropping any block overlapping a centromeric
region) for all `pyrho_*` block sets. `EUR` and `EUR_symmetric` disable both
postprocessing steps (`min_snps_per_block: 0`, `remove_centromere_blocks:
false`), so nothing is merged or dropped for those two. The pre-postprocessing
BED isn't published in this repository; see `ldetect-lite`'s
`examples/MacDonald2022/` if you need it.

See the top-level [README](../README.md) for file-format details shared
across both replications.
