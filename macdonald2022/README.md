# macdonald2022

Reproduction of:

> MacDonald, J. et al. (2022). *LDblocks_GRCh38*.
> <https://www.biorxiv.org/content/10.1101/2022.03.04.483057v2>
> (published reference repository: [jmacdon/LDblocks_GRCh38](https://github.com/jmacdon/LDblocks_GRCh38))

- **Reference panel:** 1000 Genomes GRCh38 biallelic SNV release (2018-12-03), GRCh38/hg38 coordinates.
- **Genetic maps:** deCODE (Halldorsson et al. 2019, *Science*) for `deCODE/`;
  pyrho (Spence & Song 2019) for `compatibility/`/`corrected/`. See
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

### deCODE (`deCODE/`, EUR only)

- **Original source:** Halldorsson, B. V. et al. (2019). Characterizing
  mutagenic effects of recombination through a sequence-level genetic map.
  *Science*, 363(6425), eaau1043. Supplementary data S3
  (`aau1043_datas3.gz`), an interval-rate map (`Begin, rate_cM_Mb,
  cumulative_cM_at_End` per interval) — requires journal access to download.
- **Used directly:** MacDonald et al.'s own already-interpolated deCODE map,
  fetched from their published data repository:
  `https://raw.githubusercontent.com/jmacdon/LDblocks_GRCh38/master/data/deCODE_interpolated_maps/`.
  This is the file actually fed to `ldetect run --genetic-map` for `deCODE/`
  — not a re-interpolation of the raw Science supplement.
- **Why not re-interpolate ourselves:** `ldetect-lite` can re-derive this map
  from the raw interval-rate source (`ldetect interpolate-maps --mode
  interval`, correcting a real off-by-one interval-anchoring bug found in
  MacDonald's own `interpolate.R` — see
  `notes/findings/macdonald2022-reproduction.md`), but using MacDonald's
  published, already-interpolated map directly is what makes `deCODE/`
  reproduce their blocks almost exactly; a re-interpolated version is not
  included as a separate track here since it isn't needed for this map (see
  "Known divergences" above — deCODE/EUR is already near-exact).

### pyrho (`compatibility/` and `corrected/`, AFR/EAS/EUR/SAS)

- **Original source:** Spence, J. P. & Song, Y. S. (2019). Inference and
  analysis of population-specific fine-scale recombination maps across 26
  diverse human populations. *Science Advances*, 5(10), eaaw9206. Raw
  per-population HapMap-format rate maps, hg38 liftover, published at
  Zenodo record [11437540](https://zenodo.org/records/11437540)
  (`hg38_maps.tar.gz`, files named
  `{pop}_recombination_map_hapmap_format_hg38_chr_{chrom}.txt`; columns:
  chromosome, position, rate cM/Mb, cumulative cM).
- **`compatibility/pyrho_{AFR,EAS,EUR,SAS}`** uses MacDonald's own published,
  already-interpolated pyrho maps directly (not the raw Zenodo source),
  fetched from
  `https://raw.githubusercontent.com/jmacdon/LDblocks_GRCh38/master/data/pyrho_interpolated_maps/`.
  These maps carry forward a real bug in MacDonald's own
  `interpolate_pyhro.R` that makes them genuinely, severely non-monotonic in
  genetic position — see "Known divergences" above and
  `notes/findings/macdonald2022-reproduction.md` for the mechanism.
  Population→source-map mapping: AFR←GWD, EAS←CHB, EUR←IBS, SAS←GIH.
- **`corrected/pyrho_{AFR,EAS,EUR}_corrected`** re-derives the map ourselves
  from the *raw* Zenodo hg38 rate maps above, via `ldetect interpolate-maps
  --mode hapmap` (a direct port of the HapMap-style cumulative-cM
  interpolation, without MacDonald's R-script bug). This produces a
  genuinely monotonic map and is the track to use for new analyses. No
  `pyrho_SAS_corrected` exists — see "Known issues" below.

`ldetect-lite` also implements a `macdonald-pyrho` interpolation mode that
deliberately *reproduces* MacDonald's R-script bug from the raw Zenodo maps,
as a diagnostic to confirm the bug is understood correctly; it is not used
for either `compatibility/` or `corrected/` here (both use the sources
described above directly) and is not included in this dataset.

## Directory structure

```
deCODE/                                    # MacDonald's published deCODE map, EUR only — near-exact, no split needed
  EUR_LD_blocks.bed, EUR_raw_LD_blocks.bed
  EUR_block_comparison.tsv
  ld_neighborhood/EUR/..., ld_neighborhood/published/EUR/...

compatibility/                             # actual replication: MacDonald's published pyrho maps, bugs and all
  pyrho_{AFR,EAS,EUR}_LD_blocks.bed
  pyrho_{AFR,EAS,EUR}_raw_LD_blocks.bed
  pyrho_{AFR,EAS,EUR,SAS}_block_comparison.tsv
  ld_neighborhood/pyrho_{AFR,EAS,EUR}/..., ld_neighborhood/published/pyrho_{AFR,EAS,EUR}/...
  pyrho_SAS_LD_blocks.bed                  # see SAS caveat below — no raw BED or ld_neighborhood for SAS

corrected/                                 # modern, recommended: our own re-interpolated (monotonic) pyrho maps
  pyrho_{AFR,EAS,EUR}_corrected_LD_blocks.bed
  pyrho_{AFR,EAS,EUR}_corrected_raw_LD_blocks.bed
  pyrho_{AFR,EAS,EUR}_corrected_block_comparison.tsv
  ld_neighborhood/pyrho_{AFR,EAS,EUR}_corrected/...
```

## `compatibility/` vs `corrected/` vs `deCODE/`

See "Recombination map provenance" above for exactly which map file feeds
each of these; in short:

- **`deCODE/`** uses MacDonald's own published, already-interpolated deCODE
  map directly. This reproduces the published EUR/deCODE blocks essentially
  exactly (the only structural mismatch is a single tiny leading chr7 edge
  block, `31439-31443`, from a BED-extraction convention difference). No
  compatibility/corrected split is needed for this map.
- **`compatibility/`** (`pyrho_{AFR,EAS,EUR,SAS}`) is the actual pyrho
  replication, using MacDonald's own published, already-interpolated pyrho
  maps — genuinely, severely non-monotonic in genetic position, a real bug
  in MacDonald's own `interpolate_pyhro.R` — which `ldetect-lite`'s
  covariance step handles correctly (unlike original ldetect, which cannot
  process non-monotonic maps cleanly). Use this set when asking "how well
  does `ldetect-lite` reproduce MacDonald's published pyrho blocks?"
- **`corrected/`** (`pyrho_{AFR,EAS,EUR}_corrected`) uses our own
  re-interpolation of the raw pyrho rate maps, which does not reproduce
  MacDonald's interpolation bug and so is genuinely monotonic. Not a
  replication of the paper — this is the track to use if you just want LD
  blocks for your own work.

## Known divergences from the published blocks

Post-fix comparison summary (2026-07-28; see `ldetect-lite`'s
`notes/findings/macdonald2022-reproduction.md` for the full investigation):

| block set | ours | ref | mean recall | mean Jaccard | mean bp-Jaccard | worst chromosomes |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `EUR` (deCODE) | 1362 | 1361 | 1.000 | 0.999 | 1.000 | chr7 (edge-block convention only) |
| `pyrho_AFR` | 1582 | 1580 | 0.979 | 0.963 | 0.993 | chr13 (0.630) |
| `pyrho_EAS` | 1115 | 1121 | 0.926 | 0.876 | 0.981 | chr4 (0.336), chr1 (0.431), chr19 (0.618) |
| `pyrho_EUR` | 1334 | 1336 | 0.947 | 0.913 | 0.981 | chr17 (0.415), chr19 (0.477) |
| `pyrho_SAS` | 1266 | 1267 | **0.429** | **0.276** | 0.967 | uniformly poor on every chromosome (0.31–0.61) |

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
  above. This is why `pyrho_SAS` has no `corrected/` counterpart and is
  excluded from the pipeline's default active block sets.

  Status: open, deprioritized pending direct confirmation from MacDonald et
  al. of what `Ne` (if any) they actually used for AFR/EAS/SAS. `pyrho_SAS`
  is included in `compatibility/` for completeness, but should be treated as
  unreliable until this is resolved. See `ldetect-lite`'s
  `notes/findings/macdonald2022-reproduction.md` ("`pyrho_SAS`'s `Ne`
  fallback") for the full investigation.

## File naming: `raw` vs. final

`*_raw_LD_blocks.bed` is the pipeline's direct output before
postprocessing; `*_LD_blocks.bed` applies small-block merging
(`min_snps_per_block: 100`) and centromere-block removal (dropping any block
overlapping a centromeric region) for the pyrho block sets. The `deCODE`
block set disables both postprocessing steps
(`min_snps_per_block: 0`, `remove_centromere_blocks: false`), so its `raw`
and final BEDs are identical.

See the top-level [README](../README.md) for file-format details shared
across both replications.
