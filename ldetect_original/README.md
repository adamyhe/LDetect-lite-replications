# ldetect_original

Reproduction of the original LDetect analysis:

> Berisa, T. & Pickrell, J. K. (2016). Approximately independent linkage
> disequilibrium blocks in human populations. *Bioinformatics*, 32(2), 283–285.
> <https://academic.oup.com/bioinformatics/article/32/2/283/1743626>

- **Reference panel:** 1000 Genomes Project Phase 1 (release 2011-05-21), GRCh37/hg19 coordinates.
- **Genetic maps:** HapMap Phase II-interpolated maps
  ([joepickrell/1000-genomes-genetic-maps](https://github.com/joepickrell/1000-genomes-genetic-maps)).
- **Published reference blocks:** [nygcresearch/ldetect-data](https://bitbucket.org/nygcresearch/ldetect-data).

## Populations

| Code | 1000G subpopulations | `Ne` |
| --- | --- | --- |
| EUR | CEU, TSI, FIN, GBR, IBS | 11418 |
| AFR | YRI, LWK, ASW | 17469 |
| ASN | CHB, JPT, CHS | 14269 |

`Ne` is the HapMap Phase II per-population effective population size used by
SHAPEIT/legacy ldetect for the Wen & Stephens shrinkage estimator.

## Recombination map provenance

Both `compatibility/` and `corrected/` use the same genetic map — the split
between them is only the filter-window setting (below), not the map.

- **Source:** HapMap Phase II recombination maps, already interpolated to
  per-SNP genetic positions (point-sampled `position → cM` pairs) by
  [joepickrell/1000-genomes-genetic-maps](https://github.com/joepickrell/1000-genomes-genetic-maps),
  the same third-party map family the original Berisa & Pickrell pipeline
  used.
- **Fetched from:**
  `https://raw.githubusercontent.com/joepickrell/1000-genomes-genetic-maps/master/interpolated_from_hapmap/chr{chrom}.interpolated_genetic_map.gz`
- **Format:** 3-column gzipped text, `rs_id  position  cM`, GRCh37/hg19
  positions.
- **Processing:** used directly as `ldetect run --genetic-map`; no
  re-interpolation is performed for this replication (`ldetect interpolate-maps`
  is not invoked — the map is already point-sampled per SNP, matching
  `ldetect-lite`'s default `point` interpolation mode's expected input
  format).

## `compatibility/` vs `corrected/`

Both directories run the identical pipeline over identical inputs; the only
difference is the `ldetect run --filter-window` setting.

- **`compatibility/`** (`--filter-window symmetric`) — the actual
  replication: bit-for-bit reproduction of Berisa & Pickrell's real 2015
  output. Their code asked scipy for a *periodic* Hann window, but scipy
  0.16.0 (contemporary at the time) had a defect that silently returned the
  *symmetric* window instead for any odd-length request — which this
  Hann-filter width always is. This mode intentionally replays that bug to
  match the published blocks as closely as possible.
- **`corrected/`** (`--filter-window scipy-periodic`) — the modern,
  bug-fixed periodic window (scipy ≥1.1.0), i.e. what the same original code
  would produce on a modern scipy, and what `ldetect-lite`'s CLI defaults to
  for new analyses. Not a replication of the 2016 paper — use this if you
  just want LD blocks for your own work.

See `ldetect-lite`'s `notes/findings/ldetect-original-reproduction.md` for
the full root-cause writeup.

## Known divergences from the published blocks (`compatibility/`)

`compatibility/` reproduces the published `fourier_ls` blocks exactly for
**ASN** (all 22 autosomes) and **AFR** (all chromosomes except chr22), and
matches **EUR** block counts/coverage exactly but with shifted internal
boundaries on chr8–chr12. These residual divergences are believed to stem
from an unidentified upstream input difference from the original authors'
own pipeline — an extensive diagnostic effort ruled out VCF release-version
provenance, SNP filtering, genetic map family, `Ne` assignment,
duplicate/cross-partition handling, and reference-BED integrity as causes.
(A third apparent divergence, AFR chr11, turned out to be two corrupted rows
in the published reference BED itself, not a real mismatch — see the
findings doc linked above.)

## Directory structure

```
compatibility/                                # --filter-window symmetric (bug-compatible replication)
  {EUR,AFR,ASN}_LD_blocks.bed                  # LD blocks
  {EUR,AFR,ASN}_block_comparison.tsv           # per-chromosome comparison vs. published blocks
  ld_neighborhood/
    {EUR,AFR,ASN}/chr*.{svg,tsv}, genomewide.{svg,tsv}   # LD-separation diagnostics on our blocks
    published/{EUR,AFR,ASN}/...                          # same diagnostic on the published reference BED

corrected/                                    # --filter-window scipy-periodic (modern, recommended for new use)
  {EUR,AFR,ASN}_LD_blocks.bed
  {EUR,AFR,ASN}_block_comparison.tsv
  ld_neighborhood/{EUR,AFR,ASN}/...
```

No small-block merging or centromere removal is applied in this replication
(`min_snps_per_block: 0`), so there is only one BED per population/mode —
no separate pre-postprocessing "raw" file (unlike `macdonald2022/`).

See the top-level [README](../README.md) for file-format details shared
across both replications.
