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

## Filter window: `symmetric`

This replication uses `ldetect run --filter-window symmetric` — currently
`ldetect-lite`'s own CLI default, not a special reproduction-only setting.
Two independent lines of evidence point the same way here: Berisa &
Pickrell's own supplement specifies the Hann window as `sin²(πn/(N-1))`,
the denominator-`N-1` formula that is definitionally the *symmetric* (not
periodic) window; and separately, their actual 2015 output was symmetric in
practice regardless of what the math says, because their code asked scipy
for a *periodic* window, but scipy 0.16.0 (contemporary at the time) had a
defect that silently returned the *symmetric* window instead for any
odd-length request — which this Hann-filter width always is. `symmetric`
therefore both matches the published algorithm's own formula and
bit-for-bit reproduces the actual 2015 output.

An earlier revision of this replication also published a parallel
`--filter-window scipy-periodic` "corrected" track, back when `symmetric`
was treated as a reproduction-only compatibility shim rather than the
mathematically correct default. That track is no longer published here: once
the supplement's own formula confirmed `symmetric` is correct rather than
merely a historical-reproduction artifact, a "corrected" alternative stopped
being a meaningful thing to demonstrate for this from-scratch reproduction.
If you want to see what the periodic window looks like on real data instead,
see `macdonald2022/EUR` vs `macdonald2022/EUR_symmetric`, which isolate that
same question on the deCODE/EUR data.

See `ldetect-lite`'s `notes/findings/ldetect-original-reproduction.md` for
the full root-cause writeup.

## Known divergences from the published blocks

This replication reproduces the published `fourier_ls` blocks exactly for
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
{EUR,AFR,ASN}_LD_blocks.bed                  # LD blocks
{EUR,AFR,ASN}_block_comparison.tsv           # per-chromosome comparison vs. published blocks
ld_neighborhood/
  {EUR,AFR,ASN}/chr*.{svg,tsv}, genomewide.{svg,tsv}   # LD-separation diagnostics on our blocks
  published/{EUR,AFR,ASN}/...                          # same diagnostic on the published reference BED
```

No small-block merging or centromere removal is applied in this replication
(`min_snps_per_block: 0`), so there is only one BED per population — no
separate pre-postprocessing "raw" file.

See the top-level [README](../README.md) for file-format details shared
across both replications.
