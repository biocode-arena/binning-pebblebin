# binner: composition + depth binner

Entry point: `binner/run.sh <contigs.fna> <depth.tsv> <bams|-> <out.tsv> <threads>`.
Pure Python + numpy + scipy (scipy only for `cKDTree` and `chi2.ppf`). No build step, no
GPU, no prebuilt binary, no external binning code. `build.sh` is intentionally absent.
Single file of logic: `binner.py`. `run.sh` executes `python3 -I binner.py` from its own directory.

The `bams` argument is accepted but not read: depth comes entirely from `depth.tsv`
(the per-sample mean columns, ignoring the `-var` columns). This keeps the same code
path for multi-sample and single-sample inputs.

## Algorithm

1. **Sequence parsing (memory-mapped).** The FASTA is mmapped and split on headers.
   Each record is translated to 2-bit codes; canonical tetranucleotide counts (136 classes)
   are computed with vectorised numpy (k-mers containing N or other characters are skipped).
   Contig length is the sequence length in the FASTA, never from `depth.tsv`.

2. **Composition block.** Counts + 1 pseudocount, frequencies, centred CLR, PCA over
   contigs. Keep the leading components up to 97% of variance (min 5, max 30). Coordinates
   are scaled so the block's total variance is `w_comp = 1`.

3. **Depth block.** For each sample column: `log(mean depth + 0.5)`, standardised across
   contigs, scaled so the block's total variance is `w_depth = 1` (divided by number of
   samples). Contigs with missing or zero total depth get depth coordinates at the mean
   and an effectively infinite depth noise term, so they are placed by composition alone.

4. **Length-dependent noise.** Every contig gets a per-dimension noise term added to the
   bin variance in the distance: composition `136 / L` times the PCA scale factor, depth
   `0.5 * 2000 / L` times the depth scale factor. Short contigs are therefore allowed to
   be a little further from a bin centroid than long ones. This is where contig length
   enters the clustering.

5. **Seeded growth.** Contigs of at least 1500 bp are eligible for membership; seeds are
   the contigs of at least 2500 bp, longest first. For each seed, its 8 nearest unassigned
   eligible neighbours give the initial centroid (length-weighted) and a diagonal variance
   (floored at 2% of the global per-dimension variance). Four refinement iterations take
   members as the unassigned contigs inside a chi-square ellipsoid (p = 0.99, degrees of
   freedom = number of non-constant dimensions), recomputing the centroid each time while
   the variance stays fixed (it does not shrink onto the core). A bin is kept if its members
   total at least 150 kb; otherwise the seed is marked failed.

6. **Merge.** Bin centroids are queried with a KD-tree (8 candidates each). Two bins
   merge only if their normalised centroid distance is inside the chi-square threshold
   (p = 0.99) and they are **mutual best partners** (each is the other's closest candidate).
   Mutual-best prevents chaining, which otherwise merged whole genomes together. Up to
   three rounds.

7. **Leftovers.** Every unassigned contig (short contigs, failed seeds, depth-less contigs)
   goes to the nearest bin among its 10 nearest centroids, if inside the chi-square
   threshold at p = 0.999. Otherwise it stays unbinned, which is allowed.

8. **Output.** Rows `contig<TAB>bin_<k>`, one per binned contig. If anything raises, the
   code prints the traceback and writes a single-bin fallback so a usable file still exists.

## How coverage across samples is used

Only the per-sample mean depth enters, as a log, standardised per sample. Covariance is
not modelled explicitly; the diagonal ellipsoid per bin gives each sample its own spread.
Strain pairs are separated when their per-sample depth profiles differ by more than the
noise. With one sample the depth block is a single dimension and carries less information,
which is why single-sample results are weaker.

## Commands run (agent-mode development, 8 threads)

Dev runs on `../dev/mini`:

    cd work
    binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams out.tsv 8
    python - <<'PY' ... score_run(dev, Path("out.tsv"), dev, None) ... PY

Self-made harder variants (not part of the benchmark), built from the mini genomes by
`tune/make_syn.py`: contigs fragmented into 1.5–8 kb pieces, per-contig depth noise
(lognormal sigma 0.3). Sets `a` (4 samples), `b` (1 sample), `c` (4 samples, 3 replicate
copies), and `big` (4 samples, 10 replicate copies, 21k contigs). Scored with `score_run`.
Parameter sweeps used the `NBB_PARAMS` environment variable (JSON overrides of the
defaults in `binner.py`); the final defaults are the best consistent setting found.

## Results (self-scored, dev mini and my own synthetic variants)

| set | hq/genome | chimeric bins | overshoot % | missing % | ARI(bp) |
|---|---|---|---|---|---|
| mini (6 genomes, 187 contigs) | 1.00 | 0 | 0.00 | 3.89 | 1.000 |
| syn a (4 samples) | 0.67 | 1 | 36.5 | 3.1 | 0.785 |
| syn b (1 sample) | 0.67 | 1 | 36.2 | 3.7 | 0.785 |
| syn c (4 samples, 3 copies) | 1.00 | 0 | 0.13 | 4.2 | 0.974 |
| big (4 samples, 10 copies, 21k contigs) | 1.00 | 0 | 0.04 | 3.8 | 0.976 |

The one chimeric bin in syn a and b is the same-species strain pair (MIT9312/SS120)
merged into one bin. Syn b is single-sample, so depth cannot separate that pair. The
mini and syn-c/big runs are close to the earlier best run, but the syn a/b results are
the honest weak spot. These sets are my own perturbations of six genomes, so they say
little about the hidden sets, which may have harder composition and more samples.

Zero-depth check (mini with all depths set to 0): composition-only operation gives
3/6 high-quality bins. This shows the code path runs; it is not tuned.

Runtime: mini about 2.5 s wall; the 21k-contig synthetic set about 4 s wall, about 310 MB
peak RSS. Dominant costs are the TNF pass over the FASTA and the seed loop.

## Research references

No web research was used. The design is my own (seeded growth with diagonal
chi-square ellipsoids, mutual-best merging, length-dependent noise). Nothing was copied
from or called in any existing binner.

## Known limits

- Strain pairs with near-identical depth and composition will merge; this is the
  chimeric failure mode.
- Single-sample inputs bin on composition plus a one-dimensional depth profile; expect
  fewer high-quality bins.
- Parameter defaults were set on six genomes; they may not transfer to 1000-genome sets.
- Contigs of 1.5 kb and shorter rarely bin; they go to the nearest bin only if inside the
  loose threshold.
