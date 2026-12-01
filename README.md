# localmax-motif

Counts k-mers in a signal and a background sequence file, finds the k-mers that are local
maxima in k-mer space, and builds a multinomial PWM from all matches to a given IUPAC seed.
It is the seed-finding and motif-building step used by `autoseed`, alongside `seedextender`
and `motifsimilarity`.

## Provenance

The code is modified from the Autoseed codebase (`spacek40.c` and relatives), with AI assistance
(Claude). It keeps that codebase's conventions: the `normalized_pwm` and `count_pwm` structures,
the `mask_ULL` / `lowmask_ULL` register masks and `Nlength` sizing, IUPAC seeds, multinomial seed
models, local-maximum detection in k-mer space, and background subtraction with a lambda scale
factor.

What is new in this program is the surrounding layer: a 2-bit packed bitstream representation of
each read, a pthread producer/consumer reader, atomic counters, and dynamically allocated 5-D
k-mer count arrays. The bug fixes listed below are all in that layer; the inherited PWM and mask
routines were not at fault.

## Build

```sh
gcc -O3 -o localmax-motif localmax-motif.c -lm
```

No dependencies beyond libm and pthreads.

## Input

Plain text, one sequence per line, A/C/G/T only, no FASTA headers. The background file comes
first on the command line, the signal file second.

## Usage

K-mer counting and local-maximum detection:

```sh
./localmax-motif <background> <signal> <shortest_kmer> <longest_kmer> [count_threshold] [length_diff_cutoff]
```

`length_diff_cutoff` (default 0.35) is how much of the shorter k-mer's count a longer k-mer must
reach to count as a local maximum. Output is a table of k-mer, gap position and length,
background and signal counts, a `Localmax` flag, shift ratio, information content and variance.

Motif generation from a seed:

```sh
./localmax-motif <background> <signal> <IUPAC_seed> <multinomial> [lambda] [-kl=N] [-noback] [-lambda=X]
```

`multinomial` sets how many mismatches a k-mer may carry and still contribute to the motif.
`-kl=N` sets the k-mer length used for the lambda estimate (default 8). `-noback` turns
background correction off. `-lambda=X` sets lambda by hand instead of estimating it from the
k-mer count distributions.

Output is a count matrix with `2 * FLANK_WIDTH` columns of flank either side of the seed, then
match statistics for both files.

## Background correction

With correction on (the default), the signal counts are scaled by `total_bg / total_sig` from
the k-mer totals and the background counts are subtracted with a scale factor lambda. Lambda is
estimated from the ratio of the middle two quartiles of the two k-mer count distributions,
unless given with `-lambda=`. The lambda actually used is printed in the matrix header.

## Limits

- Reads longer than `MAX_SEQ_LEN` (500) are skipped, with a count reported on stderr. Raising
  the constant also grows the k-mer result arrays.
- Seeds are capped at 20 bases: `2 * FLANK_WIDTH + width` must stay under 32, the number of
  bases a 64-bit register holds.
- Motif mode scans ungapped seeds only; gapped k-mers are supported in counting mode.
- Each motif is handled by one thread, so `-t` above the number of motifs leaves threads idle.

## Fixes in this version

Seed discovery is unaffected by all of these: the local-maximum k-mer table is byte-identical
before and after. Only matrices built from seeds change.

- **Background correction was a silent no-op.** `count_pwm_init` left `.enrichment`
  uninitialised, and the correction code reads a non-zero `.enrichment` as a user-supplied
  lambda. The uninitialised value observed was 6.95e-310: non-zero, so the data-derived lambda
  was never computed, and positive and under 10, so the safety check left it. Default, `-noback`
  and `-lambda=` all gave byte-identical matrices. With lambda computed (1.0181 on a
  150k/150k promoter set) an ETS motif goes from 4.88 to 7.46 bits of information, and an
  `autoseed` run over the same input returns 35 motifs instead of 10.
- **One strand was counted twice in motif mode.** `Multinomial_add_to_pwm_from_bitstream` copies
  its `bitstream` argument into the buffer passed as `temp_bitstream`. The forward call passed
  the buffer holding the reverse complement, so the first forward match overwrote the reverse
  complement and the reverse scan re-scanned the forward strand. Reads with a forward match had
  that strand counted twice and the other not at all. Match rates on a promoter set fall from
  1.71%/9.23% to 1.17%/6.56% (background/signal) once each strand is scanned once.
- **`-lambda=` had no effect.** The value was written to `signal_pwm->enrichment` but is read
  from `background_output_pwm->enrichment`.
- **`-noback` had no effect.** The flag only changed the printed header; the correction ran
  regardless. It is now passed to the consumer.
- **Background was scaled by a truncated integer in k-mer mode.** `(long int)scale_factor` and
  `(long int)(1.0/scale_factor)` turned 1.9 into 1 (47% under-subtraction) and 0.6 into 1 (no
  scaling). Scaling is now done in double and rounded once.
- **Reads shorter than the k-mer hung or crashed.** `sequence_length - kmer_length + 1 -
  gap_length` underflows in `size_t`, giving about 2^64 iterations. A 3-base read with k=5
  segfaulted; such reads now return early.
- **Reads longer than about 500 bases overflowed the bitstreams.** The line buffer accepts 1023
  bases while the bitstreams hold `MAX_SEQ_LEN`. A 600-base read aborted on heap corruption.
- **Out-of-bounds mask read.** `mask_ULL[1][]` was filled only to `Nlength` (32) but is indexed
  at `2 * FLANK_WIDTH + seed width`. The row is now filled across its usable range, the missing
  terminator after `strncpy(seed, argv[3], 20)` was added, and a seed that would index past 31
  is refused.

Each change is marked in the source with a `/* FIX x */` comment.
