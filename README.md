# localmax-motif

Counts k-mers in a signal and a background sequence file and reports the local maxima of the k-mer count
landscape, which are used as motif seeds.

    localmax-motif [options] background.seq signal.seq shortest_kmer longest_kmer [count_cutoff] [length_diff_cutoff]
    localmax-motif background.seq signal.seq <IUPAC seed> <multinomial> [lambda] [-kl=K] [-noback] [-lambda=X]

Options (anywhere on the command line):

    -shardlen       use the shard length rule for local maxima instead of the count-ratio rule
    -shardlen=Z     the same, with the gate in standard deviations (default 4.0)

## The shard length rule (new in v1.1, off by default)

A local maximum has to beat its neighbours in the k-mer graph, including the k-mers one base longer and one
base shorter. The default rule compares counts by a fixed ratio: the longer k-mer wins if it keeps at least
`length_diff_cutoff` (0.35) of the shorter one's counts. That is a different test at every count depth, and it
ignores what the shorter k-mer already explains - a k-mer present N times puts N/4 copies of each one-base
extension into the data by chance.

The shard rule asks instead whether the longer k-mer beats the share the shorter one gives it by chance, by
more than Poisson noise on the raw counts:

    longer wins when  count(longer) - count(shorter) x 0.25^d  >  Z x sqrt(|raw| + |count(shorter)| + 1)

with `d` the difference in length. The shorter k-mer wins when the current one fails that test. Seeds come out
slightly fewer and slightly longer, and long seeds that the ratio rule truncates - HNF1A, for example - survive
to seed finding. On the Sahu promoter data: 79 local maxima of mean length 11.5 with the ratio rule, 70 of mean
length 11.8 with `-shardlen`.

This is the same rule as motifscan's `find_seeds(length_rule="shard")` (`src/seeds.c`). The two programs give
the same seeds on the Sahu data under either rule: 78 of 78 shared with the ratio rule, 69 of 69 with the shard
rule.
