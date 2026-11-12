# Protein family aligner

## Algorithm

The executable reads the sequences from one FASTA file, preserving their
headers and residue order. It computes pairwise match posterior probabilities
with a three-state, affine-gap alignment model. Match scores are BLOSUM62
log-odds, scaled by 0.30; unrecognized amino acids receive a neutral-ish fixed
score. The model has separate match, insertion and deletion states, with gap
opening probability 0.02 and extension probability 0.75. Terminal gaps have a
smaller per-residue penalty. For pairs whose lengths differ by more than 150
residues, it averages this posterior with one using extension probability 0.95
and a smaller terminal penalty. This second model makes long insertions less
expensive. Forward and backward dynamic programs use a small interpolated
log-add table. Posterior values below 0.005 are discarded.

An average-linkage guide tree uses the sum of posterior match probabilities,
normalized by the shorter sequence length, as its similarity. Pairs with
estimated posterior identity of at least 85% contribute inverse-neighborhood
sequence weights, reducing the influence of near-duplicates. Two sparse
consistency passes combine each pair's probabilities with paths through other
sequences, weighted by those sequence weights. All intermediates are used for
up to 24 sequences; at most 12 are selected for larger families.

The tree is traversed bottom-up. Each profile-profile merge maximizes the
weighted sum of posterior match probabilities, with a small gap-opening
penalty and free terminal gaps. Two deterministic refinement passes split the
alignment along guide-tree edges, remove all-gap columns on each side, and
realign the two profiles. At most 24 splits per pass are used above 40
sequences. Output rows retain input order and original residue case.

For large families, posterior rows are pruned to at most 32 entries, and the
limit is reduced further when estimated sparse-matrix memory would be large.
Pairwise computations are parallelized with OpenMP and the number of workers
is limited by both the supplied thread count and a working-memory estimate.
Extremely large pair matrices (over 100 million residue pairs) use a sparse
proportional-position approximation. Consistency is skipped for a pair above
30 million residue pairs. Extremely large profile matrices (over 60 million
column pairs) are merged by a proportional-position fallback. These limits
bound memory at the cost of accuracy on unusually long proteins. No GPU is
used.

## References

- S. Henikoff and J. G. Henikoff, “Amino acid substitution matrices from
  protein blocks,” *PNAS* 89 (1992), 10915–10919,
  https://doi.org/10.1073/pnas.89.22.10915 (BLOSUM62).
- NCBI's BLOSUM45 tabulation, used for optional experimental substitution
  settings: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/C_DOC/lxr/source/data/BLOSUM45
- Y. Liu, B. Schmidt, D. L. Maskell, “MSAProbs: multiple sequence alignment
  based on pair hidden Markov models and partition function posterior
  probabilities,” *Bioinformatics* 26 (2010), 1958–1964,
  https://academic.oup.com/bioinformatics/article/26/16/1958/218540
  (background on posterior probabilities, consistency, and refinement).

The implementation here was written for this task; no external alignment
program or library is called or included.

## Development commands and checks

The following commands were run from `work/`. Generated alignments, experiment
scripts, and test binaries were kept outside `align/`.

```sh
align/build.sh
for f in ../dev/mini/*; do
  mkdir -p "final-dev/${f##*/}"
  align/run.sh "$f/in.fasta" "final-dev/${f##*/}/out.afa" 8
done
python - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path('../score.py')['score_run']
dev = Path('../dev/mini')
print(score_run(dev, Path('final-dev'), dev, None))
PY
```

The resulting development score was TC 0.5136944173, SP 0.7190889949 over
8 families and 832 scored reference columns. These are development results,
not measurements on the hidden benchmark.

Additional parameter, synthetic-insertion, and near-duplicate experiments were
run with:

```sh
python experiment.py
python experiment-long.py
python experiment-matrix.py
python experiment-sim.py
python generate_synthetic.py
python experiment-insert.py
python experiment-blend.py
python experiment-adaptiveblend.py
python experiment-weights.py
python experiment-dup.py
python experiment-iddup.py
python experiment-iddev.py
python experiment-adaptive-dev.py
```

A synthetic 142-sequence family was checked with:

```sh
/usr/bin/time -f 'large wall %e sec; peak %M KB' align/run.sh synthetic-large.fasta synthetic-large.afa 8
```

It completed in 12.54 seconds with a 2,246,120 KB reported peak RSS in this
development environment; a separate check verified names, residues, and
rectangular output. A fresh copied source tree was built and tested with:

```sh
mkdir -p clean-test
cp align/run.sh align/build.sh align/aligner.cpp clean-test/
clean-test/build.sh
clean-test/run.sh ../dev/mini/BB11001/in.fasta clean-test-result.afa 1
```

The low-memory fallback paths were also compiled with artificially small size
thresholds and checked for alignment integrity on all eight development
families.
