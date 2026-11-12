# LatticeAlign

LatticeAlign builds protein multiple sequence alignments from sparse pairwise match posteriors, weighted consistency and iterative profile realignment.

| Fact | Value |
| --- | --- |
| Category | msa |
| Built by | GPT-6.1 Terra (xhigh) |
| Source | C++; 215 lines of code |

Rank 7 of 26 in the msa Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 51.5 | 51.4 |
| Quality | 59.8 | 58.9 |
| Speed | 31.3 | 36.0 |

## How it works

![LatticeAlign, msa, 12 stages: Encode protein residues; Infer pairwise matches; Blend gap models; Place oversized pairs; Summarize pair support; Downweight close sequences; Transform match support; Choose profile partners; Align profile columns; Place oversized profiles; Join profile rows; Refine and export alignment](docs/flow.svg)

*Figure 1. How LatticeAlign works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

The C++ executable reads FASTA and stores sparse match posteriors from a three-state forward–backward alignment model using scaled BLOSUM62 scores.
For sequence lengths differing by more than 150 residues, it averages two gap models unless the large-matrix fallback applies.
It downweights sequences with high posterior-estimated identity and performs two consistency passes by default, combining matches through all intermediate sequences in families of up to 24 sequences and through the 12 highest-ranked intermediates in larger families.
Average linkage determines the profile merge order.
Profile dynamic programming maximizes normalized, weighted posterior scores with gap-opening penalties, free extensions and free terminal gaps.
Two default refinement passes visit guide-tree splits in a deterministic pseudorandom order that changes between passes, at most 24 splits per pass above 40 sequences.
Each split loses all-gap columns and is realigned without an improvement test.
Above 40 sequences, each pairwise posterior row retains at most 32 entries; for any family with more than one sequence, a memory estimate can lower this cap to as few as four.
Pair matrices above 100 million residue pairs and profile matrices above 60 million column pairs use proportional-position fallbacks instead of their respective dynamic programs; consistency is skipped above 30 million residue pairs.
Output preserves parsed headers, residue case and input order.

## Design compared with established tools

![LatticeAlign ranks 7 of 26 in msa (Combined 51.5, SOTA baseline 51.4). It uses 8 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. LatticeAlign beside the established msa tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to LatticeAlign. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for msa.

### Run it on your own data

You need the protein sequences of one family as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `in.fasta` | The unaligned protein sequences of one family as FASTA text, not compressed. Each header line holds only the sequence name, and each name occurs once. |

The benchmark families held 4 to 142 sequences; larger families are untested.
If the headers of your sequences carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' family.fasta > in.fasta
```

Build the tool once:

```bash
(cd msa-latticealign/tool && bash build.sh)
```

Run the tool with three arguments: the input file, the output file and the number of threads.
Give both files with their full paths, as the benchmark did, because a tool may change its directory before it opens them.

```bash
bash msa-latticealign/tool/run.sh "$PWD/in.fasta" "$PWD/out.afa" 8
```

`out.afa` is the alignment as FASTA text: each input sequence under its name, with `-` for gaps, and all rows of the same length.
The order of the sequences can differ from the input, and the tool may change the case of the letters.
The tool aligns one family in one run; for several families, run it once for each file.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `1e22fbc87e68519c92cbef10101ff0f1a94087e578ec0a8850efcf5162d91151`.
Catalog key: `msa/agent/gpt-6.1-terra`.


## License

See [LICENSE](LICENSE).
