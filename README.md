# Algorithms in Bioinformatics

## Background

These are implementations in Python of (some of) the algorithms described in [Algorithms in Bioinformatics](https://www.taylorfrancis.com/books/mono/10.1201/9781420070347/algorithms-bioinformatics-wing-kin-sung) by [author](Wing-Kin Sung).

## Setup

```bash
uv pip compile -q -o requirements.out requirements.in && \
    uv pip sync requirements.out
```

## Executing the algorithms

The algorithms for each chapter are contained in a Python script in [scripts/](./scripts/) where each algorithm is available as a sub-command.

### Chapter 2. Sequence Similarity

```bash
A="AGTGCGTGTGCAGAGTCTTTAAAATGCCT"
B="ACCGCGTTGCAGATGTCCTTAAAAAATGCGA"

./scripts/ch2_sequence-similarity.py global-alignment $A $B
# Alignment score: 33
# A: AGTGCGTGTGCAGA-GT-CTT-TAAAATGCCT
# B: ACCGCGT-TGCAGATGTCCTTAAAAAATGCGA

./scripts/ch2_sequence-similarity.py local-alignment $A $B
# Alignment score: 35
# A: GCGTGTGCAGA-GT-CTT-TAAAATGC
# B: GCGT-TGCAGATGTCCTTAAAAAATGC

# Strongly disfavor mismatches:
./scripts/ch2_sequence-similarity.py local-alignment $A $B --mismatch -500000
# Alignment score: 32
# A: GCGTGTGCAGA-GT-CTT--TAAAATGC
# B: GCGT-TGCAGATGTCCTTAA-AAAATGC
```
