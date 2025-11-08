# Algorithms in Bioinformatics

## Background

These are implementations in Python of (some of) the algorithms described in [Algorithms in Bioinformatics](https://www.taylorfrancis.com/books/mono/10.1201/9781420070347/algorithms-bioinformatics-wing-kin-sung) by [author](Wing-Kin Sung).

## Setup

```bash
uv pip compile -q -o requirements.out requirements.in && uv pip install -r requirements.out
```

## Executing the algorithms

The algorithms for each chapter are contained in a Python script in [scripts/](./scripts/) where each algorithm is available as a sub-command.

### Chapter 2. Sequence Alignment

```bash
A="AGTGCGTGTGCAGAGTCTTTAAAATGCCT"
B="ACCGCGTTGCAGATGTCCTTAAAAAATGCGA"
```

```bash
./scripts/ch2_alignment.py global-alignment $A $B
# ...
```
