# TDRS

TDRS is a Rust implementation of [TransDecoder](https://github.com/TransDecoder/TransDecoder).

## Install

```bash
conda install -c bioconda tdrs
```

## Quick start

```bash
TDRS.LongOrfs -@ 8 -t transcripts.fasta -O result
TDRS.Predict -@ 8 -t transcripts.fasta -O result
```

## Benchmark

The benchmark compared TransDecoder 7.0.0 with TDRS on the upstream [MANE test fixture](https://github.com/Markusjsommer/TD2/blob/7017b4d/tests/data/MANE_test_rna.fna), containing three transcripts. Three clean repetitions were performed on a 16-logical-CPU WSL2 host. All compared scientific outputs were byte-identical.

| Stage | Implementation and mode | Median wall time | Median peak host RSS |
| --- | --- | ---: | ---: |
| LongOrfs | TransDecoder 7.0.0, Perl | 150 ms | 16.6 MiB |
| LongOrfs | TDRS, Rust, `-@ 4` | 40 ms | 3.4 MiB |
| Predict | TransDecoder 7.0.0, Perl | 2.400 s | 17.1 MiB |
| Predict | TDRS, Rust, `-@ 4` | 0.260 s | 8.4 MiB |

## Citation and upstream projects

TDRS reimplements and validates against [TransDecoder](https://github.com/TransDecoder/TransDecoder). Please cite TransDecoder when using these algorithms.
