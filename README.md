# TDRS

TDRS is a Rust implementation of [TransDecoder 7.0.0](https://github.com/TransDecoder/TransDecoder/tree/TransDecoder-v7.0.0).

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

The benchmark used 41,523 Arabidopsis thaliana EviAnn-assembled transcripts and 306,719 close-relative proteins on a 32-core, 256-GiB Linux container. Both implementations ran the complete TransDecoder 7.0.0 transcript wrapper with DIAMOND 2.2.8 at 16 threads. Three clean, full repetitions were performed.

Wall time is the arithmetic mean of three runs. DIAMOND-reported makedb and blastp times are subtracted from each wrapper wall time. Peak host RSS is the mean of the three complete-wrapper process-tree maxima and may include DIAMOND memory.

| Stage | Implementation and mode | Mean wall time | Mean peak host RSS |
| --- | --- | ---: | ---: |
| Complete wrapper, DIAMOND time excluded | TransDecoder 7.0.0, Perl | 1,515.956 s | 1,652.2 MiB |
| Complete wrapper, DIAMOND time excluded | TDRS, Rust | 131.059 s | 1,490.1 MiB |

TDRS was **11.5669× faster** by the ratio of three-run mean wall times, reducing engine wall time by **91.35%**. Mean peak host RSS was **162.1 MiB lower** than Perl TransDecoder.

All three repetitions preserved scientific parity: **72/72 compared files were byte-identical**, including final GFF3/BED/PEP/CDS, ORF/model intermediates, decoy sequences and scores, q-values, Kozak outputs and DIAMOND `blastp.outfmt6`. Three-run cross-checks of the key outputs also passed 10/10.

### Thread scaling

The threading benchmark used three fresh runs per thread count on a 16-logical-CPU WSL2 host. LongOrfs used 3,000 transcripts (1,000 MANE copies); Predict used 180 transcripts (60 MANE copies), producing approximately 20 Mb of decoy sequence. Times and peak RSS are medians. Every thread count produced byte-identical scientific outputs.

| Stage | Threads | Median wall time | Median peak host RSS |
| --- | ---: | ---: | ---: |
| LongOrfs | 1 | 0.500 s | 48.5 MiB |
| LongOrfs | 2 | 0.480 s | 50.1 MiB |
| LongOrfs | 4 | 0.440 s | 51.1 MiB |
| LongOrfs | 8 | 0.420 s | 52.8 MiB |
| Predict | 1 | 5.210 s | 110.3 MiB |
| Predict | 2 | 3.510 s | 122.6 MiB |
| Predict | 4 | 2.690 s | 123.0 MiB |
| Predict | 8 | 2.460 s | 123.1 MiB |

Predict achieved a **2.118× speedup** at eight threads. All 1/2/4/8-thread stage and wrapper outputs also matched a separately built, unmodified TDRS binary.

## Citation and upstream projects

TDRS reimplements and validates against [TransDecoder 7.0.0](https://github.com/TransDecoder/TransDecoder/tree/TransDecoder-v7.0.0), commit `47cedc9ee71d92e6ca0be5f3e1243616309588ca`. Please cite TransDecoder when using these algorithms.

The vendored `td2rs-core` 0.2.2 comes from [TD2RS](https://github.com/Steven-Stimson/TD2RS), commit `2c398b38c485e784b224aee7ea085211178cae97`. TD2RS is a separate Rust implementation of TD2 and is not the scientific implementation of TDRS Predict.
