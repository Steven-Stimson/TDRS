# TDRS
TDRS 0.1.0 is a Rust implementation of the [TransDecoder 7.0.0](https://github.com/TransDecoder/TransDecoder/tree/TransDecoder-v7.0.0) LongOrfs/Predict workflow and transcript/genome wrapper. It preserves the original command-line interface, default output names and deterministic scientific outputs while substantially reducing runtime.

## Components
- `TransDecoder`: complete transcript or genome+GTF workflow, including optional DIAMOND/BLASTP and Pfam homology evidence.
- `TransDecoder.LongOrfs`: six-frame ORF finding with TransDecoder-compatible flags and output names.
- `TransDecoder.Predict`: Markov scoring, target-decoy q-values, presets, homology integration, Kozak start refinement and best-ORF selection.
- `TDRS`, `TDRS.LongOrfs`, `TDRS.Predict`, `tdrs` and `tdrs-cli`: equivalent applet names. `tdrs`/`tdrs-cli` without an applet enters the wrapper.

The original Perl installation is not required at runtime. DIAMOND, NCBI BLAST or HMMER is needed only when the corresponding external homology search is requested.

## Build
A Rust toolchain capable of the 2021 edition is required. The repository vendors the pinned `td2rs-core` dependency, so no sibling checkout is needed.

```bash
cargo build --release --locked
bash scripts/package_applets.sh
export PATH="$PWD/bin:$PATH"
```

Run the Rust test suite with:

```bash
cargo test --workspace --locked
```

## Quick start
Run the complete transcript workflow:

```bash
TransDecoder -t transcripts.fasta -O result
```

Add DIAMOND homology evidence:

```bash
TransDecoder -t transcripts.fasta -O result \
  --blast_search_pep homologous_proteins.faa \
  --blast_tool diamond --blast_threads 16
```

Or run the two stages separately:

```bash
TransDecoder.LongOrfs -t transcripts.fasta -m 50 -G universal -O result
TransDecoder.Predict -t transcripts.fasta -T 500 \
  --retain_long_orfs_mode dynamic \
  --retain_long_orfs_length 1000000 -O result
```

For a genome and GTF:

```bash
TransDecoder --genome genome.fasta --gtf transcripts.gtf -O result
```

`TransDecoder --version` reports `TransDecoder 7.0.0`. Stage help follows the original behavior: `-h` writes usage to STDERR and exits 255. Wrapper `-h/--help` and `--version` exit 0.

## Benchmark
The benchmark used 41,523 Arabidopsis thaliana EviAnn-assembled transcripts and 306,719 close-relative proteins on a 32-core, 256-GiB Linux container. Both implementations ran the complete TransDecoder 7.0.0 transcript wrapper with DIAMOND 2.2.8 at 16 threads. Three clean, full repetitions were performed.

Following the TD2RS benchmark presentation, wall time below is the arithmetic mean of three runs. DIAMOND-reported makedb and blastp times are subtracted from each wrapper wall time. Peak host RSS is the mean of the three complete-wrapper process-tree maxima and may include DIAMOND memory.

| Stage | Implementation and mode | Mean wall time | Mean peak host RSS |
| --- | --- | ---: | ---: |
| Complete wrapper, DIAMOND time excluded | TransDecoder 7.0.0, Perl | 1,515.956 s | 1,652.2 MiB |
| Complete wrapper, DIAMOND time excluded | TDRS, Rust | 131.059 s | 1,490.1 MiB |

TDRS was **11.5669× faster** by the ratio of three-run mean wall times, reducing engine wall time by **91.35%**. Mean peak host RSS was **162.1 MiB lower** than Perl TransDecoder.

All three repetitions preserved scientific parity: **72/72 compared files were byte-identical**, including final GFF3/BED/PEP/CDS, ORF/model intermediates, decoy sequences and scores, q-values, Kozak outputs and DIAMOND `blastp.outfmt6`. Three-run cross-checks of the key outputs also passed 10/10.

## Validated behavior
- `cargo test --workspace --locked`: 155 tests passed for TDRS and the vendored core in the clean release directory.
- The validated release baseline passed the M10 CLI/name-routing matrix, MANE determinism and oracle checks, genome+GTF wrapper regression checks, and real Arabidopsis transcript/homology comparisons.
- The release provides both the original TransDecoder executable names and the TDRS names; normal v7 command lines do not need to be rewritten.
- The default output remains TransDecoder-compatible. No brand-specific renaming of scientific outputs is required.

## Citation and upstream projects
TDRS reimplements and validates against [TransDecoder 7.0.0](https://github.com/TransDecoder/TransDecoder/tree/TransDecoder-v7.0.0), commit `47cedc9ee71d92e6ca0be5f3e1243616309588ca`. Please cite TransDecoder when using these algorithms.

The vendored `td2rs-core` 0.2.2 comes from [TD2RS](https://github.com/Steven-Stimson/TD2RS), commit `2c398b38c485e784b224aee7ea085211178cae97`. TD2RS is a separate Rust implementation of TD2 and is not the scientific implementation of TDRS Predict.

## License
TDRS is distributed under the BSD 3-Clause License; vendored TD2RS code retains its MIT License. See `LICENSE` and `THIRD_PARTY_NOTICES.md`. Rust dependencies retain their respective licenses in the Cargo ecosystem.
