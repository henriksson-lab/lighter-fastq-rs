# Decisions to revisit

Choices made while hardening lighter-fastq-rs where another choice was reasonable. Bugs
in upstream Lighter are in `UPSTREAM_BUGS.md`.

## 2026-12-29

- **D1**: Fixing U1, U3-U6 and U12 changes the output for some valid
  input.
  *Alternative:* match upstream byte for byte. *Why:* they are bugs, not
  heuristics, and the patched C++ program still gives a byte-exact reference,
  except for alpha = 1 (U15). *Cost:* a bug can help by accident, so on some data
  Rust leaves more errors than upstream: up to 37% more in simulated runs that mix
  FASTA and FASTQ (U3). The sampling and trust rules
  are heuristics, not bugs, and are those of upstream (U18-U32).
- **D2**: Malformed records are errors. *Alternative:* carry on, as upstream does
  with whatever its buffers hold. Blank lines between records are skipped, and
  records with no bases pass through unchanged. In FASTA, a header without a
  sequence line takes the next header as its bases, as upstream does. Both lines
  are written unchanged, but are counted as one read.
- **D3**: Truncated gzip files and data after the last gzip member are errors.
  *Alternative:* stop reading quietly, as zlib does. *Why:* it could hide lost
  reads.
- **D4**: Reads over 1022 bases are rejected, as upstream's buffers cannot hold
  them. The arrays and sampling patterns are sized for this.
- **D5**: Only the driver API is public (`run`, `run_in_memory`, `Corrector`,
  `TrainingReads` and their types). The modules that mirror upstream files are
  private. `TrainingReads::MEMORY` is gone, and records never have line breaks.
- **D6**: No explicit SIMD. Upstream has none on `master`, and its `simd` branch
  notes that a SIMD Bloom filter lookup was not faster than four 64-bit
  comparisons. Binaries therefore run on any CPU of their target.
- **D7**: There is no `validateinput` feature. The added checks run once per
  record. Only `run_in_memory` and `Corrector::correct_chunk` scan the bytes, for
  line breaks and NUL. None has a measurable cost.
- **D8**: Sampling uses glibc's `rand` sequence on every platform, so results do
  not depend on the C library. They are the same for any thread count above one.
  One thread samples differently, as in upstream.
- **D9**: `chrono`'s local clock (log time stamps) binds to system libraries on
  macOS and Windows, without any C code to build. The library also compiles for
  `wasm32-unknown-unknown`, where `run_in_memory` needs `threads = 1`.
- **D10**: The version went from 1.1.3 to 0.2.0, because 1.x is not used for
  translations. The upstream version is in the README and in `lighter -v`.
- **D11**: The automatic quality adjustment is that of upstream, although it can
  turn off all correction (U2). *Alternative:* choose the trusted k-mers with the
  original threshold. *Why not:* it is a deliberate step of the method, and this
  is a translation. In simulations the alternative left fewer errors overall
  (672,000 instead of 1,156,000), but more in some cases.
- **D12**: A failed run leaves its new, empty output files, as upstream does.
  *Alternative:* remove them. *Why not:* a second run may have opened them.
- **D13**: `-zlib 1`, the default, uses level 2 of zlib-rs. Its level 1 made files
  about 40-55% larger than upstream's, and saved at most about 10% of the CPU time.
