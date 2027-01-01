# Verification

## Verification snapshot

At the first release, the C++ and Rust executables produced byte-identical corrected reads after
decompression on Shovill’s 25× SKESA fixture. The upstream conformance harness
also checks the correction summaries and whether each executable can load
the other’s trusted-filter snapshot. [Shovill fixture results](https://github.com/henriksson-lab/shovill-rs/blob/main/VERIFICATION.md#verification-snapshot)

## Verify against upstream

The Rust port fixes some upstream bugs ([UPSTREAM_BUGS.md](UPSTREAM_BUGS.md)), so
the reference is upstream plus `tests/upstream-fixes.patch`.

```sh
git clone https://github.com/mourisl/Lighter.git /tmp/lighter-reference
git -C /tmp/lighter-reference checkout d8621db
git -C /tmp/lighter-reference apply "$PWD/tests/upstream-fixes.patch"
make -C /tmp/lighter-reference CXXFLAGS="-O3 -include $PWD/tests/glibc_rand.h"
cargo build --features cli --release --locked
python3 tests/upstream_conformance.py /tmp/lighter-reference/lighter target/release/lighter
```

`glibc_rand.h` gives other platforms the random numbers of Linux. It changes
nothing on Linux.

The check compares decompressed records and correction summaries across the sequential and parallel paths. It also checks output names (including a hidden gzip input), compares trusted-filter snapshots byte for byte (except the k-mer length and error rate that Rust appends), and loads each implementation's snapshot into the other. The unit tests include hash and legacy filter byte vectors generated from the pinned C++ headers. `tests/regressions.rs` covers LIGHTER-B001, B004, B013 and B014 (unknown bases), B006, B007 and B021 to B024 from the list, outputs that collide with inputs, loaded snapshots or each other, failing training sources, and extreme settings. Write errors are tested on macOS only.

During the 2026-12-29 audit, over a thousand random runs (k from 5 to 32, 1 to 6 threads, reads from k - 3 to 400 bases, repeats, FASTA and FASTQ, all correction options) were byte-identical to the patched reference.
