# Deviations from upstream Lighter

- Format: 1
- Upstream: Lighter 1.1.3, commit d8621db12352895662404b38a4b61862eaf60f6a
- Audited: 2026-12-29, unknown rounds
- Not covered: unknown

Intended differences that are not due to upstream bugs; those are in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md). Old IDs refer to
[DECISIONS.md](DECISIONS.md), which has the alternatives.

### LIGHTER-D001: Blank lines and records without bases are accepted
- Reason: safety
- Output: content
- Upstream: takes whatever the lines hold as the next record
- Here: skips blank lines between records, and passes records with no bases through unchanged
- Old ID: D2

Otherwise malformed records are errors (LIGHTER-B016). In FASTA, a header without a
sequence line takes the next header as its bases, as upstream does. Both lines
are written unchanged, but are counted as one read.

### LIGHTER-D002: Reads over 1022 bases are rejected
- Reason: unsupported
- Output: content
- Upstream: its buffers cannot hold them
- Here: an error
- Old ID: D4

The arrays and sampling patterns are sized for this.

### LIGHTER-D003: Sampling uses glibc's `rand` sequence on every platform
- Reason: determinism
- Output: content
- Upstream: uses `rand` of the C library
- Here: the same sequence everywhere, so that results do not depend on the C library
- Old ID: D8

They are the same as upstream's on Linux, and for any thread count above one.
One thread samples differently, as in upstream.

### LIGHTER-D004: `-zlib 1`, the default, uses level 2 of zlib-rs
- Reason: performance
- Output: formatting
- Upstream: level 1 of zlib
- Here: level 2 of zlib-rs, which gives files of a similar size
- Old ID: D13

Its level 1 made files
about 40-55% larger than upstream's, and saved at most about 10% of the CPU time. The decompressed reads are the same.

### LIGHTER-D005: Warning when no k-mer is trusted
- Reason: feature
- Output: none
- Upstream: no warning
- Here: a warning, and `Corrector::nothing_trusted` for library users
- Old ID: U20

This is a limit of the method (U20 in [DECISIONS.md](DECISIONS.md)). In upstream it also happens with LIGHTER-B021.

### LIGHTER-D006: Saved trusted k-mers end with the k-mer length and whether the error rate was high
- Reason: feature
- Output: formatting
- Upstream: does not store them, and ignores them when loading
- Here: appended to the file; the length is checked when loading, and the error rate decides on adjustments

See LIGHTER-B006 and LIGHTER-B022. Rust up to 0.2.0 does not accept files with the second value.
