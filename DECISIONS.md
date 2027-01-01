# Decisions to revisit

Choices made while hardening lighter-fastq-rs where another choice was reasonable. Bugs
in upstream Lighter are in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md), and intended differences
in [DEVIATIONS.md](DEVIATIONS.md).

## 2026-12-29

- **D1**: Fixing LIGHTER-B001 to B005, B013 and B014 changes the output for some valid
  input.
  *Alternative:* match upstream byte for byte. *Why:* they are bugs, not
  heuristics, and the patched C++ program still gives a byte-exact reference,
  except for alpha = 1 (LIGHTER-B017). *Cost:* a bug can help by accident, so on some data
  Rust leaves more errors than upstream: up to 37% more in simulated runs that mix
  FASTA and FASTQ (LIGHTER-B002). The sampling and trust rules
  are heuristics, not bugs, and are those of upstream (see the limits below).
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
- **D11**: The automatic quality adjustment is that of upstream, unless it would make more
  than half of the bases bad. That could turn off all correction (LIGHTER-B021). Half is
  our choice: it means that one quality is that of most bases, as with binned or constant
  qualities. *Alternative:* choose the trusted k-mers with the
  original threshold. *Why not:* it is a deliberate step of the method, and this
  is a translation. In simulations the alternative left fewer errors overall
  (672,000 instead of 1,156,000), but more in some cases.
- **D12**: A failed run leaves its new, empty output files, as upstream does.
  *Alternative:* remove them. *Why not:* a second run may have opened them.
- **D13**: `-zlib 1`, the default, uses level 2 of zlib-rs. Its level 1 made files
  about 40-55% larger than upstream's, and saved at most about 10% of the CPU time.

## Limits kept from upstream

These follow from the method or from how the program is used, and are no coding errors. Rust does
the same. The numbers are those of an earlier bug list.

- **U20.** Coverage of about 5-13x, a high alpha, a genome size set too small, or
  reads not much longer than a k-mer can leave no k-mer trusted. This follows from the method. Rust adds a
  warning, and `Corrector::nothing_trusted` for library users.
- **U22.** Two runs at the same time that write the same output file can mix their
  records, and both report success. Rust does not detect this either, because
  portable file locking is not worth it here. Use one output directory per run.
- **U26.** With a k too short for the genome, or a genome size set far too small,
  almost any k-mer is trusted, or none (U20). Errors then remain, and correct
  bases can be changed: at k = 10 and 1 Mb a simulation ended with more errors
  than it began with. This follows from the method.
- **U28.** A false positive of the Bloom filter can make a wrong base near the end
  of a read look right. As all copies of a read are treated alike, a whole
  amplicon can get the same wrong base (1 of 4,000-25,000 in simulations). This
  follows from the method, and Rust does the same.
- **U29.** The quality threshold comes from the first 1,000,000 reads of the run.
  If their qualities are constant and high (such as converted FASTA) and a later
  file has lower, binned ones, every base of that file counts as bad. Its reads
  add no trusted k-mers, so more errors stay unless the other files cover the
  genome well. Rust does the same, since looking at all files would change the
  output for ordinary pairs. Run such files separately.

Lighter assumes reads that start at random places in a genome of even coverage.
Rust keeps these consequences for other data:

- **U30.** If all reads start at the same place (amplicons), the outer 2-4 bases
  are never trusted. Errors there stay, and `-trim` removes those at the end of
  every read, also of correct ones.
- **U31.** Real differences that few reads support are treated as errors. In a
  simulated amplicon at 20,000x, a variant in 2% of the reads was erased, and one
  in 10% survived. Do not correct reads to look for rare variants.
- **U32.** If a small part of the genome supplies most of the sequenced bases, such
  as a plasmid with very many copies, most errors in the rest can stay.
- **U25.** With several threads, the sampled positions are a hash of the record, so
  exact copies of a record (header and all) are sampled as one. With one thread
  they are sampled separately. This can leave fewer errors than with one thread, or
  more, as in amplicons without distinct headers.
- **U27.** With several threads there are 65,536 sampling patterns. At a rate below
  about 1e-4 (70,000x coverage), some positions in a read are in none of them.
