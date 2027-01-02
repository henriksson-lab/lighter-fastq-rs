# lighter-fastq-rs

A Rust translation of [Lighter v1.1.3](https://github.com/mourisl/Lighter/tree/d8621db12352895662404b38a4b61862eaf60f6a)
(`d8621db`; upstream has only changed its README since) for correcting sequencing reads using sampled k-mers and Bloom
filters. The package provides the `lighter` executable and library.

* Unreleased: fixed four more bugs of upstream (LIGHTER-B021 to B024 in the [list](UPSTREAM_BUGS.md)). Output differs for reads with binned or constant qualities and a high error rate, if the first of several files is FASTA, and after `-loadTrustedKmers`. Fewer reads count as error-free in the summary.
* 2026-12-29: 0.2.0: Audit rounds fixed bugs, panics and ways to lose files, including bugs inherited from upstream ([list](UPSTREAM_BUGS.md)), so output can differ from C++ for some reads. Lower memory use. API change: only the root-level API is public (choices to revisit are in [DECISIONS.md](DECISIONS.md)).
* 2026-12-13 — Moved out of the Shovill workspace into a standalone Cargo package.

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## Build and run

```sh
cargo build --features cli --release --locked
target/release/lighter -r R1.fq.gz -r R2.fq.gz -K 32 5000000 -t 4 -maxcor 1 -od corrected
```

For file-based workflows in Rust, call `lighter::run(&Options)`.

Reads of more than 1022 bases are rejected (LIGHTER-D002).

Bases must be upper case: lower case counts as unknown, like `N`. Load trusted k-mers with the genome size and k-mer length they were saved with.

## In-memory reads

`run_in_memory` accepts one vector per input library file. Put paired mates in separate vectors and keep them in the same order. Supply sequence, header, and Phred ASCII quality bytes without line terminators. Use an empty quality vector for FASTA. The header marker is optional.

```rust
use lighter::{run_in_memory, CorrectionConfig, Read, Summary};

fn correct(mate1: Vec<Read>, mate2: Vec<Read>, genome_size: u64)
    -> std::io::Result<([Vec<Read>; 2], Summary)>
{
    let mut groups = [mate1, mate2];
    let mut config = CorrectionConfig::new(32, genome_size);
    config.threads = 4;
    config.max_correction = Some(1);
    let summary = run_in_memory(&mut groups, &config)?;
    Ok((groups, summary))
}
```

Construct records with `Read::new(id, sequence, quality)`. Training borrows the input bytes. Correction updates sequences, qualities, and per-read metadata in place. Input order is preserved within each group. Low coverage, or reads not much longer than a k-mer, can leave every read unfixable; `Corrector::nothing_trusted` reports this. Enabling `discard` removes unfixable reads independently from each group and can break pairing.

## Verification

[Tests and upstream comparisons](VERIFICATION.md)

## Citing

> Song L, Florea L, and Langmead B. Lighter: Fast and memory-efficient
> sequencing error correction without counting. *Genome Biology* 15, 509 (2014).
> [doi.org/10.1186/s13059-014-0509-9](https://doi.org/10.1186/s13059-014-0509-9)

When using the Rust port, also cite its repository and the release or Git
commit you ran. [lighter-fastq-rs repository](https://github.com/henriksson-lab/lighter-fastq-rs)

## License

See the upstream [LICENSE](LICENSE) and [NOTICE](NOTICE).
