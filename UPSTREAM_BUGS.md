# Bugs found in upstream Lighter

These bugs are in Lighter v1.1.3
([`d8621db`](https://github.com/mourisl/Lighter/tree/d8621db12352895662404b38a4b61862eaf60f6a);
the newer [`517e187`](https://github.com/mourisl/Lighter/commit/517e187) only
changes the README). They turned up while auditing the Rust translation, which
does not reproduce them unless noted. `tests/upstream-fixes.patch` holds the C++
fixes for the bugs marked **P**. Rust output is compared with the patched program.

## Wrong results on valid input

- **U1 (P). A repaired read is written unrepaired and counted as error-free.**
  `ErrorCorrection.cpp:300-311` and `344`. When no k-mer of a read is trusted,
  `CreateAnchor` looks for one substitution that makes some trusted. If it makes
  all of them trusted, the function returns 0 before applying the substitution.
  This needs an error that every k-mer covers, so a read, or a retried bad end,
  shorter than two k-mers. With 50-base reads, k = 31 and 0.5% errors it left
  about 1,400 errors instead of 400 in a simulated 20 kb genome at 60x.
  A read of exactly k bases now needs only one trusted k-mer to be repaired, so
  a Bloom filter false positive can change unrelated reads of that length (0.75%
  of random 31-base reads in a test).
- **U3 (P). FASTA after FASTQ uses the previous file's qualities.** `Reads.h:192`
  does not clear `qual`, so with one thread FASTA reads are corrected with the
  last FASTQ read's qualities. The threshold estimate counts that string once per
  FASTA read, with any number of threads. This can help by accident: D1 in
  `DECISIONS.md` has the cost of the fix.
- **U4 (P). Bad ends of FASTA reads are retried with uninitialised qualities.**
  `ErrorCorrection.cpp:1145` passes `qual + offset`, but only `qual[0]` is
  cleared. The output depends on what the memory held.
- **U5 (P). `-noQual` still uses qualities** to choose between equally good
  anchors (`ErrorCorrection.cpp:163`).
- **U6 (P). The last run of trusted k-mers is not marked** when it reaches the end
  of the read (`ErrorCorrection.cpp:260-276`). A read may then get one correction
  more than `-maxcor` allows. Seen only with very low `-maxcor`.
- **U23.** `-loadTrustedKmers` accepts a file made with another k-mer length and
  then corrupts most reads, without a warning. Rust appends the length to the
  files it saves, which C++ ignores, and refuses a different one. For files from
  C++ it logs that the length is unknown.
- **U24.** Some mistakes on the command line pass without a word: `-newQual 30`
  sets quality `3`, a negative `-maxcor` stops most corrections, a second `-K`
  replaces the first, `-od -trim` writes to a directory named `-trim`, and
  malformed numbers are read as far as they go. Rust reports an error for each,
  and for a thread count, k-mer length or alpha of 0.

## Lost or damaged files

- **U7. Inputs with the same name overwrite each other's output**, for example
  `-r a/reads.fq -r b/reads.fq`, or `x.fq` with `x.fastq`. Rust reports an error.
- **U8. An output can replace an input**, for example `-r x.fq -r x.cor.fq -od .`,
  or `-saveTrustedKmers` naming an input. Rust reports an error, also for hard
  links and for names that differ only in case on case-insensitive file systems.
- **U9. `-saveTrustedKmers` empties existing corrected reads** in the output
  directory, although it writes none. Rust does not open them. It also leaves
  existing outputs alone until training has succeeded. With `-loadTrustedKmers`
  there is no training, so a malformed record can still be found after the output
  was emptied.

## Undefined behaviour

- **U10.** Records over about 1,020 bytes (header plus sequence) overflow the
  buffer in `File::Printf` (`File.h:130`) and abort the program.
- **U11 (P).** Reads shorter than k are read past their end when storing trusted
  k-mers (`GetKmers.cpp:303`).
- **U12 (P for the limit).** Lowercase bases, `.`, `*`, and the CR of CRLF files index `nucToNum`
  out of bounds (`KmerCode.h:67`). In Rust they are unknown bases, like `N`, and
  CR is removed with the line break. Other unknown letters, such as `R`, are not
  out of bounds, but upstream counts repairing them towards `-maxcor`, which it
  does not for `N` (`ErrorCorrection.cpp:965`). Rust counts neither.
- **U13.** Headers over 510 characters are split and the rest of the file is
  misread. Rust has no header limit.
- **U14.** Truncated files and records with the wrong number of lines reuse the
  previous record's buffers. Rust reports the file and record number.
- **U15.** With alpha = 1 the binomial sum is NaN and `threshold` is never set
  (`main.cpp:646`). Rust treats it as "trust nothing".
- **U16.** Bloom filter lookups run without the lock during parallel inserts, and
  the element counter is not atomic (`bloom_filter.hpp`). Rust uses atomic words.
- **U17.** `KmerCode` remembers one unknown base per window and can call a window
  with several valid after `ShiftRight` or `Prepend`. Rust tracks all of them. We
  found no input where this changes the output.
- **U33.** `-maxcor 2147483647` overflows an `int` at `ErrorCorrection.cpp:981`, so
  fewer reads are corrected than with 2147483646. Rust does not overflow.

## Reproduced on purpose

- **U2. The automatic quality adjustment can turn off all correction.**
  `main.cpp:669-674`. When the first filter's false-positive rate is above 0.1,
  the bad-quality threshold is raised by one. If most bases share one quality
  (binned or constant qualities) the new threshold can be that quality. Then every
  base is bad, no k-mer is trusted, and every read is unfixable. Rust adds a
  warning (U20). Setting `-maxcor` turns the adjustment off.
- **U18.** `-loadTrustedKmers` does not repeat the `-maxcor` and quality
  adjustment made for high error rates, so saving and then loading can give fewer
  corrections than one run. The snapshot does not hold the values, and those from
  C++ could not have them. The log of the saving run shows them.
- **U19.** Reads whose only problem is a bad or trimmed end count as "error-free"
  in the summary. The read headers are right.
- **U20.** Coverage of about 5-13x, a high alpha, a genome size set too small, or
  reads not much longer than a k-mer can leave no k-mer trusted. This follows from the method. Rust adds a
  warning, and `Corrector::nothing_trusted` for library users.
- **U21.** Whether qualities set a threshold depends on the first `-r` file. If it
  is FASTA, "No quality score used" also applies to later FASTQ files.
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
Rust keeps these consequences for other data, which are no coding errors:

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
