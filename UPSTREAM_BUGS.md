# Bugs found in upstream Lighter

- Format: 1
- Upstream: Lighter 1.1.3, commit d8621db12352895662404b38a4b61862eaf60f6a
- Audited: 2026-12-29, unknown rounds
- Not covered: unknown

Lighter is at [`d8621db`](https://github.com/mourisl/Lighter/tree/d8621db12352895662404b38a4b61862eaf60f6a);
the newer [`517e187`](https://github.com/mourisl/Lighter/commit/517e187) only
changes the README. The bugs turned up while auditing the Rust translation, which
does not reproduce them unless `Port` says so. `tests/upstream-fixes.patch` holds the C++
fixes for the bugs that say so. Rust output is compared with the patched program.

Differences that are not upstream bugs are in [DEVIATIONS.md](DEVIATIONS.md), and choices to revisit and limits of the
method in [DECISIONS.md](DECISIONS.md).

## Wrong results on valid input

### LIGHTER-B001: A repaired read is written unrepaired and counted as error-free
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ErrorCorrection.cpp:300-311,344, ErrorCorrection
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U1

When no k-mer of a read is trusted, `CreateAnchor` looks for one substitution that makes some trusted. If it makes
all of them trusted, the function returns 0 before applying the substitution.
This needs an error that every k-mer covers, so a read, or a retried bad end,
shorter than two k-mers. With 50-base reads, k = 31 and 0.5% errors it left
about 1,400 errors instead of 400 in a simulated 20 kb genome at 60x.

A read of exactly k bases now needs only one trusted k-mer to be repaired, so
a Bloom filter false positive can change unrelated reads of that length (0.75%
of random 31-base reads in a test).

Fixed for the comparison in `tests/upstream-fixes.patch`.

### LIGHTER-B002: FASTA after FASTQ uses the previous file's qualities
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: Reads.h:192, Reads::Next
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U3

`Next` does not clear `qual`, so with one thread FASTA reads are corrected with the
last FASTQ read's qualities. The threshold estimate counts that string once per
FASTA read, with any number of threads. This can help by accident: D1 in
[DECISIONS.md](DECISIONS.md) has the cost of the fix.

Fixed for the comparison in `tests/upstream-fixes.patch`.

### LIGHTER-B003: Bad ends of FASTA reads are retried with uninitialised qualities
- Type: uninitialized (CWE-457)
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ErrorCorrection.cpp:1145
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U4

The call passes `qual + offset`, but only `qual[0]` is
cleared. The output depends on what the memory held.

Fixed for the comparison in `tests/upstream-fixes.patch`.

### LIGHTER-B004: `-noQual` still uses qualities
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ErrorCorrection.cpp:163, CreateAnchor
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U5

They are used to choose between equally good anchors.

Fixed for the comparison in `tests/upstream-fixes.patch`.

### LIGHTER-B005: The last run of trusted k-mers is not marked when it reaches the end of the read
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ErrorCorrection.cpp:260-276, ErrorCorrection
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U6

A read may then get one correction
more than `-maxcor` allows. Seen only with very low `-maxcor`.

Fixed for the comparison in `tests/upstream-fixes.patch`.

### LIGHTER-B006: `-loadTrustedKmers` accepts a file made with another k-mer length
- Type: validation
- Effect: wrong-result
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: main.cpp:543-548
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U23

It then corrupts most reads, without a warning. Rust appends the length to the
files it saves, which C++ ignores, and refuses a different one. For files from
C++ it logs that the length is unknown.

### LIGHTER-B007: Mistakes on the command line pass without a word
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: main.cpp:323-445
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U24

`-newQual 30`
sets quality `3`, a negative `-maxcor` stops most corrections, a second `-K`
replaces the first, `-od -trim` writes to a directory named `-trim`, and
malformed numbers are read as far as they go. Rust reports an error for each,
and for a thread count, k-mer length or alpha of 0.

## Lost or damaged files

### LIGHTER-B008: Inputs with the same name overwrite each other's output
- Type: validation
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: Reads.h:36-72,105-156, GetFileName and AddReadFile
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U7

For example
`-r a/reads.fq -r b/reads.fq`, or `x.fq` with `x.fastq`. Rust reports an error.

### LIGHTER-B009: An output can replace an input
- Type: validation
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: Reads.h:153-154, AddReadFile
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U8

For example `-r x.fq -r x.cor.fq -od .`,
or `-saveTrustedKmers` naming an input. Rust reports an error, also for hard
links and for names that differ only in case on case-insensitive file systems.

### LIGHTER-B010: `-saveTrustedKmers` empties existing corrected reads in the output directory
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: main.cpp:447-455; Reads.h:154, AddReadFile
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U9

It writes no reads itself. Rust does not open them. It also leaves
existing outputs alone until training has succeeded. With `-loadTrustedKmers`
there is no training, so a malformed record can still be found after the output
was emptied.

## Undefined behaviour

### LIGHTER-B011: Long records overflow the buffer in `File::Printf`
- Type: memory (CWE-121)
- Effect: memory-write
- Trigger: rare-valid-input
- Input: user
- Severity: high
- Security: possible
- Evidence: read
- Location: File.h:130, File::Printf
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U10

Records over about 1,020 bytes (header plus sequence) overflow the
buffer (`vsprintf` into 1,024 bytes) and abort the program.

### LIGHTER-B012: Reads shorter than k are read past their end when storing trusted k-mers
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: GetKmers.cpp:303, StoreKmers_Thread
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U11

Fixed for the comparison in `tests/upstream-fixes.patch`.

### LIGHTER-B013: Lowercase bases, `.`, `*` and carriage returns index `nucToNum` out of bounds
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: KmerCode.h:67
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U12

The carriage returns are those of CRLF files. In Rust all of these are unknown bases, like `N`, and
CR is removed with the line break.

### LIGHTER-B014: Repairing unknown letters other than `N` counts towards `-maxcor`
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ErrorCorrection.cpp:965, ErrorCorrection
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U12

Unknown letters such as `R` are not
out of bounds, unlike those of LIGHTER-B013, but upstream counts repairing them towards `-maxcor`, which it
does not for `N`. Rust counts neither.

Fixed for the comparison in `tests/upstream-fixes.patch`.

### LIGHTER-B015: Headers over 510 characters are split and the rest of the file is misread
- Type: validation
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: utils.h:8; Reads.h:180-260, Next and NextWithBuffer
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U13

Rust has no header limit.

### LIGHTER-B016: Truncated files and records with the wrong number of lines reuse the previous record's buffers
- Type: error-handling
- Effect: wrong-result
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: Reads.h:180-260, Next and NextWithBuffer
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U14

The results of `Gets` are not checked. Rust reports the file and record number. Truncated gzip files and data after
the last gzip member are also errors in Rust, whereas upstream stops reading quietly, as zlib does, which could hide
lost reads (D2 and D3 in [DECISIONS.md](DECISIONS.md)).

### LIGHTER-B017: With alpha = 1 the threshold is never set
- Type: numeric
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: main.cpp:646
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U15

The binomial sum is NaN and `threshold` is never set. Rust treats it as "trust nothing".

### LIGHTER-B018: Bloom filter lookups run without the lock during parallel inserts
- Type: concurrency (CWE-362)
- Effect: none
- Trigger: option
- Input: local
- Severity: low
- Security: no
- Evidence: read
- Location: bloom_filter.hpp
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U16

The element counter is not atomic either. Rust uses atomic words.

### LIGHTER-B019: `KmerCode` remembers only one unknown base per window
- Type: logic
- Effect: none
- Trigger: rare-valid-input
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: KmerCode.h:77-96, ShiftRight and Prepend
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U17

It can call a window
with several valid after `ShiftRight` or `Prepend`. Rust tracks all of them. We
found no input where this changes the output.

### LIGHTER-B020: `-maxcor 2147483647` overflows an `int`
- Type: integer (CWE-190)
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: ErrorCorrection.cpp:981, ErrorCorrection
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U33

Fewer reads are corrected than with 2147483646. Rust does not overflow.

## Reproduced on purpose

### LIGHTER-B021: The automatic quality adjustment can turn off all correction
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: main.cpp:669-674
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U2

When the first filter's false-positive rate is above 0.1,
the bad-quality threshold is raised by one. If most bases share one quality
(binned or constant qualities) the new threshold can be that quality. Then every
base is bad, no k-mer is trusted, and every read is unfixable.

Rust keeps the threshold if more than half of the bases in the first 1,000,000 reads would be
bad after raising it, and says so in the log. `-maxcor` is still raised. Otherwise the adjustment is that of upstream.
See D11 in [DECISIONS.md](DECISIONS.md).

### LIGHTER-B022: `-loadTrustedKmers` does not repeat the adjustments for high error rates
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: main.cpp:549-724
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U18

The `-maxcor` and quality adjustments made for high error rates are not repeated, so saving and then loading can give fewer
corrections than one run. The snapshot does not hold the values. The log of the saving run shows them.

Rust adds one byte to the snapshot that tells whether the error rate was high (LIGHTER-D006), and then makes the same
adjustments when loading, unless `-maxcor` is given. C++ ignores the byte. Files from C++ and from Rust up to 0.2.0 do not
have it. They still load, without adjustments and with a warning that these are unknown.

### LIGHTER-B023: Reads with only a bad or trimmed end count as "error-free" in the summary
- Type: logic
- Effect: cosmetic
- Trigger: default
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: main.cpp:214-229, UpdateSummary
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U19

The read headers are right.

Rust counts a read as error-free only if nothing is added to its header. The average number of corrections for reads with
errors changes with it. The corrected reads are the same.

### LIGHTER-B024: Whether qualities set a threshold depends on the first `-r` file
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: main.cpp:154, GetBadQuality; Reads.h:163, HasQuality
- Upstream: found in d8621db12352; latest checked: 517e187 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U21

If it is FASTA, "No quality score used" also applies to later FASTQ files.

Rust takes the threshold from the reads that have qualities, whatever the order of the files. There is still one
threshold for all files (U29 in [DECISIONS.md](DECISIONS.md)).
