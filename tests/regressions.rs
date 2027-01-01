//! Upstream bugs and data-loss cases that the port must not bring back.
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use lighter::{
    run, run_in_memory, CorrectionConfig, Corrector, Options, Read, Summary, TrainingReads,
    MAX_BASES,
};

struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let path =
            std::env::temp_dir().join(format!("lighter-regression-{}-{name}", std::process::id()));
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn genome(length: usize) -> Vec<u8> {
    let mut state = 99_u64;
    (0..length)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 40) as usize % 4]
        })
        .collect()
}

/// Every window of the genome, `copies` times, all with quality I.
fn tiled(genome: &[u8], length: usize, copies: usize) -> Vec<Read> {
    (0..copies)
        .flat_map(|_| genome.windows(length).enumerate())
        .map(|(i, window)| Read::new(format!("@r{i}"), window, vec![b'I'; length]))
        .collect()
}

fn config(kmer_length: usize, genome_size: u64, alpha: f64) -> CorrectionConfig {
    let mut config = CorrectionConfig::new(kmer_length, genome_size);
    config.alpha = Some(alpha);
    config
}

fn write_fastq(path: &Path, reads: &[Read]) {
    let mut text = Vec::new();
    for read in reads {
        for line in [&read.id[..], &read.seq, b"+", &read.qual] {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    fs::write(path, text).unwrap();
}

#[test]
fn an_error_covered_by_every_kmer_is_corrected() {
    let genome = genome(1000);
    for threads in [1, 3] {
        let mut group = tiled(&genome, 50, 3);
        let mut wrong = genome[300..350].to_vec();
        wrong[25] = if wrong[25] == b'A' { b'C' } else { b'A' };
        group.push(Read::new("@wrong", wrong, vec![b'I'; 50]));
        let mut config = config(31, 1000, 0.2);
        config.threads = threads;
        run_in_memory(std::slice::from_mut(&mut group), &config).unwrap();
        let read = group.last().unwrap();
        assert_eq!(read.seq, &genome[300..350]);
        assert_eq!(read.correction, 1);
    }
}

#[test]
fn a_snapshot_must_fit_the_run() {
    let temp = TempDir::new("snapshot");
    let input = temp.0.join("x.fq");
    write_fastq(&input, &tiled(&genome(400), 60, 1));
    let options = |kmer_length, genome_size| Options {
        read_files: vec![input.clone()],
        kmer_length,
        genome_size,
        alpha: Some(0.2),
        output_directory: temp.0.clone(),
        ..Options::default()
    };
    let saved = temp.0.join("kmers");
    run(&Options {
        save_trusted_kmers: Some(saved.clone()),
        ..options(17, 400)
    })
    .unwrap();
    let load = |path: &Path, kmer_length, genome_size| {
        run(&Options {
            alpha: None,
            load_trusted_kmers: Some(path.to_path_buf()),
            ..options(kmer_length, genome_size)
        })
    };
    let expected = load(&saved, 17, 400).unwrap();
    // Of the 341 reads, 16 at the ends of the genome have a bad end.
    assert_eq!(expected.error_free_reads, 325);
    let error = load(&saved, 19, 400).unwrap_err();
    assert!(error.to_string().contains("k-mer length 17"), "{error}");
    for genome_size in (380..420).filter(|&size| size != 400) {
        assert!(load(&saved, 17, genome_size).is_err(), "{genome_size}");
    }
    // Versions up to 0.2.0 do not record the error rate.
    let mut contents = fs::read(&saved).unwrap();
    contents.truncate(contents.len() - 1);
    let old = temp.0.join("old");
    fs::write(&old, &contents).unwrap();
    assert_eq!(load(&old, 17, 400).unwrap(), expected);
    assert!(load(&old, 19, 400).is_err());
    // Upstream's files have no trailer.
    contents.truncate(contents.len() - 10);
    let upstream = temp.0.join("upstream");
    fs::write(&upstream, &contents).unwrap();
    assert_eq!(load(&upstream, 17, 400).unwrap(), expected);
    contents.push(0);
    fs::write(&upstream, &contents).unwrap();
    assert!(load(&upstream, 17, 400).is_err());
}

/// 30 copies of each window of a genome that is set too small, so that the first
/// filter is full, with errors of a low quality. `most` is the other quality.
fn many_errors(most: u8) -> Vec<Read> {
    let genome = genome(3000);
    let mut reads = tiled(&genome, 100, 4);
    for (i, read) in reads.iter_mut().enumerate() {
        read.qual.fill(most);
        if i % 3 == 0 {
            let position = i * 7 % 100;
            let base = &mut read.seq[position];
            *base = if *base == b'A' { b'C' } else { b'A' };
        }
    }
    reads
}

/// LIGHTER-B021: the raised threshold was the quality of every base.
#[test]
fn a_raised_quality_threshold_keeps_most_bases_good() {
    for threads in [1, 4] {
        let mut config = config(21, 1500, 0.05);
        config.threads = threads;
        let correct = |config: &CorrectionConfig| {
            let mut group = many_errors(b'I');
            let summary = run_in_memory(std::slice::from_mut(&mut group), config).unwrap();
            (group, summary)
        };
        let adjusted = correct(&config);
        assert!(adjusted.1.corrected_bases > 1000, "{:?}", adjusted.1);
        // The correction limit is still raised.
        config.max_correction = Some(5);
        assert_eq!(adjusted, correct(&config));
    }
}

/// LIGHTER-B022
#[test]
fn saving_and_loading_kmers_gives_the_result_of_one_run() {
    let temp = TempDir::new("adjusted");
    let input = temp.0.join("x.fq");
    // Close errors, which only the raised limit of 5 accepts.
    let mut reads = many_errors(b'I');
    for read in reads.iter_mut().skip(50).step_by(500) {
        for position in [40, 42, 44, 46, 48] {
            let base = &mut read.seq[position];
            *base = if *base == b'A' { b'C' } else { b'A' };
        }
    }
    write_fastq(&input, &reads);
    let saved = temp.0.join("kmers");
    let correct = |save, load: Option<&Path>, max_correction| {
        let summary = run(&Options {
            read_files: vec![input.clone()],
            kmer_length: 21,
            genome_size: 1500,
            alpha: Some(0.05),
            max_correction,
            output_directory: temp.0.clone(),
            save_trusted_kmers: save,
            load_trusted_kmers: load.map(Path::to_path_buf),
            ..Options::default()
        })
        .unwrap();
        (summary, fs::read(temp.0.join("x.cor.fq")).ok())
    };
    let expected = correct(None, None, None);
    let limited = correct(None, None, Some(4));
    assert_ne!(expected, limited);
    correct(Some(saved.clone()), None, None);
    assert_eq!(correct(None, Some(&saved), None), expected);
    assert_eq!(correct(None, Some(&saved), Some(4)), limited);
    // Without the last byte, as in older files, nothing is adjusted.
    let mut contents = fs::read(&saved).unwrap();
    assert_eq!(contents.pop(), Some(1));
    fs::write(&saved, contents).unwrap();
    assert_eq!(correct(None, Some(&saved), None), limited);
}

/// LIGHTER-B023
#[test]
fn reads_with_a_bad_end_are_not_error_free() {
    let genome = genome(1000);
    // The read goes on after the end of the genome, where no k-mer is trusted.
    let sequence = [&genome[955..], b"ACGTTGCAACGTACG"].concat();
    let count = |group: &[Read]| {
        group
            .iter()
            .filter(|read| (read.correction, read.bad_prefix, read.bad_suffix) == (0, 0, 0))
            .count() as u64
    };
    let mut group = tiled(&genome, 60, 3);
    group.push(Read::new("@end", sequence, vec![b'I'; 60]));
    let summary = run_in_memory(std::slice::from_mut(&mut group), &config(21, 1000, 0.2)).unwrap();
    let last = group.last().unwrap();
    assert!(last.correction == 0 && last.bad_suffix > 0, "{last:?}");
    assert_eq!(summary.error_free_reads, count(&group));
}

/// LIGHTER-B024: FASTA reads have no say in whether qualities are used.
#[test]
fn qualities_count_whatever_the_first_file_is() {
    let temp = TempDir::new("order");
    let genome = genome(1000);
    let (fasta, fastq) = (temp.0.join("a.fa"), temp.0.join("b.fq"));
    let mut text = Vec::new();
    for window in genome[..100].windows(50) {
        text.extend_from_slice(b">a\n");
        text.extend_from_slice(window);
        text.push(b'\n');
    }
    fs::write(&fasta, text).unwrap();
    // Every read over one position has a low quality there, so that its k-mers can
    // only be trusted if qualities are ignored.
    let mut reads = tiled(&genome, 50, 3);
    for (i, read) in reads.iter_mut().enumerate() {
        let start = i % 951;
        if (451..=500).contains(&start) {
            read.qual[500 - start] = b'!';
        }
        if start % 10 == 0 {
            read.qual[0] = b'#';
            read.qual[49] = b'#';
        }
    }
    write_fastq(&fastq, &reads);
    let bases: Vec<_> = genome[..100]
        .windows(50)
        .map(|window| Read::new(">a", window, ""))
        .collect();
    let correct = |ignore_quality| {
        let options = Options {
            read_files: vec![fasta.clone(), fastq.clone()],
            kmer_length: 21,
            genome_size: 1000,
            alpha: Some(0.2),
            ignore_quality,
            output_directory: temp.0.clone(),
            ..Options::default()
        };
        let summary = run(&options).unwrap();
        let mut groups = [bases.clone(), reads.clone()];
        let in_memory = run_in_memory(&mut groups, &CorrectionConfig::from(&options)).unwrap();
        assert_eq!(summary, in_memory);
        summary.error_free_reads
    };
    assert!(correct(false) < correct(true));
}

/// Hands out one record at a time.
struct SingleRecords<'a>(&'a [Read], usize);

impl TrainingReads for SingleRecords<'_> {
    type Record = Read;
    fn has_quality(&self) -> bool {
        true
    }
    fn rewind(&mut self) -> io::Result<()> {
        self.1 = 0;
        Ok(())
    }
    fn next_record(&mut self, record: &mut Read) -> io::Result<bool> {
        let Some(read) = self.0.get(self.1) else {
            return Ok(false);
        };
        record.clone_from(read);
        self.1 += 1;
        Ok(true)
    }
    fn training_batch(&mut self, batch: &mut Vec<Read>, _: usize) -> io::Result<(usize, usize)> {
        batch.resize_with(1, Read::default);
        Ok((self.next_record(&mut batch[0])?.into(), 0))
    }
}

/// The recommended alpha is 7 divided by the coverage, so low coverage exceeds 1.
#[test]
fn alpha_may_exceed_one() {
    let genome = genome(3000);
    let mut reads: Vec<_> = (0..90)
        .map(|i| Read::new(format!("@{i}"), &genome[i * 32..][..100], vec![b'I'; 100]))
        .collect();
    reads[40].seq[50] = b'N';
    for threads in [1, 4] {
        // The coverage is 3, so this is also the inferred value.
        let mut explicit = config(17, 3000, 7.0 / 3.0);
        explicit.threads = threads;
        let mut inferred = explicit.clone();
        inferred.alpha = None;
        let (mut first, mut second) = (reads.clone(), reads.clone());
        run_in_memory(std::slice::from_mut(&mut first), &explicit).unwrap();
        run_in_memory(std::slice::from_mut(&mut second), &inferred).unwrap();
        assert_eq!(first, second);
        assert_eq!(first[40].seq, &genome[40 * 32..][..100]);
    }
    for alpha in [0.0, -1.0, f64::INFINITY, f64::NAN] {
        assert!(run_in_memory(&mut [reads.clone()], &config(17, 3000, alpha)).is_err());
    }
}

#[test]
fn unknown_bases_do_not_count_towards_the_limit() {
    let genome = genome(1000);
    for unknown in *b"Nn.R" {
        let mut group = tiled(&genome, 100, 1);
        let mut read = genome[300..400].to_vec();
        for position in (40..58).step_by(3) {
            read[position] = unknown;
        }
        group.push(Read::new("@unknown", read, vec![b'I'; 100]));
        run_in_memory(std::slice::from_mut(&mut group), &config(17, 1000, 0.2)).unwrap();
        assert_eq!(group.last().unwrap().seq, &genome[300..400], "{unknown}");
    }
}

#[test]
fn ignored_qualities_do_not_choose_between_repairs() {
    // Two loci differ from the read in one base each, and every k-mer of the read
    // covers both positions. Either repair is equally good.
    let mut genome = genome(1000);
    let read = genome[500..540].to_vec();
    let copy = genome[400..650].to_vec();
    genome.extend(copy);
    let change = |base: &mut u8| *base = if *base == b'A' { b'C' } else { b'A' };
    change(&mut genome[515]);
    change(&mut genome[1000 + 100 + 25]);
    let repair = |worst: usize, ignore_quality: bool| {
        let mut group = tiled(&genome, 100, 2);
        let mut quality = vec![b'I'; 40];
        quality[worst] = b'#';
        group.push(Read::new("@tie", read.clone(), quality));
        let mut config = config(31, 1200, 0.2);
        config.ignore_quality = ignore_quality;
        run_in_memory(std::slice::from_mut(&mut group), &config).unwrap();
        let tie = group.pop().unwrap();
        assert_eq!(tie.correction, 1);
        tie.seq
    };
    assert_ne!(repair(15, false), repair(25, false));
    assert_eq!(repair(15, true), repair(25, true));
}

#[test]
fn extreme_settings_and_reads_do_not_panic() {
    let mut group = tiled(&genome(300), 60, 2);
    group.extend([
        Read::new("", "", ""),
        Read::new("a", "A", "I"),
        Read::new("b", vec![b'N'; MAX_BASES], vec![255; MAX_BASES]),
        Read::new("c", vec![200; 40], vec![b'!'; 40]),
    ]);
    for (kmer_length, max_correction, alpha) in [(1, i32::MAX, 1.0), (32, 1, 1e-300), (17, 0, 0.2)]
    {
        for threads in [1, 2, 5] {
            let mut config = config(kmer_length, 1, alpha);
            config.max_correction = Some(max_correction);
            config.threads = threads;
            config.allow_trimming = true;
            let mut group = group.clone();
            let summary = run_in_memory(std::slice::from_mut(&mut group), &config).unwrap();
            assert_eq!(summary.total_reads, group.len() as u64);
            assert!(group
                .iter()
                .all(|read| read.qual.is_empty() || read.qual.len() == read.seq.len()));
        }
    }
    let mut too_many = CorrectionConfig::new(21, 1000);
    too_many.threads = usize::MAX;
    assert!(run_in_memory(&mut [group.clone()], &too_many).is_err());
    let mut negative = CorrectionConfig::new(21, 1000);
    negative.max_correction = Some(-1);
    assert!(run_in_memory(&mut [group], &negative).is_err());
}

#[cfg(feature = "cli")]
#[test]
fn mistakes_on_the_command_line_are_errors() {
    let temp = TempDir::new("arguments");
    write_fastq(&temp.0.join("x.fq"), &tiled(&genome(400), 60, 1));
    let run = |arguments: &str| {
        let output = std::process::Command::new(env!("CARGO_BIN_EXE_lighter"))
            .current_dir(&temp.0)
            .args(["-r", "x.fq"])
            .args(arguments.split(' '))
            .output()
            .unwrap();
        (
            output.status.success(),
            String::from_utf8(output.stderr).unwrap(),
        )
    };
    for (arguments, message) in [
        ("-k 17 400 0.2 -newQual 30", "one quality character"),
        ("-k 17 400 0.2 -maxcor -1", "negative"),
        ("-k 17 400 0.2 -od -trim", "missing value after -od"),
        ("-k 17 400 0.2 -K 17 400", "only once"),
        ("-K 17 400 -K 19 400", "only once"),
    ] {
        let (success, error) = run(arguments);
        assert!(!success && error.contains(message), "{arguments}: {error}");
    }
    assert_eq!(fs::read_dir(&temp.0).unwrap().count(), 1);
    assert!(run("-k 17 400 0.2 -newQual I -maxcor 0 -trim -od ./-trim").0);
    assert!(temp.0.join("-trim/x.cor.fq").exists());
}

struct BadSource(usize);

impl TrainingReads for BadSource {
    type Record = Read;

    fn has_quality(&self) -> bool {
        false
    }
    fn rewind(&mut self) -> io::Result<()> {
        Ok(())
    }
    fn next_record(&mut self, record: &mut Read) -> io::Result<bool> {
        *record = Read::new("a", vec![b'A'; MAX_BASES + 1], "");
        Ok(true)
    }
    fn training_batch(
        &mut self,
        batch: &mut Vec<Read>,
        _capacity: usize,
    ) -> io::Result<(usize, usize)> {
        batch.clear();
        batch.push(Read::new("a", vec![b'A'; MAX_BASES + 1], ""));
        Ok((self.0, 0))
    }
}

#[test]
fn a_bad_training_source_is_an_error() {
    for (threads, used) in [(1, 1), (2, 1), (4, 2)] {
        let mut config = config(21, 1000, 0.1);
        config.threads = threads;
        assert!(Corrector::train(&mut BadSource(used), &config).is_err());
    }
}

#[test]
fn a_failed_training_source_is_not_read_again() {
    struct FailsOnce(bool);
    impl TrainingReads for FailsOnce {
        type Record = Read;
        fn has_quality(&self) -> bool {
            false
        }
        fn rewind(&mut self) -> io::Result<()> {
            Ok(())
        }
        fn next_record(&mut self, _: &mut Read) -> io::Result<bool> {
            unreachable!("several threads read batches")
        }
        fn training_batch(&mut self, _: &mut Vec<Read>, _: usize) -> io::Result<(usize, usize)> {
            assert!(!self.0, "read after an error");
            self.0 = true;
            Err(io::Error::other("broken"))
        }
    }
    let mut config = config(21, 1000, 0.1);
    config.ignore_quality = true;
    config.threads = 4;
    let error = Corrector::train(&mut FailsOnce(false), &config)
        .err()
        .unwrap();
    assert_eq!(error.to_string(), "broken");
}

/// On macOS, opening /dev/stdout gives the caller's own file. (On Linux it opens
/// the file anew and empties it, for upstream too.)
#[cfg(all(target_os = "macos", feature = "cli"))]
#[test]
fn kmers_appended_through_stdout_keep_earlier_contents() {
    let temp = TempDir::new("stdout");
    write_fastq(&temp.0.join("x.fq"), &tiled(&genome(400), 60, 1));
    let log = temp.0.join("log");
    fs::write(&log, "before").unwrap();
    let status = std::process::Command::new(env!("CARGO_BIN_EXE_lighter"))
        .current_dir(&temp.0)
        .args(["-r", "x.fq", "-k", "17", "400", "0.2"])
        .args(["-saveTrustedKmers", "/dev/stdout"])
        .stdout(fs::OpenOptions::new().append(true).open(&log).unwrap())
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap();
    assert!(status.success());
    let contents = fs::read(&log).unwrap();
    assert!(contents.starts_with(b"before") && contents.len() > 1000);
}

/// Small outputs fail when they are closed, large ones while they are written.
#[cfg(all(target_os = "macos", feature = "cli"))]
#[test]
fn failed_writes_are_reported() {
    let temp = TempDir::new("pipe");
    std::os::unix::fs::symlink("/dev/stdout", temp.0.join("x.cor.fq")).unwrap();
    for (copies, threads) in [(1, "1"), (1, "4"), (40, "1"), (40, "4")] {
        write_fastq(&temp.0.join("x.fq"), &tiled(&genome(400), 60, copies));
        let mut child = std::process::Command::new(env!("CARGO_BIN_EXE_lighter"))
            .current_dir(&temp.0)
            .args(["-r", "x.fq", "-k", "17", "400", "0.2", "-t", threads])
            .stdout(std::process::Stdio::piped())
            .stderr(std::process::Stdio::null())
            .spawn()
            .unwrap();
        // Close the reading end long before training is over.
        drop(child.stdout.take());
        assert_eq!(child.wait().unwrap().code(), Some(1), "{copies} {threads}");
    }
}

#[test]
fn hopeless_coverage_is_reported() {
    let group = tiled(&genome(500), 100, 1);
    let mut source = SingleRecords(&group, 0);
    let good = Corrector::train(&mut source, &config(21, 500, 0.1)).unwrap();
    assert!(!good.nothing_trusted());
    let hopeless = Corrector::train(&mut source, &config(21, 500, 0.9)).unwrap();
    assert!(hopeless.nothing_trusted());
}

#[test]
fn outputs_never_replace_inputs_or_each_other() {
    let temp = TempDir::new("collisions");
    let reads = tiled(&genome(400), 60, 1);
    for name in ["a", "b", "out"] {
        fs::create_dir_all(temp.0.join(name)).unwrap();
    }
    let input = temp.0.join("a/x.fq");
    write_fastq(&input, &reads);
    write_fastq(&temp.0.join("b/x.fq"), &reads);
    write_fastq(&temp.0.join("a/x.cor.fq"), &reads);
    fs::hard_link(&input, temp.0.join("out/x.cor.fq")).unwrap();
    // Two outputs that are one file.
    write_fastq(&temp.0.join("b/y.fq"), &reads);
    fs::create_dir_all(temp.0.join("linked")).unwrap();
    fs::write(temp.0.join("linked/x.cor.fq"), "").unwrap();
    fs::hard_link(
        temp.0.join("linked/x.cor.fq"),
        temp.0.join("linked/y.cor.fq"),
    )
    .unwrap();
    let original = fs::read(&input).unwrap();

    let attempt = |files: &[&str], output: &str, save: Option<&str>| {
        run(&Options {
            read_files: files.iter().map(|file| temp.0.join(file)).collect(),
            kmer_length: 17,
            genome_size: 400,
            alpha: Some(0.2),
            output_directory: temp.0.join(output),
            save_trusted_kmers: save.map(|file| temp.0.join(file)),
            ..Options::default()
        })
    };
    for (files, output, save) in [
        (&["a/x.fq", "b/x.fq"][..], "new", None),
        (&["a/x.fq", "a/x.cor.fq"], "a", None),
        (&["a/x.fq"], "out", None),
        (&["b/x.fq", "b/y.fq"], "linked", None),
        (&["a/x.fq"], "new", Some("a/x.fq")),
    ] {
        let error = attempt(files, output, save).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput, "{error}");
        assert_eq!(fs::read(&input).unwrap(), original);
        assert_eq!(fs::read(temp.0.join("a/x.cor.fq")).unwrap(), original);
    }

    // The first bad record is named, whichever thread meets it.
    fs::write(temp.0.join("b/broken.fq"), b"@a\nACGT\n+\nIIII\n@b\nAC\n").unwrap();
    for (threads, files) in [
        (1, ["b/x.fq", "b/broken.fq"]),
        (4, ["b/broken.fq", "b/x.fq"]),
    ] {
        let error = run(&Options {
            read_files: files.iter().map(|file| temp.0.join(file)).collect(),
            kmer_length: 17,
            genome_size: 400,
            alpha: Some(0.2),
            output_directory: temp.0.join("failed"),
            threads,
            ..Options::default()
        })
        .unwrap_err();
        assert!(error.to_string().contains("record 2"), "{error}");
    }

    // Saving kmers, or failing to load them, keeps earlier corrected reads.
    attempt(&["b/x.fq"], "good", None).unwrap();
    let corrected = temp.0.join("good/x.cor.fq");
    let expected = fs::read(&corrected).unwrap();
    assert!(!expected.is_empty());
    let summary = attempt(&["b/x.fq"], "good", Some("kmers")).unwrap();
    assert_eq!(summary, Summary::default());
    let load = |file: &str, genome_size| {
        run(&Options {
            read_files: vec![temp.0.join("b/x.fq")],
            kmer_length: 17,
            genome_size,
            output_directory: temp.0.join("good"),
            load_trusted_kmers: Some(temp.0.join(file)),
            ..Options::default()
        })
    };
    assert!(load("missing", 400).is_err());
    assert!(load("kmers", 300).is_err());
    assert!(load("kmers", 500).is_err());
    // Nor may the loaded file itself be an output.
    fs::copy(temp.0.join("kmers"), temp.0.join("snapshot")).unwrap();
    fs::create_dir_all(temp.0.join("loaded")).unwrap();
    fs::hard_link(temp.0.join("snapshot"), temp.0.join("loaded/x.cor.fq")).unwrap();
    let error = run(&Options {
        read_files: vec![temp.0.join("b/x.fq")],
        kmer_length: 17,
        genome_size: 400,
        output_directory: temp.0.join("loaded"),
        load_trusted_kmers: Some(temp.0.join("snapshot")),
        ..Options::default()
    })
    .unwrap_err();
    assert_eq!(error.kind(), io::ErrorKind::InvalidInput, "{error}");
    assert_eq!(
        fs::read(temp.0.join("snapshot")).unwrap(),
        fs::read(temp.0.join("kmers")).unwrap()
    );
    assert_eq!(fs::read(&corrected).unwrap(), expected);
    // A shorter result leaves nothing of a longer old file behind.
    fs::write(&corrected, vec![b'x'; expected.len() * 2]).unwrap();
    load("kmers", 400).unwrap();
    assert_eq!(fs::read(&corrected).unwrap(), expected);
}
