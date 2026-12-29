//! Port of Reads.h.
use std::collections::HashSet;
use std::ffi::OsStr;
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use crate::file::File;
use crate::utils::MAX_READ_LENGTH;

const MAX_READ_FILE: usize = 100;

/// The longest supported read. Upstream reads lines into 1024-byte buffers that
/// also hold the line break and a terminator.
pub const MAX_BASES: usize = MAX_READ_LENGTH - 2;

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

/// Identifies a file whatever its path. `None` if the platform offers no identity
/// or the file is a pipe or device, which cannot be probed or damaged.
#[cfg(unix)]
type FileId = (u64, u64);
#[cfg(windows)]
type FileId = same_file::Handle;
#[cfg(not(any(unix, windows)))]
type FileId = ();

/// This must not open the file: that would hang or disturb a named pipe.
#[cfg(unix)]
fn path_id(path: &Path) -> io::Result<Option<FileId>> {
    match fs::metadata(path) {
        Ok(metadata) => Ok(metadata_id(&metadata)),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(None),
        // EBADF. macOS sometimes returns it for a valid /dev/stdout while other
        // processes use theirs.
        Err(error) if error.raw_os_error() == Some(9) => Ok(None),
        Err(error) => Err(with_path(path, error)),
    }
}

#[cfg(unix)]
fn metadata_id(metadata: &fs::Metadata) -> Option<FileId> {
    use std::os::unix::fs::MetadataExt;
    metadata.is_file().then(|| (metadata.dev(), metadata.ino()))
}

#[cfg(unix)]
fn file_id(file: &fs::File) -> io::Result<Option<FileId>> {
    Ok(metadata_id(&file.metadata()?))
}

#[cfg(windows)]
fn path_id(path: &Path) -> io::Result<Option<FileId>> {
    match fs::metadata(path) {
        Ok(metadata) if metadata.is_file() => same_file::Handle::from_path(path)
            .map(Some)
            .map_err(|error| with_path(path, error)),
        Ok(_) => Ok(None),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(error) => Err(with_path(path, error)),
    }
}

#[cfg(windows)]
fn file_id(file: &fs::File) -> io::Result<Option<FileId>> {
    if !file.metadata()?.is_file() {
        return Ok(None);
    }
    same_file::Handle::from_file(file.try_clone()?).map(Some)
}

#[cfg(not(any(unix, windows)))]
fn path_id(_: &Path) -> io::Result<Option<FileId>> {
    Ok(None)
}

#[cfg(not(any(unix, windows)))]
fn file_id(_: &fs::File) -> io::Result<Option<FileId>> {
    Ok(None)
}

pub(crate) fn with_path(path: &Path, error: io::Error) -> io::Error {
    io::Error::new(error.kind(), format!("{}: {error}", path.display()))
}

/// The file a path refers to, also when the file itself does not exist yet.
fn resolve(path: &Path) -> PathBuf {
    if let Ok(path) = path.canonicalize() {
        return path;
    }
    let parent = match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    match (parent.canonicalize(), path.file_name()) {
        (Ok(parent), Some(name)) => parent.join(name),
        _ => path.to_path_buf(),
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Read {
    pub id: Vec<u8>,
    /// Upper-case A, C, G and T. All else, also lower case, is an unknown base.
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    /// Number of changed bases, or -1 for an unfixable read.
    pub correction: i32,
    /// Length of the unresolved prefix in bases.
    pub bad_prefix: usize,
    /// Length of the unresolved suffix in bases, removed when trimming is enabled.
    pub bad_suffix: usize,
    /// Lighter status code. 0 is none, 1 is overcorrection, 2 is ambiguity,
    /// and 3 means no trusted candidate.
    pub info: i32,
}

impl Read {
    /// Construct a record from byte strings, without line terminators.
    /// Use an empty quality string for FASTA.
    pub fn new(id: impl Into<Vec<u8>>, seq: impl Into<Vec<u8>>, qual: impl Into<Vec<u8>>) -> Self {
        Self {
            id: id.into(),
            seq: seq.into(),
            qual: qual.into(),
            ..Self::default()
        }
    }

    /// Write the original identifier and Lighter's correction annotations.
    /// The identifier retains its existing FASTA or FASTQ marker. The caller
    /// supplies the line terminator when serializing a record.
    pub fn write_corrected_id(
        &self,
        writer: &mut impl Write,
        allow_trimming: bool,
    ) -> io::Result<()> {
        let reason = match self.info {
            1 => b" oc".as_slice(),
            2 => b" ak".as_slice(),
            3 => b" lc".as_slice(),
            _ => b"".as_slice(),
        };
        writer.write_all(&self.id)?;
        if self.correction == -1 {
            writer.write_all(b" unfixable_error")?;
            writer.write_all(reason)?;
        } else if self.correction != 0 || self.bad_prefix != 0 || self.bad_suffix != 0 {
            if self.correction > 0 {
                writer.write_all(b" cor")?;
            }
            if self.bad_prefix > 0 {
                write!(writer, " bad_prefix={}", self.bad_prefix)?;
            }
            if self.bad_suffix > 0 {
                let tag = if allow_trimming {
                    "trimmed"
                } else {
                    "bad_suffix"
                };
                write!(writer, " {tag}={}", self.bad_suffix)?;
            }
            writer.write_all(reason)?;
        }
        Ok(())
    }
}

impl AsRef<Read> for Read {
    fn as_ref(&self) -> &Read {
        self
    }
}

struct Input {
    path: PathBuf,
    file: File,
    fastq: bool,
    records: u64,
}

impl Input {
    /// Identify the open file. The path would not do for /dev/stdin on macOS.
    fn id(&self) -> io::Result<Option<FileId>> {
        match self.file.input() {
            Some(file) => file_id(file).map_err(|error| with_path(&self.path, error)),
            None => Ok(None),
        }
    }

    fn finish_record(&mut self, read: &mut Read, separator: &mut Vec<u8>) -> io::Result<()> {
        let malformed = |message| io::Error::new(io::ErrorKind::InvalidData, message);
        let marker = if self.fastq { b'@' } else { b'>' };
        if read.id[0] != marker {
            return Err(malformed(if self.fastq {
                "the header does not start with '@' (multi-line FASTQ is not supported)"
            } else {
                "the header does not start with '>' (multi-line FASTA is not supported)"
            }));
        }
        if !self.file.gets(&mut read.seq)? {
            return Err(malformed("the sequence line is missing"));
        }
        strip_return(&mut read.seq);
        read.qual.clear();
        if self.fastq {
            self.file.gets(separator)?;
            if separator.first() != Some(&b'+') {
                return Err(malformed(
                    "the '+' line is missing (multi-line FASTQ is not supported)",
                ));
            }
            self.file.gets(&mut read.qual)?;
            strip_return(&mut read.qual);
            if read.qual.is_empty() && !read.seq.is_empty() {
                return Err(malformed("the quality line is missing"));
            }
        }
        check_record(read)
    }

    fn describe(&self, error: io::Error) -> io::Error {
        io::Error::new(
            error.kind(),
            format!("{}, record {}: {error}", self.path.display(), self.records),
        )
    }
}

/// The limits that the correction code relies on.
#[inline]
pub(crate) fn check_record(read: &Read) -> io::Result<()> {
    let message = if read.seq.len() > MAX_BASES {
        format!("the read is longer than {MAX_BASES} bases")
    } else if !read.qual.is_empty() && read.qual.len() != read.seq.len() {
        "the sequence and quality lengths differ".to_string()
    } else {
        return Ok(());
    };
    Err(io::Error::new(io::ErrorKind::InvalidData, message))
}

pub struct Reads {
    inputs: Vec<Input>,
    current_fp_ind: usize,
    output_directory: PathBuf,
    discard: bool,
    compress_level: u32,
    separator: Vec<u8>,
}

/// A file opened for writing whose contents are left alone until writing starts.
/// If it never starts, a new file stays behind empty, as upstream leaves it.
/// Removing it could take away the output of another run that opened it since.
pub struct PendingFile {
    path: PathBuf,
    file: fs::File,
    /// Whether the path names the open file. On macOS, /dev/stdout does not: it
    /// gives access to the caller's file, whose earlier contents must stay.
    owned: bool,
}

impl PendingFile {
    pub fn open(path: PathBuf) -> io::Result<Self> {
        let file = fs::OpenOptions::new()
            .write(true)
            .create(true)
            .truncate(false)
            .open(&path)
            .map_err(|error| with_path(&path, error))?;
        let id = file_id(&file).map_err(|error| with_path(&path, error))?;
        let owned = id == path_id(&path)?;
        Ok(Self { path, file, owned })
    }

    /// Whether there are contents to replace. Devices and pipes have none.
    fn is_replaceable(&self) -> bool {
        self.owned
            && self
                .file
                .metadata()
                .is_ok_and(|metadata| metadata.is_file())
    }

    /// Fail if the path no longer names the file that was opened and checked.
    fn check_unchanged(&self) -> io::Result<()> {
        let id = file_id(&self.file).map_err(|error| with_path(&self.path, error))?;
        if self.is_replaceable() && id != path_id(&self.path)? {
            return Err(io::Error::other(format!(
                "{} was removed or replaced during the run",
                self.path.display()
            )));
        }
        Ok(())
    }

    /// Empty the file and hand it over for writing.
    pub fn start(self) -> io::Result<fs::File> {
        self.check_unchanged()?;
        if self.is_replaceable() {
            self.file
                .set_len(0)
                .map_err(|error| with_path(&self.path, error))?;
        }
        Ok(self.file)
    }
}

/// One pending file per input, and whether it is FASTQ.
pub struct PendingOutputs {
    files: Vec<(PendingFile, bool)>,
    discard: bool,
    compress_level: u32,
}

pub struct Outputs {
    files: Vec<Output>,
    discard: bool,
}

struct Output {
    path: PathBuf,
    file: File,
    fastq: bool,
}

impl Default for Reads {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            current_fp_ind: 0,
            output_directory: PathBuf::from("./"),
            discard: false,
            compress_level: 1,
            separator: Vec::new(),
        }
    }
}

impl Reads {
    fn get_file_name(path: &Path) -> PathBuf {
        let name = Path::new(path.file_name().unwrap_or_default());
        let (stem, extension) = Self::split_extension(name);
        if extension == Some(b"gz") {
            let (base, extension) = Self::split_extension(Path::new(stem));
            if matches!(extension, Some(b"fastq" | b"fasta" | b"fq" | b"fa")) {
                return PathBuf::from(base);
            }
        }
        PathBuf::from(stem)
    }

    fn split_extension(name: &Path) -> (&OsStr, Option<&[u8]>) {
        let stem = name.file_stem().unwrap_or(name.as_os_str());
        if let Some(extension) = name.extension() {
            return (stem, Some(extension.as_encoded_bytes()));
        }
        // GetFileName also treats a leading dot as the extension separator.
        if let Some(extension) = stem.as_encoded_bytes().strip_prefix(b".") {
            return (OsStr::new(""), Some(extension));
        }
        (stem, None)
    }

    pub fn set_discard(&mut self, discard: bool) {
        self.discard = discard;
    }

    pub fn set_compress_level(&mut self, level: u32) {
        self.compress_level = level;
    }

    /// Open an input and work out its format and output name. The output itself is
    /// opened by [`Reads::open_outputs`] once every input is known.
    pub fn add_read_file(&mut self, path: &Path) -> io::Result<()> {
        if self.inputs.len() == MAX_READ_FILE {
            return Err(invalid(format!(
                "The number of read files exceeds the limit {MAX_READ_FILE}."
            )));
        }
        let mut file = File::default();
        file.open(path, false)?;
        file.gets(&mut self.separator)
            .map_err(|error| with_path(path, error))?;
        let fastq = match self.separator.first() {
            Some(b'>') => false,
            Some(b'@') => true,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("\"{}\"'s format is wrong.", path.display()),
                ))
            }
        };
        file.rewind().map_err(|error| {
            io::Error::new(
                error.kind(),
                format!(
                    "Could not rewind {} (the input is read several times and cannot be a pipe): {error}",
                    path.display()
                ),
            )
        })?;
        self.inputs.push(Input {
            path: path.to_path_buf(),
            file,
            fastq,
            records: 0,
        });
        Ok(())
    }

    fn output_path(&self, input: &Input) -> PathBuf {
        let mut name = Self::get_file_name(&input.path).into_os_string();
        name.push(if input.fastq { ".cor.fq" } else { ".cor.fa" });
        if input.path.as_os_str().as_encoded_bytes().ends_with(b"gz") && self.compress_level > 0 {
            name.push(".gz");
        }
        self.output_directory.join(name)
    }

    /// Fail if writing `path` would replace an input.
    fn check_not_input(&self, path: &Path) -> io::Result<()> {
        let resolved = resolve(path);
        let id = path_id(path)?;
        for input in &self.inputs {
            if resolve(&input.path) == resolved || (id.is_some() && id == input.id()?) {
                return Err(would_overwrite(path));
            }
        }
        Ok(())
    }

    /// Open the destination for the trusted k-mers, which must not be an input.
    pub fn open_snapshot(&self, path: &Path) -> io::Result<PendingFile> {
        self.check_not_input(path)?;
        let pending = PendingFile::open(path.to_path_buf())?;
        // On macOS, /dev/stdout can be an input without its path showing it.
        if let Some(id) = file_id(&pending.file).map_err(|error| with_path(path, error))? {
            for input in &self.inputs {
                if input.id()?.as_ref() == Some(&id) {
                    return Err(would_overwrite(path));
                }
            }
        }
        Ok(pending)
    }

    /// Open one output per input, without changing files that already exist.
    /// Fails if an output is also an input, one of the `reserved` files, or
    /// another output. Comparing the open files finds hard links and names that
    /// differ only in case, which comparing paths does not.
    pub fn open_outputs(&self, reserved: &[&Path]) -> io::Result<PendingOutputs> {
        let mut paths = HashSet::new();
        for input in &self.inputs {
            let path = self.output_path(input);
            let device = fs::metadata(&path).is_ok_and(|metadata| !metadata.is_file());
            if !device && !paths.insert(resolve(&path)) {
                return Err(same_output(&path, &input.path));
            }
            self.check_not_input(&path)?;
        }

        let mut taken = Vec::new();
        for path in reserved {
            taken.extend(path_id(path)?);
        }
        for input in &self.inputs {
            taken.extend(input.id()?);
        }
        let mut opened = Vec::new();
        let mut files = Vec::new();
        for input in &self.inputs {
            let pending = PendingFile::open(self.output_path(input))?;
            let path = &pending.path;
            if let Some(id) = file_id(&pending.file).map_err(|error| with_path(path, error))? {
                if taken.contains(&id) {
                    return Err(would_overwrite(path));
                }
                if opened.contains(&id) {
                    return Err(same_output(path, &input.path));
                }
                opened.push(id);
            }
            files.push((pending, input.fastq));
        }
        Ok(PendingOutputs {
            files,
            discard: self.discard,
            compress_level: self.compress_level,
        })
    }

    pub fn set_output_directory(&mut self, path: PathBuf) {
        self.output_directory = path;
    }

    pub fn has_quality(&self) -> bool {
        self.inputs
            .get(self.current_fp_ind)
            .is_some_and(|input| input.fastq)
    }

    pub fn rewind(&mut self) -> io::Result<()> {
        for input in &mut self.inputs {
            input.file.rewind()?;
            input.records = 0;
        }
        self.current_fp_ind = 0;
        Ok(())
    }

    pub fn next(&mut self, read: &mut Read) -> io::Result<bool> {
        Ok(self.next_with_buffer(read, false)? == 1)
    }

    /// Read one record without its line terminators. Returns 0 at the end of the
    /// input and -1 at the end of a file if `stop_when_file_ends` is set.
    pub fn next_with_buffer(
        &mut self,
        read: &mut Read,
        stop_when_file_ends: bool,
    ) -> io::Result<i32> {
        while let Some(input) = self.inputs.get_mut(self.current_fp_ind) {
            let more = input.file.gets(&mut read.id);
            if !more.map_err(|error| input.describe(error))? {
                self.current_fp_ind += 1;
                if stop_when_file_ends {
                    return Ok(-1);
                }
                continue;
            }
            strip_return(&mut read.id);
            if read.id.is_empty() {
                // Blank lines are not records. Most often one ends the file.
                continue;
            }
            input.records += 1;
            if let Err(error) = input.finish_record(read, &mut self.separator) {
                return Err(input.describe(error));
            }
            return Ok(1);
        }
        Ok(0)
    }

    pub fn get_batch(
        &mut self,
        read_batch: &mut Vec<Read>,
        max_batch_size: usize,
        stop_when_file_ends: bool,
    ) -> io::Result<(usize, usize)> {
        let mut used = 0;
        while used < max_batch_size {
            if used == read_batch.len() {
                read_batch.push(Read::default());
            }
            match self.next_with_buffer(&mut read_batch[used], stop_when_file_ends)? {
                1 => used += 1,
                _ if used > 0 => {
                    // C++ decrements the index on a partial batch and moves
                    // past the exhausted file on the next call.
                    self.current_fp_ind -= 1;
                    return Ok((used, self.current_fp_ind));
                }
                -1 => continue,
                _ => break,
            }
        }
        Ok((used, self.current_fp_ind))
    }

    pub fn current_file(&self) -> usize {
        self.current_fp_ind
    }
}

fn would_overwrite(path: &Path) -> io::Error {
    invalid(format!(
        "{} would overwrite a file used by this run. Choose another output.",
        path.display()
    ))
}

fn same_output(path: &Path, input: &Path) -> io::Error {
    invalid(format!(
        "The output {} of {} is also the output of another read file. Correct them separately or rename one.",
        path.display(),
        input.display()
    ))
}

impl PendingOutputs {
    /// Empty the files and make them ready for writing.
    pub fn start(self) -> io::Result<Outputs> {
        // Before emptying any of them.
        for (pending, _) in &self.files {
            pending.check_unchanged()?;
        }
        let mut files = Vec::with_capacity(self.files.len());
        for (pending, fastq) in self.files {
            let path = pending.path.clone();
            let gzip = path.as_os_str().as_encoded_bytes().ends_with(b"gz");
            let mut file = File::default();
            file.set_compress_level(self.compress_level)?;
            file.attach(pending.start()?, gzip)?;
            files.push(Output { path, file, fastq });
        }
        Ok(Outputs {
            files,
            discard: self.discard,
        })
    }
}

impl Outputs {
    pub fn output(
        &mut self,
        read: &Read,
        allow_trimming: bool,
        file_index: usize,
    ) -> io::Result<()> {
        if read.correction == -1 && self.discard {
            return Ok(());
        }
        let output = &mut self.files[file_index];
        Self::write(output, read, allow_trimming).map_err(|error| with_path(&output.path, error))
    }

    fn write(output: &mut Output, read: &Read, allow_trimming: bool) -> io::Result<()> {
        let file = &mut output.file;
        read.write_corrected_id(file, allow_trimming)?;
        file.puts(b"\n")?;
        file.puts(&read.seq)?;
        file.puts(b"\n")?;
        if output.fastq {
            let len = if allow_trimming && read.correction >= 0 {
                read.qual.len().saturating_sub(read.bad_suffix)
            } else {
                read.qual.len()
            };
            file.puts(b"+\n")?;
            file.puts(&read.qual[..len])?;
            file.puts(b"\n")?;
        }
        Ok(())
    }

    pub fn output_batch(
        &mut self,
        reads: &[Read],
        allow_trimming: bool,
        file_index: usize,
    ) -> io::Result<()> {
        for read in reads {
            self.output(read, allow_trimming, file_index)?;
        }
        Ok(())
    }

    pub fn close(&mut self) -> io::Result<()> {
        for output in &mut self.files {
            let result = output.file.close();
            result.map_err(|error| with_path(&output.path, error))?;
        }
        Ok(())
    }
}

/// Remove the line terminator, which is CR LF in files written on Windows.
/// Upstream keeps the CR and treats it as a wrong base.
fn strip_return(line: &mut Vec<u8>) {
    if line.ends_with(b"\n") {
        line.pop();
    }
    if line.ends_with(b"\r") {
        line.pop();
    }
}

/// Replayable input for Lighter's training passes.
///
/// Provide identical reads in identical group order after each rewind.
/// Supply sequences of at most [`MAX_BASES`] bases, headers, and Phred ASCII
/// qualities, all without line breaks. A sequence that is too long, or whose
/// qualities have another length, makes training fail with an error. Training batches may reuse owned records or
/// borrow them from a stable read store.
pub trait TrainingReads: Send {
    /// `as_ref` must return the same read each time until the record is refilled.
    type Record: AsRef<Read> + Default;

    /// Whether the first nonempty read has qualities, which decides if they are used.
    fn has_quality(&self) -> bool;
    fn rewind(&mut self) -> io::Result<()>;
    fn next_record(&mut self, record: &mut Self::Record) -> io::Result<bool>;
    /// Fill up to `capacity` records and return the count and input group index
    /// used by the training pass. A zero count signals end of input.
    fn training_batch(
        &mut self,
        batch: &mut Vec<Self::Record>,
        capacity: usize,
    ) -> io::Result<(usize, usize)>;
}

impl TrainingReads for Reads {
    type Record = Read;

    fn has_quality(&self) -> bool {
        self.has_quality()
    }

    fn rewind(&mut self) -> io::Result<()> {
        self.rewind()
    }

    fn next_record(&mut self, record: &mut Read) -> io::Result<bool> {
        self.next(record)
    }

    fn training_batch(
        &mut self,
        batch: &mut Vec<Read>,
        capacity: usize,
    ) -> io::Result<(usize, usize)> {
        self.get_batch(batch, capacity, false)
    }
}

#[derive(Default)]
pub(crate) struct MemoryRecord<'a>(Option<&'a Read>);

impl AsRef<Read> for MemoryRecord<'_> {
    fn as_ref(&self) -> &Read {
        self.0.expect("training batch slot is in use")
    }
}

pub(crate) struct MemoryReads<'a> {
    groups: &'a [Vec<Read>],
    current_group: usize,
    index: usize,
}

impl<'a> MemoryReads<'a> {
    pub(crate) fn new(groups: &'a [Vec<Read>]) -> Self {
        Self {
            groups,
            current_group: 0,
            index: 0,
        }
    }
}

impl<'a> TrainingReads for MemoryReads<'a> {
    type Record = MemoryRecord<'a>;

    fn has_quality(&self) -> bool {
        self.groups
            .iter()
            .flatten()
            .find(|read| !read.seq.is_empty())
            .is_some_and(|read| !read.qual.is_empty())
    }

    fn rewind(&mut self) -> io::Result<()> {
        self.current_group = 0;
        self.index = 0;
        Ok(())
    }

    fn next_record(&mut self, record: &mut Self::Record) -> io::Result<bool> {
        while let Some(group) = self.groups.get(self.current_group) {
            if let Some(read) = group.get(self.index) {
                record.0 = Some(read);
                self.index += 1;
                return Ok(true);
            }
            self.current_group += 1;
            self.index = 0;
        }
        Ok(false)
    }

    fn training_batch(
        &mut self,
        batch: &mut Vec<Self::Record>,
        capacity: usize,
    ) -> io::Result<(usize, usize)> {
        batch.clear();
        let mut index = self.current_group;
        for _ in 0..capacity {
            let mut record = MemoryRecord::default();
            if !self.next_record(&mut record)? {
                break;
            }
            index = self.current_group;
            batch.push(record);
        }
        Ok((batch.len(), index))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read_all(name: &str, contents: &[u8]) -> io::Result<Vec<Read>> {
        let path = std::env::temp_dir().join(format!("lighter-{}-{name}", std::process::id()));
        std::fs::write(&path, contents)?;
        let mut reads = Reads::default();
        let result = reads.add_read_file(&path).and_then(|()| {
            let mut records = Vec::new();
            let mut read = Read::default();
            while reads.next(&mut read)? {
                records.push(read.clone());
            }
            Ok(records)
        });
        std::fs::remove_file(path)?;
        result
    }

    #[test]
    fn a_file_replaced_during_the_run_is_not_emptied() -> io::Result<()> {
        let name = |part: &str| {
            std::env::temp_dir().join(format!("lighter-{}-replaced-{part}", std::process::id()))
        };
        let (output, input) = (name("output"), name("input"));
        fs::write(&input, "reads")?;
        let pending = PendingFile::open(output.clone())?;
        // Linked while the output is still open, so the two cannot share an inode.
        fs::rename(&output, name("moved"))?;
        fs::hard_link(&input, &output)?;
        let earlier = name("earlier");
        fs::write(&earlier, "kept")?;
        let outputs = PendingOutputs {
            files: vec![(PendingFile::open(earlier.clone())?, true), (pending, true)],
            discard: false,
            compress_level: 1,
        };
        assert!(outputs.start().is_err());
        assert_eq!(fs::read(&input)?, b"reads");
        assert_eq!(fs::read(&earlier)?, b"kept");
        fs::remove_file(earlier)?;
        for path in [input, output, name("moved")] {
            fs::remove_file(path)?;
        }
        Ok(())
    }

    #[test]
    fn record_numbers_start_again_after_a_rewind() -> io::Result<()> {
        let path = std::env::temp_dir().join(format!("lighter-{}-rewind", std::process::id()));
        fs::write(&path, "@a\nACGT\n+\nIIII\n@b\nAC\n")?;
        let mut reads = Reads::default();
        reads.add_read_file(&path)?;
        let mut read = Read::default();
        for _ in 0..2 {
            assert!(reads.next(&mut read)?);
            let error = reads.next(&mut read).unwrap_err().to_string();
            assert!(error.contains("record 2"), "{error}");
            reads.rewind()?;
        }
        fs::remove_file(path)
    }

    #[test]
    fn line_endings_and_blank_lines_do_not_change_the_records() -> io::Result<()> {
        let expected = [Read::new("@a", "ACGT", "IIII"), Read::new("@b", "AC", "@+")];
        for contents in [
            b"@a\nACGT\n+\nIIII\n@b\nAC\n+b\n@+\n".as_slice(),
            b"@a\r\nACGT\r\n+\r\nIIII\r\n@b\r\nAC\r\n+\r\n@+",
            b"@a\nACGT\n+\nIIII\n\n@b\nAC\n+\n@+\n\r\n\n",
        ] {
            assert_eq!(read_all("endings.fq", contents)?, expected);
        }
        Ok(())
    }

    #[test]
    fn records_without_bases_are_kept() -> io::Result<()> {
        let expected = [Read::new("@a", "", ""), Read::new("@b", "AC", "II")];
        assert_eq!(
            read_all("empty.fq", b"@a\n\n+\n\n@b\nAC\n+\nII\n")?,
            expected
        );
        let expected = [Read::new(">a", "", ""), Read::new(">b", "AC", "")];
        assert_eq!(read_all("empty.fa", b">a\n\n>b\nAC\n")?, expected);
        Ok(())
    }

    #[test]
    fn malformed_records_are_errors() {
        let long = [b">a\n".as_slice(), &[b'A'; MAX_BASES + 1]].concat();
        for contents in [
            b"".as_slice(),
            b"ACGT\n",
            b">a\nACGT\nACGT\n",
            b">a\n",
            b"@a\nACGT\n",
            b"@a\nACGT\n+\n",
            b"@a\nACGT\n+\nIII\n",
            b"@a\nACGT\n+\nIIIII\n",
            b"@a\nACGT\nACGT\n+\nIIIIIIII\n",
            &long,
        ] {
            assert!(read_all("malformed.fx", contents).is_err());
        }
        let longest = &long[..long.len() - 1];
        assert_eq!(
            read_all("longest.fa", longest).unwrap()[0].seq.len(),
            MAX_BASES
        );
    }

    #[test]
    fn output_stem_treats_the_leading_dot_as_upstream_does() {
        for (input, stem) in [
            (".fq", ""),
            (".fq.gz", ""),
            (".custom", ""),
            (".custom.gz", ".custom"),
            ("lane.fq.gz", "lane"),
            ("lane.custom.gz", "lane.custom"),
        ] {
            assert_eq!(Reads::get_file_name(Path::new(input)), Path::new(stem));
        }
    }
}
