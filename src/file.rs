//! Port of File.h.
use std::fs::File as FsFile;
use std::io::{self, BufRead, BufReader, BufWriter, Seek, Write};
use std::path::Path;

use flate2::{bufread::MultiGzDecoder, write::GzEncoder, Compression};

enum Stream {
    PlainReader(BufReader<FsFile>),
    GzipReader(Box<BufReader<MultiGzDecoder<BufReader<FsFile>>>>),
    PlainWriter(BufWriter<FsFile>),
    GzipWriter(Box<GzEncoder<BufWriter<FsFile>>>),
}

pub struct File {
    stream: Option<Stream>,
    compress_level: u32,
}

impl Default for File {
    fn default() -> Self {
        Self {
            stream: None,
            compress_level: 1,
        }
    }
}

impl File {
    pub fn open(&mut self, path: &Path, write: bool) -> io::Result<()> {
        self.close()?;
        let gzip = path.as_os_str().as_encoded_bytes().ends_with(b"gz");
        let open = || -> io::Result<Stream> {
            if write {
                Ok(self.writer(FsFile::create(path)?, gzip))
            } else {
                let mut input = BufReader::with_capacity(64 * 1024, FsFile::open(path)?);
                // gzopen also supports transparent reading of uncompressed files.
                if gzip && input.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
                    Ok(Stream::GzipReader(Self::gzip_reader(input)))
                } else {
                    Ok(Stream::PlainReader(input))
                }
            }
        };
        self.stream = Some(open().map_err(|error| {
            io::Error::new(
                error.kind(),
                format!("Could not access file {}: {error}", path.display()),
            )
        })?);
        Ok(())
    }

    fn writer(&self, file: FsFile, gzip: bool) -> Stream {
        let output = BufWriter::with_capacity(64 * 1024, file);
        if gzip {
            Stream::GzipWriter(Box::new(GzEncoder::new(
                output,
                // Level 1 of zlib-rs is far weaker than that of zlib. Its level 2
                // gives the size of zlib's 1.
                Compression::new(if self.compress_level == 1 {
                    2
                } else {
                    self.compress_level
                }),
            )))
        } else {
            Stream::PlainWriter(output)
        }
    }

    /// The underlying file if this is open for reading.
    pub fn input(&self) -> Option<&FsFile> {
        match &self.stream {
            Some(Stream::PlainReader(input)) => Some(input.get_ref()),
            Some(Stream::GzipReader(input)) => Some(input.get_ref().get_ref().get_ref()),
            _ => None,
        }
    }

    /// Write to a file that is already open.
    pub fn attach(&mut self, file: FsFile, gzip: bool) -> io::Result<()> {
        self.close()?;
        self.stream = Some(self.writer(file, gzip));
        Ok(())
    }

    fn gzip_reader(input: BufReader<FsFile>) -> Box<BufReader<MultiGzDecoder<BufReader<FsFile>>>> {
        Box::new(BufReader::with_capacity(
            64 * 1024,
            MultiGzDecoder::new(input),
        ))
    }

    pub fn close(&mut self) -> io::Result<()> {
        match self.stream.take() {
            Some(Stream::PlainWriter(mut output)) => output.flush(),
            Some(Stream::GzipWriter(output)) => output.finish()?.flush(),
            _ => Ok(()),
        }
    }

    pub fn gets(&mut self, buffer: &mut Vec<u8>) -> io::Result<bool> {
        buffer.clear();
        let count = match &mut self.stream {
            Some(Stream::PlainReader(input)) => input.read_until(b'\n', buffer)?,
            Some(Stream::GzipReader(input)) => input.read_until(b'\n', buffer)?,
            _ => return Err(io::Error::other("file is not open for reading")),
        };
        Ok(count != 0)
    }

    pub fn puts(&mut self, buffer: &[u8]) -> io::Result<()> {
        match &mut self.stream {
            Some(Stream::PlainWriter(output)) => output.write_all(buffer),
            Some(Stream::GzipWriter(output)) => output.write_all(buffer),
            _ => Err(io::Error::other("file is not open for writing")),
        }
    }

    pub fn printf(&mut self, arguments: std::fmt::Arguments<'_>) -> io::Result<()> {
        match &mut self.stream {
            Some(Stream::PlainWriter(output)) => output.write_fmt(arguments),
            Some(Stream::GzipWriter(output)) => output.write_fmt(arguments),
            _ => Err(io::Error::other("file is not open for writing")),
        }
    }

    pub fn rewind(&mut self) -> io::Result<()> {
        // Keep the open input handle across all three passes, as rewind and
        // gzrewind do in File.h. Only the gzip decoder needs replacement.
        match self.stream.take() {
            Some(Stream::PlainReader(mut input)) => {
                let result = input.rewind();
                self.stream = Some(Stream::PlainReader(input));
                result
            }
            Some(Stream::GzipReader(input)) => {
                let mut input = input.into_inner().into_inner();
                let result = input.rewind();
                self.stream = Some(Stream::GzipReader(Self::gzip_reader(input)));
                result
            }
            Some(Stream::PlainWriter(mut output)) => {
                let result = output.rewind();
                self.stream = Some(Stream::PlainWriter(output));
                result
            }
            stream => {
                // gzrewind only operates on read streams.
                self.stream = stream;
                Ok(())
            }
        }
    }

    pub fn set_compress_level(&mut self, level: u32) -> io::Result<()> {
        if level > 9 {
            return Err(io::Error::other("Compress level must be 0-9."));
        }
        self.compress_level = level;
        Ok(())
    }
}

impl Write for File {
    fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
        match &mut self.stream {
            Some(Stream::PlainWriter(output)) => output.write(buffer),
            Some(Stream::GzipWriter(output)) => output.write(buffer),
            _ => Err(io::Error::other("file is not open for writing")),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.stream {
            Some(Stream::PlainWriter(output)) => output.flush(),
            Some(Stream::GzipWriter(output)) => output.flush(),
            _ => Err(io::Error::other("file is not open for writing")),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicUsize, Ordering};

    struct TempDir(PathBuf);

    static COUNT: AtomicUsize = AtomicUsize::new(0);

    impl TempDir {
        fn new() -> io::Result<Self> {
            let path = std::env::temp_dir().join(format!(
                "lighter-file-{}-{}",
                std::process::id(),
                COUNT.fetch_add(1, Ordering::Relaxed)
            ));
            fs::create_dir(&path)?;
            Ok(Self(path))
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    #[cfg(unix)]
    #[test]
    fn rewinding_reuses_the_open_fastx_stream() -> io::Result<()> {
        let temp = TempDir::new()?;
        for extension in ["fa", "fa.gz"] {
            let path = temp.0.join(format!("reads.{extension}"));
            let mut file = File::default();
            file.open(&path, true)?;
            file.puts(b">read\nACGT\n")?;
            file.close()?;
            file.open(&path, false)?;
            let mut line = Vec::new();
            assert!(file.gets(&mut line)?);
            assert_eq!(line, b">read\n");
            fs::rename(&path, temp.0.join(format!("moved.{extension}")))?;
            file.rewind()?;
            assert!(file.gets(&mut line)?);
            assert_eq!(line, b">read\n");
            assert!(file.gets(&mut line)?);
            assert_eq!(line, b"ACGT\n");
        }
        Ok(())
    }

    #[test]
    fn rewinding_plain_output_seeks_to_start() -> io::Result<()> {
        let temp = TempDir::new()?;
        let path = temp.0.join("reads.fa");
        let mut file = File::default();
        file.open(&path, true)?;
        file.puts(b">read\nACGT\n")?;
        file.rewind()?;
        file.puts(b">test\n")?;
        file.close()?;
        assert_eq!(fs::read(path)?, b">test\nACGT\n");
        Ok(())
    }
}
