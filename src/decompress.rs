//! Decompress input according to its magic bytes

use std::fmt;
use std::io::{self, BufRead, Read};

/// Compression format known by its magic bytes
#[derive(Clone, Copy)]
pub(crate) enum Codec {
    Gzip,
    Zstd,
    Xz,
}

impl Codec {
    const MAGICS: [(Codec, &'static [u8]); 3] = [
        (Codec::Gzip, &[0x1f, 0x8b]),
        (Codec::Zstd, &[0x28, 0xb5, 0x2f, 0xfd]),
        (Codec::Xz, &[0xfd, b'7', b'z', b'X', b'Z', 0]),
    ];

    /// Codec of a stream starting with `head`
    pub(crate) fn sniff(head: &[u8]) -> Option<Self> {
        Self::MAGICS
            .iter()
            .find(|(_, magic)| head.starts_with(magic))
            .map(|&(codec, _)| codec)
    }
}

impl fmt::Display for Codec {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Codec::Gzip => "gzip",
            Codec::Zstd => "zstd",
            Codec::Xz => "xz",
        })
    }
}

/// Stream decompressed by its magic bytes, or passed through
pub(crate) enum Decompressed<R: BufRead> {
    Plain(R),
    Gzip(GzReader<R>),
    Zstd(Box<zefiro::Reader<R>>),
    #[cfg(feature = "xz")]
    Xz(liblzma::bufread::XzDecoder<R>),
}

impl<R: BufRead> Decompressed<R> {
    pub(crate) fn new(inner: R) -> io::Result<Self> {
        Ok(Self::with_threads(inner, 1)?.0)
    }

    /// Return the reader and the workers available for record processing
    pub(crate) fn with_threads(mut inner: R, mut threads: usize) -> io::Result<(Self, usize)> {
        let reader = match Codec::sniff(inner.fill_buf()?) {
            None => Self::Plain(inner),
            Some(Codec::Gzip) => Self::Gzip(GzReader::new(inner)),
            Some(Codec::Zstd) => {
                let mut decoder = zefiro::Decoder::new();
                // Zefiro counts the caller and only pays off from six threads
                if threads >= 6 {
                    decoder.set_threads(2);
                    threads -= 1;
                }
                Self::Zstd(Box::new(zefiro::Reader::with_decoder(decoder, inner)))
            }
            #[cfg(feature = "xz")]
            Some(Codec::Xz) => Self::Xz(liblzma::bufread::XzDecoder::new_multi_decoder(inner)),
            #[cfg(not(feature = "xz"))]
            Some(codec) => {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!("{codec} input is not supported"),
                ));
            }
        };
        Ok((reader, threads))
    }
}

impl<R: BufRead> Read for Decompressed<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Plain(r) => r.read(out),
            Self::Gzip(r) => r.read(out),
            Self::Zstd(r) => r.read(out),
            #[cfg(feature = "xz")]
            Self::Xz(r) => r.read(out),
        }
    }
}

/// Reads every gzip member, inc. BGZF, since sirocco's `inflate::Reader` stops after the first
pub(crate) struct GzReader<R> {
    inner: R,
    decoder: Box<sirocco::inflate::Decoder>,
    buf: Vec<u8>,
    pending: std::ops::Range<usize>,
    done: bool,
    full: bool,
}

impl<R: BufRead> GzReader<R> {
    fn new(inner: R) -> Self {
        Self {
            inner,
            decoder: Box::new(sirocco::inflate::Decoder::new(sirocco::Format::Gzip)),
            buf: vec![0; 256 * 1024],
            pending: 0..0,
            done: false,
            full: false,
        }
    }
}

impl<R: BufRead> Read for GzReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        while self.pending.is_empty() {
            if self.full {
                self.decoder.make_room(&mut self.buf);
            }
            let input = self.inner.fill_buf()?;
            let eof = input.is_empty();
            if eof && self.done {
                return Ok(0);
            }
            // The decoder moves on to the next member by itself
            let base = self.buf.as_ptr() as usize;
            let p = self.decoder.decompress(input, &mut self.buf, eof)?;
            let start = p.output.as_ptr() as usize - base;
            self.pending = start..start + p.output.len();
            (self.done, self.full) = (p.done, p.full);
            self.inner.consume(p.consumed);
        }
        let n = self.pending.len().min(out.len());
        out[..n].copy_from_slice(&self.buf[self.pending.start..][..n]);
        self.pending.start += n;
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn gzip_member(payload: &[u8], bgzf: bool) -> Vec<u8> {
        let mut builder = flate2::GzBuilder::new();
        if bgzf {
            builder = builder.extra([b'B', b'C', 2, 0, 0, 0]);
        }
        let mut encoder = builder.write(Vec::new(), flate2::Compression::fast());
        encoder.write_all(payload).unwrap();
        let mut compressed = encoder.finish().unwrap();
        if bgzf {
            let block_size = u16::try_from(compressed.len() - 1).unwrap();
            compressed[16..18].copy_from_slice(&block_size.to_le_bytes());
        }
        compressed
    }

    #[test]
    fn gzip_reader_handles_members_and_buffer_boundaries() {
        // Overflow the output buffer, with empty members mixed in
        let payload = b">read\nACGTN\n".repeat(60_000);
        for bgzf in [false, true] {
            let mut compressed = gzip_member(b"", bgzf);
            for part in payload.chunks(32 * 1024) {
                compressed.extend(gzip_member(part, bgzf));
            }
            compressed.extend(gzip_member(b"", bgzf));
            for capacity in [1, 7, 8192] {
                let input = io::BufReader::with_capacity(capacity, compressed.as_slice());
                let mut reader = GzReader::new(input);
                let mut actual = Vec::new();
                reader.read_to_end(&mut actual).unwrap();
                assert_eq!(actual, payload, "bgzf={bgzf}, capacity={capacity}");
                assert_eq!(reader.read(&mut [0; 1]).unwrap(), 0);
            }
        }
        // One large member must keep its history across buffers
        let compressed = gzip_member(&payload, false);
        let mut actual = Vec::new();
        GzReader::new(compressed.as_slice())
            .read_to_end(&mut actual)
            .unwrap();
        assert_eq!(actual, payload);
    }

    #[test]
    fn gzip_reader_rejects_corruption_and_truncation() {
        let compressed = gzip_member(b">read\nACGTN\n", false);
        for end in [2, 10, compressed.len() - 1] {
            let mut reader = GzReader::new(&compressed[..end]);
            let err = reader.read_to_end(&mut Vec::new()).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        }
        let mut corrupt = compressed.clone();
        let crc = corrupt.len() - 8;
        corrupt[crc] ^= 1;
        for suffix in [corrupt, compressed[..compressed.len() - 1].to_vec()] {
            // Errors in a later member still surface
            let mut input = compressed.clone();
            input.extend(suffix);
            assert!(
                GzReader::new(input.as_slice())
                    .read_to_end(&mut Vec::new())
                    .is_err()
            );
        }
    }

    #[test]
    fn gzip_reader_empty_read_does_not_consume_input() {
        let mut reader = GzReader::new(&b"invalid gzip"[..]);
        assert_eq!(reader.read(&mut []).unwrap(), 0);
        assert!(reader.read(&mut [0; 1]).is_err());
    }

    #[test]
    fn zstd_reserves_one_worker_from_six_threads() {
        let input = std::fs::read("data/rsviruses17900.1k.fastq.zst").unwrap();
        let expected = io::read_to_string(zefiro::Reader::new(&input[..])).unwrap();
        for (threads, workers) in [(1, 1), (5, 5), (6, 5), (8, 7)] {
            let (reader, remaining) = Decompressed::with_threads(&input[..], threads).unwrap();
            assert_eq!(remaining, workers);
            assert!(io::read_to_string(reader).unwrap() == expected);
        }
        let gzip = gzip_member(b"ACGT", false);
        assert_eq!(Decompressed::with_threads(&gzip[..], 8).unwrap().1, 8);
    }

    #[test]
    fn decompressed_passes_plain() {
        let mut plain = Vec::new();
        Decompressed::new(&b">read\nACGT\n"[..])
            .unwrap()
            .read_to_end(&mut plain)
            .unwrap();
        assert_eq!(plain, b">read\nACGT\n");
    }
}
