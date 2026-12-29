//! Turning screens into PNG images and animated GIFs.
//!
//! A [`Screen`] stores one logical colour number per pixel. Exporting
//! looks each number up in the palette to get an RGB colour, enlarges every
//! screen pixel to a block of output pixels, and can add a black border and
//! CRT-style scanlines.
//!
//! * [`Export`] holds those settings: scale, pixel shape, border,
//!   scanlines and flash phase.
//! * [`Image`] is the resulting RGB picture, which can also be loaded from
//!   a PNG (for [`Screen::draw_image`]).
//! * [`Animation`] collects frames, including palette changes, into an
//!   animated GIF.
//! * [`Error`] and [`Result`] report what went wrong.
//!
//! The [`Screen`] methods [`to_image`](Screen::to_image),
//! [`save_png`](Screen::save_png), [`save_png_with`](Screen::save_png_with),
//! [`to_png`](Screen::to_png) and
//! [`save_flashing_gif`](Screen::save_flashing_gif) are defined here too.
//!
//! # Output size
//!
//! Each screen pixel becomes a block of output pixels
//! `pixel_aspect.0 × scale` wide and `pixel_aspect.1 × scale` tall, where
//! `pixel_aspect` belongs to the screen's mode
//! ([`ModeSpec::pixel_aspect`](crate::ModeSpec::pixel_aspect)), or
//! `scale × scale` with [`square_pixels`](Export::square_pixels). The
//! border goes round all four sides:
//!
//! ```text
//! width  = screen width  × block width  + 2 × border
//! height = screen height × block height + 2 × border
//! ```
//!
//! The BBC modes' pixel aspects keep each mode's real pixel shape, so all
//! of them come out at 640 × 512 for each unit of scale. Output sizes with
//! [`Export::scale`] 1 and 2 (2 is the default), [`Export::native`] and
//! [`Export::crt`]:
//!
//! | Mode | Pixels | Pixel aspect | Scale 1 | Scale 2 | `native()` | `crt()` |
//! |---|---|---|---|---|---|---|
//! | 0 | 640×256 | 1×2 | 640×512 | 1280×1024 | 640×256 | 1344×1088 |
//! | 1, 4 | 320×256 | 2×2 | 640×512 | 1280×1024 | 320×256 | 1344×1088 |
//! | 2, 5 | 160×256 | 4×2 | 640×512 | 1280×1024 | 160×256 | 1344×1088 |
//! | `ModeSpec::new(w, h, n)` | w×h | 1×1 | w×h | 2w×2h | w×h | (2w + 64)×(2h + 64) |
//!
//! # Flashing colours
//!
//! BBC physical colours 8–15, and any colour set with
//! [`Screen::palette_flash`], alternate between two colours. A still image
//! shows one phase, chosen by [`Export::flash_phase`]: `false` shows the
//! first colour of each pair (black for colour 8, "flashing black/white"),
//! `true` the second. [`Screen::save_flashing_gif`] animates both, and
//! [`Animation::push_phase`] captures either.
//!
//! # Example
//!
//! ```
//! use pixel_art::prelude::*;
//!
//! let mut s = Screen::new(2);                       // 160×256 pixels
//! s.gcol(0, RED).rect_fill(0, 0, 640, 1024);        // left half red
//! let img = s.to_image(&Export::default());
//! assert_eq!((img.width, img.height), (1280, 1024));
//! assert_eq!(img.get(10, 10), Rgb(255, 0, 0));
//! assert_eq!(img.get(1270, 10), Rgb(0, 0, 0));
//! ```
//!
//! Saving: `s.save_png("out.png")?` writes the same 1280×1024 image.

use crate::colour::Rgb;
use crate::screen::Screen;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Everything that can go wrong saving or loading images.
///
/// Returned, inside this crate's [`Result`], by the PNG and GIF functions:
/// `save_png`, `write_png`, `to_png`, `load_png`, `read_png`, `save_gif`,
/// `write_gif` and `save_flashing_gif`. It implements
/// [`std::error::Error`] and [`Display`](std::fmt::Display), and converts
/// from [`std::io::Error`] and the `png` and `gif` crates' errors with
/// `From`, so `?` works.
///
/// # Examples
///
/// ```
/// use pixel_art::{Error, Image};
///
/// match Image::load_png("no/such/file.png") {
///     Err(Error::Io(e)) => assert_eq!(e.kind(), std::io::ErrorKind::NotFound),
///     other => panic!("expected an I/O error, got {other:?}"),
/// }
/// ```
#[derive(Debug)]
pub enum Error {
    /// A file could not be created, opened, read or written: for example a
    /// save path whose directory doesn't exist, or a missing file passed to
    /// [`Image::load_png`]. Wraps the [`std::io::Error`].
    Io(std::io::Error),
    /// PNG encoding failed: a `png::EncodingError`, which also covers I/O
    /// errors from the writer while the PNG data is being written.
    PngEncode(png::EncodingError),
    /// PNG decoding failed: the data isn't a valid PNG, is truncated or
    /// corrupt, or uses something the decoder doesn't support. A
    /// `png::DecodingError`, which also covers I/O errors while reading.
    PngDecode(png::DecodingError),
    /// GIF encoding failed: a `gif::EncodingError`, which also covers I/O
    /// errors from the writer.
    Gif(gif::EncodingError),
    /// The request itself could not be carried out; the message says why.
    ///
    /// Produced when writing an [`Animation`] that has no frames, whose
    /// frames are not all the same size, or whose output would be more than
    /// 65 535 pixels wide or tall (the GIF limit); and when a PNG is too
    /// large to decode into memory.
    Invalid(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Io(e) => write!(f, "i/o error: {e}"),
            Error::PngEncode(e) => write!(f, "png encoding error: {e}"),
            Error::PngDecode(e) => write!(f, "png decoding error: {e}"),
            Error::Gif(e) => write!(f, "gif encoding error: {e}"),
            Error::Invalid(s) => f.write_str(s),
        }
    }
}

impl std::error::Error for Error {}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Error {
        Error::Io(e)
    }
}
impl From<png::EncodingError> for Error {
    fn from(e: png::EncodingError) -> Error {
        Error::PngEncode(e)
    }
}
impl From<png::DecodingError> for Error {
    fn from(e: png::DecodingError) -> Error {
        Error::PngDecode(e)
    }
}
impl From<gif::EncodingError> for Error {
    fn from(e: gif::EncodingError) -> Error {
        Error::Gif(e)
    }
}

/// The result type of this crate's saving and loading functions:
/// `std::result::Result<T, Error>`.
pub type Result<T> = std::result::Result<T, Error>;

/// Settings for turning a screen into an image: scale, pixel shape,
/// border, scanlines and flash phase.
///
/// Each screen pixel becomes a block of output pixels
/// `pixel_aspect.0 × scale` wide and `pixel_aspect.1 × scale` tall, where
/// `pixel_aspect` comes from the screen's mode
/// ([`ModeSpec::pixel_aspect`](crate::ModeSpec::pixel_aspect)). That keeps
/// each mode's real pixel shape (MODE 2's pixels are wide, MODE 0's tall),
/// so every BBC mode comes out at 640×512 at scale 1 and 1280×1024 at the
/// default scale of 2, in the screen's true proportions.
/// [`square_pixels`](Export::square_pixels) ignores the pixel shape, and a
/// [`border`](Export::border) is added round the outside. See the
/// [module documentation](crate::export#output-size) for a table of sizes.
///
/// | Settings | `scale` | `border` | `scanlines` | `square_pixels` | MODE 2 output |
/// |---|---|---|---|---|---|
/// | `Export::default()` | 2 | 0 | `None` | `false` | 1280×1024 |
/// | [`Export::scale(n)`](Export::scale) | n | 0 | `None` | `false` | 640n×512n |
/// | [`Export::native()`](Export::native) | 1 | 0 | `None` | `true` | 160×256 |
/// | [`Export::crt()`](Export::crt) | 2 | 32 | `Some(0.45)` | `false` | 1344×1088 |
///
/// All of them start in flash phase `false`. The fields are public, so
/// struct update syntax works (`Export { border: 8, ..Export::scale(1) }`),
/// and [`phase`](Export::phase), [`with_border`](Export::with_border) and
/// [`with_scanlines`](Export::with_scanlines) chain.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
///
/// let s = Screen::new(2);                                 // 160×256 pixels
/// let size = |e: Export| {
///     let img = s.to_image(&e);
///     (img.width, img.height)
/// };
/// assert_eq!(size(Export::default()), (1280, 1024));
/// assert_eq!(size(Export::scale(1)), (640, 512));
/// assert_eq!(size(Export::native()), (160, 256));
/// assert_eq!(size(Export::crt()), (1344, 1088));
/// assert_eq!(size(Export::scale(1).with_border(10)), (660, 532));
/// assert_eq!(size(Export { square_pixels: true, ..Export::scale(2) }), (320, 512));
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Export {
    /// Size multiplier, applied on top of the mode's pixel aspect
    /// (default 2).
    ///
    /// For the BBC modes 1 gives 640×512 and 2 gives 1280×1024. 0 is
    /// treated as 1.
    pub scale: u32,
    /// Which phase of flashing colours a still image shows (default
    /// `false`).
    ///
    /// `false` shows the first colour of each flashing pair, `true` the
    /// second: BBC colour 9, flashing red/cyan, is red in phase `false`.
    /// Steady colours look the same in both. [`Animation`] ignores this
    /// field and takes the phase for each frame instead.
    pub flash_phase: bool,
    /// Width of the black border added on all four sides, in output pixels
    /// (default 0). Not multiplied by `scale`: it adds `2 × border` to both
    /// the width and the height.
    ///
    /// In GIFs the border uses an extra black palette entry, or logical
    /// colour 0's colour when the frame's palette is already full (256
    /// colours).
    pub border: u32,
    /// Darken the lower half of the output rows making up each screen line
    /// by this fraction, 0–1, for a CRT scanline look; `None` (the default)
    /// for flat pixels.
    ///
    /// A screen line becomes a block `bh` output rows tall; rows
    /// `ceil(bh / 2)` to `bh − 1` of each block have their colour
    /// multiplied by `1 − amount`. At the default scale the BBC modes' lines
    /// are 4 rows tall, so the bottom 2 of every 4 are darkened. There is
    /// no effect when blocks are less than 2 rows tall (as with
    /// [`Export::native`]), and none in GIFs. Values outside 0–1 are
    /// clamped when rendering. The border is never darkened.
    pub scanlines: Option<f64>,
    /// Ignore the mode's pixel aspect and make every screen pixel a
    /// `scale × scale` square (default `false`).
    ///
    /// The picture is then stretched or squashed for modes whose pixels
    /// are not square: MODE 2 at scale 1 comes out at 160×256, squeezed
    /// sideways. Useful for raw framebuffer dumps and pixel-exact tests.
    pub square_pixels: bool,
}

impl Default for Export {
    fn default() -> Export {
        Export { scale: 2, flash_phase: false, border: 0, scanlines: None, square_pixels: false }
    }
}

impl Export {
    /// The default settings (real pixel shape, no border, no scanlines,
    /// flash phase `false`) at scale `scale`; 0 is treated as 1.
    ///
    /// BBC modes come out at `640 × scale` by `512 × scale`; a
    /// `ModeSpec::new(w, h, n)` screen at `w × scale` by `h × scale`.
    pub fn scale(scale: u32) -> Export {
        Export { scale: scale.max(1), ..Export::default() }
    }

    /// One output pixel per screen pixel: the raw framebuffer at its real
    /// resolution (scale 1, square pixels, no border, no scanlines).
    ///
    /// MODE 2 comes out at 160×256, MODE 1 at 320×256, MODE 0 at 640×256
    /// (squashed or stretched, since those pixels are not square). Useful
    /// for further processing and for tests.
    pub fn native() -> Export {
        Export { scale: 1, square_pixels: true, ..Export::default() }
    }

    /// A CRT look: scale 2, scanlines darkened by 45% and a 32-pixel black
    /// border. BBC modes come out at 1344×1088.
    pub fn crt() -> Export {
        Export { scale: 2, border: 32, scanlines: Some(0.45), ..Export::default() }
    }

    /// Return these settings with [`flash_phase`](Export::flash_phase) set:
    /// `false` shows the first colour of each flashing pair, `true` the
    /// second.
    pub fn phase(mut self, phase: bool) -> Export {
        self.flash_phase = phase;
        self
    }

    /// Return these settings with a black [`border`](Export::border)
    /// `border` output pixels wide on every side (0 for none).
    pub fn with_border(mut self, border: u32) -> Export {
        self.border = border;
        self
    }

    /// Return these settings with [`scanlines`](Export::scanlines) turned
    /// on: the lower half of each screen line darkened by `amount`, 0–1
    /// (clamped).
    ///
    /// 0 has no visible effect; 1 makes the darkened rows black. Needs
    /// screen lines at least 2 output rows tall to show.
    pub fn with_scanlines(mut self, amount: f64) -> Export {
        self.scanlines = Some(amount.clamp(0.0, 1.0));
        self
    }

    pub(crate) fn block(&self, aspect: (u32, u32)) -> (u32, u32) {
        let s = self.scale.max(1);
        if self.square_pixels {
            (s, s)
        } else {
            (aspect.0 * s, aspect.1 * s)
        }
    }
}

/// An RGB image with 8 bits per channel: what exporting a screen produces,
/// and what loading a PNG gives you.
///
/// Pixel `(x, y)` is measured in pixels from the top-left corner, y down
/// (unlike a [`Screen`]'s logical coordinates). The pixels are stored in
/// [`data`](Image::data) row by row from the top, three bytes (red, green,
/// blue) each, with no padding: pixel `(x, y)` starts at byte
/// `(y × width + x) × 3`.
///
/// Get one from [`Screen::to_image`], [`Teletext::render`](crate::teletext::Teletext::render),
/// [`Image::load_png`] or [`Image::new`]; draw one onto a screen with
/// [`Screen::draw_image`]; add one to an animation with
/// [`Animation::push_image`].
///
/// # Examples
///
/// ```
/// use pixel_art::{Image, Rgb};
///
/// let mut img = Image::new(4, 2);
/// img.set(3, 1, Rgb(255, 128, 0));
/// assert_eq!(img.get(3, 1), Rgb(255, 128, 0));
/// assert_eq!(img.data.len(), 4 * 2 * 3);
/// assert_eq!(&img.data[21..24], &[255, 128, 0]);    // (1 × 4 + 3) × 3 = 21
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Image {
    /// Width in pixels.
    pub width: u32,
    /// Height in pixels.
    pub height: u32,
    /// The pixel bytes: `width × height × 3` of them, `[r, g, b]` for each
    /// pixel, rows from top to bottom, each row from left to right.
    ///
    /// If you change [`width`](Image::width) or [`height`](Image::height)
    /// directly, keep this length in step.
    pub data: Vec<u8>,
}

impl Image {
    /// A black image of the given size: every byte of
    /// [`data`](Image::data) 0.
    ///
    /// The byte count `width × height × 3` is computed as a `u32`, so it
    /// must stay below 2³² (about 1.4 billion pixels); debug builds panic
    /// if it overflows.
    pub fn new(width: u32, height: u32) -> Image {
        Image { width, height, data: vec![0; (width * height * 3) as usize] }
    }

    /// The colour of pixel `(x, y)`, counted from the top-left corner.
    ///
    /// # Panics
    ///
    /// Panics if `y × width + x` is not less than `width × height`, which
    /// includes any `y` ≥ `height`. The coordinates are not checked
    /// separately: an `x` past the right edge on any row but the last reads
    /// pixel `x − width` of the next row instead.
    pub fn get(&self, x: u32, y: u32) -> Rgb {
        let i = ((y * self.width + x) * 3) as usize;
        Rgb(self.data[i], self.data[i + 1], self.data[i + 2])
    }

    /// Set the colour of pixel `(x, y)`, counted from the top-left corner.
    ///
    /// # Panics
    ///
    /// As [`get`](Image::get): panics if `y × width + x` is not less than
    /// `width × height`; an `x` past the right edge writes into the next
    /// row instead.
    pub fn set(&mut self, x: u32, y: u32, c: Rgb) {
        let i = ((y * self.width + x) * 3) as usize;
        self.data[i] = c.0;
        self.data[i + 1] = c.1;
        self.data[i + 2] = c.2;
    }

    /// Encode as an 8-bit RGB PNG in memory.
    ///
    /// # Errors
    ///
    /// [`Error::PngEncode`] if encoding fails.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Image;
    ///
    /// let png = Image::new(8, 8).to_png().unwrap();
    /// assert_eq!(&png[..8], b"\x89PNG\r\n\x1a\n"); // the PNG signature
    /// ```
    pub fn to_png(&self) -> Result<Vec<u8>> {
        let mut out = Vec::new();
        self.write_png(&mut out)?;
        Ok(out)
    }

    /// Encode as an 8-bit RGB PNG (no alpha) and write it to `w`: a file, a
    /// `Vec<u8>`, a socket, anything that implements [`Write`].
    ///
    /// The writer is used as given; wrap a [`File`] in a [`BufWriter`] for
    /// speed (as [`save_png`](Image::save_png) does).
    ///
    /// # Errors
    ///
    /// [`Error::PngEncode`], which includes I/O errors from the writer.
    pub fn write_png<W: Write>(&self, w: W) -> Result<()> {
        let mut enc = png::Encoder::new(w, self.width, self.height);
        enc.set_color(png::ColorType::Rgb);
        enc.set_depth(png::BitDepth::Eight);
        let mut writer = enc.write_header()?;
        writer.write_image_data(&self.data)?;
        writer.finish()?;
        Ok(())
    }

    /// Save as an 8-bit RGB PNG file at `path`, creating or replacing it.
    ///
    /// # Errors
    ///
    /// [`Error::Io`] if the file can't be created (for example because its
    /// directory doesn't exist), or [`Error::PngEncode`] if writing fails.
    pub fn save_png(&self, path: impl AsRef<Path>) -> Result<()> {
        let f = BufWriter::new(File::create(path)?);
        self.write_png(f)
    }

    /// Load a PNG file as an RGB image.
    ///
    /// Every PNG colour type and bit depth is accepted: greyscale,
    /// greyscale with alpha, RGB, RGBA and palette images, at 1 to 16 bits
    /// per channel. 16-bit channels are cut to 8 bits; palettes, greys and
    /// `tRNS` transparency are expanded to colour and alpha. Alpha is
    /// composited onto black: each channel is multiplied by `alpha / 255`,
    /// so fully transparent pixels become black. For an animated PNG only
    /// the first frame is read.
    ///
    /// Draw the result onto a screen, reduced to its palette, with
    /// [`Screen::draw_image`].
    ///
    /// # Errors
    ///
    /// [`Error::Io`] if the file can't be opened or read,
    /// [`Error::PngDecode`] if it isn't a valid PNG, or [`Error::Invalid`] if
    /// it is too large to decode into memory.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use pixel_art::prelude::*;
    ///
    /// let photo = Image::load_png("photo.png")?;
    /// let mut s = Screen::new(2);
    /// s.set_dither(Dither::FloydSteinberg);
    /// s.draw_image(&photo, 0, 0, 1280, 1024);
    /// # Ok::<(), pixel_art::Error>(())
    /// ```
    pub fn load_png(path: impl AsRef<Path>) -> Result<Image> {
        let f = std::io::BufReader::new(File::open(path)?);
        Image::read_png(f)
    }

    /// Decode a PNG from any buffered, seekable reader, such as a
    /// `BufReader<File>` or a `std::io::Cursor` over bytes in memory.
    ///
    /// Converts exactly as [`load_png`](Image::load_png) does: every colour
    /// type and bit depth accepted, reduced to 8-bit RGB, alpha composited
    /// onto black, first frame only.
    ///
    /// # Errors
    ///
    /// [`Error::PngDecode`] if the data isn't a valid PNG (or reading
    /// fails), or [`Error::Invalid`] if it is too large to decode into
    /// memory.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{Image, Rgb};
    /// use std::io::Cursor;
    ///
    /// let mut img = Image::new(2, 1);
    /// img.set(1, 0, Rgb(255, 128, 0));
    /// let bytes = img.to_png().unwrap();
    /// let back = Image::read_png(Cursor::new(bytes)).unwrap();
    /// assert_eq!(back, img);                     // a lossless round trip
    /// ```
    pub fn read_png<R: std::io::BufRead + std::io::Seek>(r: R) -> Result<Image> {
        let mut dec = png::Decoder::new(r);
        dec.set_transformations(png::Transformations::normalize_to_color8());
        let mut reader = dec.read_info()?;
        let size = reader
            .output_buffer_size()
            .ok_or_else(|| Error::Invalid("PNG too large".into()))?;
        let mut buf = vec![0; size];
        let info = reader.next_frame(&mut buf)?;
        let (w, h) = (info.width, info.height);
        let mut img = Image::new(w, h);
        let ch = match info.color_type {
            png::ColorType::Grayscale => 1,
            png::ColorType::GrayscaleAlpha => 2,
            png::ColorType::Rgb => 3,
            png::ColorType::Rgba => 4,
            png::ColorType::Indexed => 3,
        };
        for y in 0..h {
            for x in 0..w {
                let i = (y as usize * info.line_size) + x as usize * ch;
                let px = &buf[i..i + ch];
                let (r, g, b, a) = match ch {
                    1 => (px[0], px[0], px[0], 255),
                    2 => (px[0], px[0], px[0], px[1]),
                    3 => (px[0], px[1], px[2], 255),
                    _ => (px[0], px[1], px[2], px[3]),
                };
                let k = a as f64 / 255.0;
                img.set(x, y, Rgb(r, g, b).scale(k));
            }
        }
        Ok(img)
    }
}

/// Render indexed pixels to RGB with block scaling, border and scanlines.
pub(crate) fn render(
    pix: &[u8],
    w: u32,
    h: u32,
    palette: &[Rgb],
    aspect: (u32, u32),
    opts: &Export,
) -> Image {
    let (bw, bh) = opts.block(aspect);
    let border = opts.border;
    let out_w = w * bw + 2 * border;
    let out_h = h * bh + 2 * border;
    let mut img = Image::new(out_w, out_h);
    let dark = opts.scanlines.filter(|_| bh >= 2).map(|k| 1.0 - k.clamp(0.0, 1.0));
    let dim: Vec<Rgb> = palette.iter().map(|c| c.scale(dark.unwrap_or(1.0))).collect();
    let row_bytes = (out_w * 3) as usize;
    for y in 0..h {
        for sub in 0..bh {
            let oy = border + y * bh + sub;
            let use_dim = dark.is_some() && sub >= bh.div_ceil(2);
            let start = oy as usize * row_bytes + (border * 3) as usize;
            let mut i = start;
            for x in 0..w {
                let c = pix[(y * w + x) as usize] as usize;
                let rgb = if use_dim { dim[c] } else { palette[c] };
                for _ in 0..bw {
                    img.data[i] = rgb.0;
                    img.data[i + 1] = rgb.1;
                    img.data[i + 2] = rgb.2;
                    i += 3;
                }
            }
        }
    }
    img
}

impl Screen {
    /// Render the screen to an RGB [`Image`] with the given settings.
    ///
    /// Each pixel's logical colour is looked up in the current palette (for
    /// flashing colours, in phase [`opts.flash_phase`](Export::flash_phase)),
    /// enlarged to a block of output pixels, and the border and scanlines
    /// are added. See [`Export`] for the output size: BBC modes give
    /// 1280×1024 with `Export::default()`. The screen itself is not
    /// changed.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(1);                    // 320×256, colours 0–3
    /// s.palette_rgb(1, Rgb::hex(0xFF8800));
    /// s.gcol(0, 1).rect_fill(0, 0, 1280, 1024);
    /// let img = s.to_image(&Export::native());
    /// assert_eq!((img.width, img.height), (320, 256));
    /// assert_eq!(img.get(0, 0), Rgb(0xFF, 0x88, 0x00));
    /// ```
    pub fn to_image(&self, opts: &Export) -> Image {
        let pal = self.palette_rgb_list(opts.flash_phase);
        render(&self.pix, self.spec.width, self.spec.height, &pal, self.spec.pixel_aspect, opts)
    }

    /// Save as a PNG file with the default settings, creating or replacing
    /// it: scale 2, real pixel shape, no border, flash phase `false`.
    ///
    /// BBC modes come out at 1280×1024; a `ModeSpec::new(w, h, n)` screen
    /// at 2w×2h. Use [`save_png_with`](Screen::save_png_with) for other
    /// settings.
    ///
    /// # Errors
    ///
    /// [`Error::Io`] if the file can't be created (for example because its
    /// directory doesn't exist), or [`Error::PngEncode`] if writing fails.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, YELLOW).circle_fill(640, 512, 200);
    /// s.save_png("sun.png")?;                        // 1280×1024
    /// # Ok::<(), pixel_art::Error>(())
    /// ```
    pub fn save_png(&self, path: impl AsRef<Path>) -> Result<()> {
        self.to_image(&Export::default()).save_png(path)
    }

    /// Save as a PNG file with the given [`Export`] settings, creating or
    /// replacing it.
    ///
    /// # Errors
    ///
    /// As [`save_png`](Screen::save_png): [`Error::Io`] or
    /// [`Error::PngEncode`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use pixel_art::prelude::*;
    ///
    /// let s = Screen::new(2);
    /// s.save_png_with("small.png", &Export::scale(1))?;  // 640×512
    /// s.save_png_with("crt.png", &Export::crt())?;       // 1344×1088
    /// # Ok::<(), pixel_art::Error>(())
    /// ```
    pub fn save_png_with(&self, path: impl AsRef<Path>, opts: &Export) -> Result<()> {
        self.to_image(opts).save_png(path)
    }

    /// Encode as PNG bytes in memory with the default settings (as
    /// [`save_png`](Screen::save_png): 1280×1024 for BBC modes).
    ///
    /// # Errors
    ///
    /// [`Error::PngEncode`] if encoding fails.
    pub fn to_png(&self) -> Result<Vec<u8>> {
        self.to_image(&Export::default()).to_png()
    }

    /// True if any logical colour is currently mapped to a flashing
    /// physical colour (BBC colours 8–15, or one set with
    /// [`palette_flash`](Screen::palette_flash)).
    ///
    /// Only the palette is checked, not whether such a colour is actually
    /// on the screen. MODE 2's default palette maps logical colours 8–15 to
    /// the flashing colours, so a fresh MODE 2 screen returns true.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// assert!(Screen::new(2).has_flashing());        // logical 8–15 flash
    /// let mut s = Screen::new(1);
    /// assert!(!s.has_flashing());
    /// s.palette(1, bbc::FLASH_RED_CYAN);
    /// assert!(s.has_flashing());
    /// ```
    pub fn has_flashing(&self) -> bool {
        self.palette.iter().any(|p| p.is_flashing())
    }

    /// Save a looping animated GIF that alternates the two flash phases,
    /// like the real hardware: phase `false` then phase `true`, half a
    /// second (50 hundredths) each, the BBC's default flash rate.
    ///
    /// Uses `opts` for the size ([`scale`](Export::scale),
    /// [`square_pixels`](Export::square_pixels) and
    /// [`border`](Export::border)); its `scanlines` and `flash_phase` are
    /// ignored. Both frames are saved even if nothing flashes (see
    /// [`has_flashing`](Screen::has_flashing)).
    ///
    /// # Errors
    ///
    /// [`Error::Io`] if the file can't be created, [`Error::Gif`] if
    /// encoding fails, or [`Error::Invalid`] if the image would be more
    /// than 65 535 pixels wide or tall.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, bbc::FLASH_YELLOW_BLUE).text_centred(640, 512, "INSERT COIN", 1, 2);
    /// s.save_flashing_gif("coin.gif", &Export::scale(1))?;
    /// # Ok::<(), pixel_art::Error>(())
    /// ```
    pub fn save_flashing_gif(&self, path: impl AsRef<Path>, opts: &Export) -> Result<()> {
        let mut anim = Animation::new(opts.clone());
        anim.push_phase(self, false, 50);
        anim.push_phase(self, true, 50);
        anim.save_gif(path)
    }
}

/// A sequence of frames to save as an animated GIF.
///
/// Create one with [`Animation::new`], capture frames as you draw with
/// [`push`](Animation::push) (or [`push_phase`](Animation::push_phase), or
/// [`push_image`](Animation::push_image) for a ready-made [`Image`]), then
/// write it with [`save_gif`](Animation::save_gif) or
/// [`write_gif`](Animation::write_gif).
///
/// * **Frames remember the palette.** A frame stores the screen's pixels
///   *and* its palette at the moment of capture, and each GIF frame gets
///   its own colour table. So palette changes between frames are recorded:
///   colour cycling (changing [`Screen::palette`] between pushes without
///   redrawing anything) works, and costs nothing.
/// * **Delays** are in hundredths of a second (centiseconds): 50 is half
///   a second, 4 gives 25 frames per second. Many viewers show very short
///   delays (0 or 1) more slowly, often as 10.
/// * **Looping** is forever by default; [`play_once`](Animation::play_once)
///   makes it play once.
/// * **Size.** The GIF's size comes from the first frame and the
///   [`Export`] settings given to [`new`](Animation::new) (`scale`,
///   `square_pixels` and `border`; `scanlines` and `flash_phase` are
///   ignored). Every frame must have the same width and height in pixels
///   as the first, or writing fails with [`Error::Invalid`]; every frame is
///   enlarged using the first frame's pixel aspect.
/// * **Colours.** A GIF frame holds at most 256 colours. A screen frame
///   uses its logical colours (at most 256) plus an extra black entry for
///   the border when there is room; a frame using all 256 logical colours
///   uses logical colour 0's colour for the border instead.
///   [`push_image`](Animation::push_image) reduces an image to 256 colours.
///
/// # Examples
///
/// Palette cycling: draw once, then recolour between frames.
///
/// ```
/// use pixel_art::prelude::*;
///
/// let mut s = Screen::new(2);
/// s.gcol(0, 1).circle_fill(640, 512, 300);       // drawn once, in logical 1
/// let mut anim = Animation::new(Export::native());
/// for c in [RED, GREEN, BLUE] {
///     s.palette(1, c);                           // recolour without redrawing
///     anim.push(&s, 25);                         // a quarter of a second each
/// }
/// assert_eq!(anim.len(), 3);
/// let mut gif = Vec::new();
/// anim.write_gif(&mut gif).unwrap();
/// assert_eq!(&gif[..6], b"GIF89a");
/// ```
///
/// Saving to a file: `anim.save_gif("cycle.gif")?`.
#[derive(Clone, Debug)]
pub struct Animation {
    export: Export,
    frames: Vec<Frame>,
    looping: bool,
}

#[derive(Clone, Debug)]
struct Frame {
    w: u32,
    h: u32,
    aspect: (u32, u32),
    pix: Vec<u8>,
    palette: Vec<Rgb>,
    delay_cs: u16,
}

impl Animation {
    /// An empty animation, looping forever, whose frames will be enlarged
    /// with the given export settings.
    ///
    /// The [`scale`](Export::scale), [`square_pixels`](Export::square_pixels)
    /// and [`border`](Export::border) settings apply;
    /// [`scanlines`](Export::scanlines) and
    /// [`flash_phase`](Export::flash_phase) are ignored. A MODE 2 screen
    /// gives a 640×512 GIF with `Export::scale(1)`, 1280×1024 with
    /// `Export::default()` and 160×256 with `Export::native()`.
    pub fn new(export: Export) -> Animation {
        Animation { export, frames: Vec::new(), looping: true }
    }

    /// Make the GIF play once and stop on its last frame, instead of
    /// looping forever. Takes and returns the animation, for chaining after
    /// [`new`](Animation::new).
    pub fn play_once(mut self) -> Animation {
        self.looping = false;
        self
    }

    /// Capture the screen as the next frame, shown for `delay_cs`
    /// hundredths of a second, with flashing colours in their first phase
    /// (phase `false`).
    ///
    /// Copies the pixels and resolves the current palette to RGB, so later
    /// drawing or palette changes don't affect this frame. Every frame must
    /// be the same size as the first when the GIF is written.
    pub fn push(&mut self, screen: &Screen, delay_cs: u16) -> &mut Self {
        self.push_phase(screen, false, delay_cs)
    }

    /// Capture the screen as the next frame, shown for `delay_cs`
    /// hundredths of a second, with flashing colours shown in phase
    /// `phase`: `false` for the first colour of each pair, `true` for the
    /// second.
    ///
    /// Otherwise the same as [`push`](Animation::push).
    pub fn push_phase(&mut self, screen: &Screen, phase: bool, delay_cs: u16) -> &mut Self {
        self.push_raw(
            screen.width(),
            screen.height(),
            screen.spec().pixel_aspect,
            screen.pixels().to_vec(),
            screen.palette_rgb_list(phase),
            delay_cs,
        )
    }

    pub(crate) fn push_raw(
        &mut self,
        w: u32,
        h: u32,
        aspect: (u32, u32),
        pix: Vec<u8>,
        palette: Vec<Rgb>,
        delay_cs: u16,
    ) -> &mut Self {
        self.frames.push(Frame { w, h, aspect, pix, palette, delay_cs });
        self
    }

    /// The number of frames captured so far.
    pub fn len(&self) -> usize {
        self.frames.len()
    }

    /// True if no frames have been captured yet (writing would fail with
    /// [`Error::Invalid`]).
    pub fn is_empty(&self) -> bool {
        self.frames.is_empty()
    }

    /// Encode the animation as a GIF and write it to `w`: a file, a
    /// `Vec<u8>`, anything that implements [`Write`].
    ///
    /// The writer is used as given; wrap a [`File`] in a [`BufWriter`] for
    /// speed (as [`save_gif`](Animation::save_gif) does).
    ///
    /// # Errors
    ///
    /// * [`Error::Invalid`] if there are no frames, if the output would be
    ///   more than 65 535 pixels wide or tall, or if a frame's size differs
    ///   from the first frame's. The size check happens frame by frame, so
    ///   the frames before the odd one out have already been written.
    /// * [`Error::Gif`] if encoding fails, including I/O errors from the
    ///   writer.
    pub fn write_gif<W: Write>(&self, w: W) -> Result<()> {
        let first = self.frames.first().ok_or_else(|| Error::Invalid("animation has no frames".into()))?;
        let (bw, bh) = self.export.block(first.aspect);
        let border = self.export.border;
        let out_w = first.w * bw + 2 * border;
        let out_h = first.h * bh + 2 * border;
        if out_w > u16::MAX as u32 || out_h > u16::MAX as u32 {
            return Err(Error::Invalid("GIF dimensions exceed 65535".into()));
        }
        let mut enc = gif::Encoder::new(w, out_w as u16, out_h as u16, &[])?;
        if self.looping {
            enc.set_repeat(gif::Repeat::Infinite)?;
        }
        for f in &self.frames {
            if (f.w, f.h) != (first.w, first.h) {
                return Err(Error::Invalid("all animation frames must be the same size".into()));
            }
            // Palette: the logical colours, plus black for the border if there is room.
            let mut pal: Vec<u8> = f.palette.iter().flat_map(|c| [c.0, c.1, c.2]).collect();
            let border_idx = if f.palette.len() < 256 {
                pal.extend_from_slice(&[0, 0, 0]);
                f.palette.len() as u8
            } else {
                0
            };
            let mut buf = vec![border_idx; (out_w * out_h) as usize];
            for y in 0..f.h {
                for sub in 0..bh {
                    let oy = border + y * bh + sub;
                    let mut i = (oy * out_w + border) as usize;
                    for x in 0..f.w {
                        let c = f.pix[(y * f.w + x) as usize];
                        for _ in 0..bw {
                            buf[i] = c;
                            i += 1;
                        }
                    }
                }
            }
            let mut frame = gif::Frame::from_palette_pixels(out_w as u16, out_h as u16, buf, pal, None);
            frame.delay = f.delay_cs;
            enc.write_frame(&frame)?;
        }
        Ok(())
    }

    /// Save as an animated GIF file at `path`, creating or replacing it.
    ///
    /// # Errors
    ///
    /// [`Error::Io`] if the file can't be created, plus everything
    /// [`write_gif`](Animation::write_gif) can return. If writing fails part
    /// way, a partial file is left behind.
    pub fn save_gif(&self, path: impl AsRef<Path>) -> Result<()> {
        let f = BufWriter::new(File::create(path)?);
        self.write_gif(f)
    }
}
