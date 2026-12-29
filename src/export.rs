//! Turning screens into PNG images and animated GIFs.

use crate::colour::Rgb;
use crate::screen::Screen;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Errors from saving or loading images.
#[derive(Debug)]
pub enum Error {
    /// A file could not be read or written.
    Io(std::io::Error),
    /// PNG encoding failed.
    PngEncode(png::EncodingError),
    /// PNG decoding failed.
    PngDecode(png::DecodingError),
    /// GIF encoding failed.
    Gif(gif::EncodingError),
    /// The request could not be carried out.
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

/// Result type for this crate's I/O.
pub type Result<T> = std::result::Result<T, Error>;

/// How to turn a screen into an image.
///
/// Each screen pixel becomes a block of `pixel_aspect × scale` output
/// pixels, so BBC modes come out at their true 4:3-ish proportions:
/// 640×512 at scale 1, 1280×1024 at the default scale of 2.
#[derive(Clone, Debug, PartialEq)]
pub struct Export {
    /// Multiplier on top of the mode's pixel aspect.
    pub scale: u32,
    /// Which phase of flashing colours to show.
    pub flash_phase: bool,
    /// Width of a black border around the picture, in output pixels.
    pub border: u32,
    /// Darken the lower part of each screen line by this fraction (0–1)
    /// for a CRT scanline look. `None` for flat pixels.
    pub scanlines: Option<f64>,
    /// Ignore the pixel aspect: one output pixel per screen pixel (times
    /// `scale`).
    pub square_pixels: bool,
}

impl Default for Export {
    fn default() -> Export {
        Export { scale: 2, flash_phase: false, border: 0, scanlines: None, square_pixels: false }
    }
}

impl Export {
    /// Default settings at a given scale.
    pub fn scale(scale: u32) -> Export {
        Export { scale: scale.max(1), ..Export::default() }
    }

    /// One output pixel per screen pixel: the raw framebuffer.
    pub fn native() -> Export {
        Export { scale: 1, square_pixels: true, ..Export::default() }
    }

    /// A CRT look: scanlines and a border.
    pub fn crt() -> Export {
        Export { scale: 2, border: 32, scanlines: Some(0.45), ..Export::default() }
    }

    /// Set the flash phase.
    pub fn phase(mut self, phase: bool) -> Export {
        self.flash_phase = phase;
        self
    }

    /// Set the border width.
    pub fn with_border(mut self, border: u32) -> Export {
        self.border = border;
        self
    }

    /// Set scanline darkening.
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

/// An RGB image: 3 bytes per pixel, row-major from the top-left.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Image {
    /// Width in pixels.
    pub width: u32,
    /// Height in pixels.
    pub height: u32,
    /// RGB bytes.
    pub data: Vec<u8>,
}

impl Image {
    /// A blank (black) image.
    pub fn new(width: u32, height: u32) -> Image {
        Image { width, height, data: vec![0; (width * height * 3) as usize] }
    }

    /// The colour at `(x, y)`.
    pub fn get(&self, x: u32, y: u32) -> Rgb {
        let i = ((y * self.width + x) * 3) as usize;
        Rgb(self.data[i], self.data[i + 1], self.data[i + 2])
    }

    /// Set the colour at `(x, y)`.
    pub fn set(&mut self, x: u32, y: u32, c: Rgb) {
        let i = ((y * self.width + x) * 3) as usize;
        self.data[i] = c.0;
        self.data[i + 1] = c.1;
        self.data[i + 2] = c.2;
    }

    /// Encode as PNG bytes.
    pub fn to_png(&self) -> Result<Vec<u8>> {
        let mut out = Vec::new();
        self.write_png(&mut out)?;
        Ok(out)
    }

    /// Write as PNG to any writer.
    pub fn write_png<W: Write>(&self, w: W) -> Result<()> {
        let mut enc = png::Encoder::new(w, self.width, self.height);
        enc.set_color(png::ColorType::Rgb);
        enc.set_depth(png::BitDepth::Eight);
        let mut writer = enc.write_header()?;
        writer.write_image_data(&self.data)?;
        writer.finish()?;
        Ok(())
    }

    /// Save as a PNG file.
    pub fn save_png(&self, path: impl AsRef<Path>) -> Result<()> {
        let f = BufWriter::new(File::create(path)?);
        self.write_png(f)
    }

    /// Load a PNG file (any colour type; alpha is composited onto black).
    pub fn load_png(path: impl AsRef<Path>) -> Result<Image> {
        let f = std::io::BufReader::new(File::open(path)?);
        Image::read_png(f)
    }

    /// Decode a PNG from any buffered reader.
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
    /// Render the screen to an RGB image.
    pub fn to_image(&self, opts: &Export) -> Image {
        let pal = self.palette_rgb_list(opts.flash_phase);
        render(&self.pix, self.spec.width, self.spec.height, &pal, self.spec.pixel_aspect, opts)
    }

    /// Save as PNG with default settings (BBC modes come out 1280×1024).
    pub fn save_png(&self, path: impl AsRef<Path>) -> Result<()> {
        self.to_image(&Export::default()).save_png(path)
    }

    /// Save as PNG with chosen settings.
    pub fn save_png_with(&self, path: impl AsRef<Path>, opts: &Export) -> Result<()> {
        self.to_image(opts).save_png(path)
    }

    /// Encode as PNG bytes with default settings.
    pub fn to_png(&self) -> Result<Vec<u8>> {
        self.to_image(&Export::default()).to_png()
    }

    /// True if any logical colour is currently set to flash.
    pub fn has_flashing(&self) -> bool {
        self.palette.iter().any(|p| p.is_flashing())
    }

    /// Save an animated GIF that alternates the two flash phases, like the
    /// real hardware (half a second each by default on the BBC).
    pub fn save_flashing_gif(&self, path: impl AsRef<Path>, opts: &Export) -> Result<()> {
        let mut anim = Animation::new(opts.clone());
        anim.push_phase(self, false, 50);
        anim.push_phase(self, true, 50);
        anim.save_gif(path)
    }
}

/// A sequence of frames to save as an animated GIF.
///
/// Capture frames with [`push`](Animation::push) as you draw; palette
/// changes between frames are recorded too, so colour-cycling effects work.
///
/// ```no_run
/// use pixel_art::{Animation, Export, Screen};
/// let mut s = Screen::new(2);
/// let mut anim = Animation::new(Export::default());
/// for i in 0..16u8 {
///     s.palette(1, i % 8);
///     s.gcol(0, 1).circle_fill(640, 512, 300);
///     anim.push(&s, 8);
/// }
/// anim.save_gif("cycle.gif").unwrap();
/// ```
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
    /// An empty animation rendered with the given export settings
    /// (scanlines are ignored in GIFs).
    pub fn new(export: Export) -> Animation {
        Animation { export, frames: Vec::new(), looping: true }
    }

    /// Play once instead of looping forever.
    pub fn play_once(mut self) -> Animation {
        self.looping = false;
        self
    }

    /// Capture the screen as a frame shown for `delay_cs` hundredths of a
    /// second, in flash phase 0.
    pub fn push(&mut self, screen: &Screen, delay_cs: u16) -> &mut Self {
        self.push_phase(screen, false, delay_cs)
    }

    /// Capture the screen in a particular flash phase.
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

    /// Number of frames captured.
    pub fn len(&self) -> usize {
        self.frames.len()
    }

    /// True if no frames have been captured.
    pub fn is_empty(&self) -> bool {
        self.frames.is_empty()
    }

    /// Write the GIF to any writer.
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

    /// Save as an animated GIF file.
    pub fn save_gif(&self, path: impl AsRef<Path>) -> Result<()> {
        let f = BufWriter::new(File::create(path)?);
        self.write_gif(f)
    }
}
