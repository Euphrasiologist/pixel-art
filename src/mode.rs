//! Screen modes: resolution, colour depth and the logical coordinate system.
//!
//! A *screen mode* fixes how many pixels a [`Screen`](crate::Screen) has, how many
//! colours each pixel can be, how many logical coordinate units each pixel covers
//! and what shape each pixel is in the exported picture. All of that is held in a
//! [`ModeSpec`], which you get from [`ModeSpec::bbc`] (the BBC Micro's own modes)
//! or [`ModeSpec::new`] (any size and colour count you like).
//!
//! # The BBC Micro's modes
//!
//! Pass a mode number to [`Screen::new`](crate::Screen::new) or
//! [`Screen::set_mode`](crate::Screen::set_mode), or call [`ModeSpec::bbc`]:
//!
//! | Mode | Pixels  | Colours | Units per pixel (x×y) | Text (cols×rows) | Pixel shape |
//! |------|---------|---------|-----------------------|------------------|-------------|
//! | 0    | 640×256 | 2       | 2×4                   | 80×32            | tall (1:2)  |
//! | 1    | 320×256 | 4       | 4×4                   | 40×32            | square      |
//! | 2    | 160×256 | 16      | 8×4                   | 20×32            | wide (2:1)  |
//! | 4    | 320×256 | 2       | 4×4                   | 40×32            | square      |
//! | 5    | 160×256 | 4       | 8×4                   | 20×32            | wide (2:1)  |
//!
//! Their default palettes (logical colour → [physical colour](crate::colour)) are:
//!
//! | Colours | Logical 0 | Logical 1 | Logical 2  | Logical 3 | Default foreground |
//! |---------|-----------|-----------|------------|-----------|--------------------|
//! | 2       | 0 black   | 7 white   |            |           | 1 (white)          |
//! | 4       | 0 black   | 1 red     | 3 yellow   | 7 white   | 3 (white)          |
//! | 16      | 0 black   | 1 red     | 2 green    | 3 yellow  | 7 (white)          |
//!
//! In the 16-colour mode every logical colour 0–15 starts as the physical colour
//! with the same number, so the [`bbc`](crate::bbc) constants (`RED`, `CYAN`, ...)
//! can be used directly as drawing colours. In the 2- and 4-colour modes they
//! cannot: in MODE 1, `GREEN` (2) draws logical colour 2, which is *yellow* until
//! you change the palette.
//!
//! * Modes 3 and 6 were text-only on the BBC (80×25 and 40×25 characters, with
//!   gaps between rows). Here they behave exactly like modes 0 and 4 (full
//!   graphics, 32 text rows); only [`ModeSpec::number`] differs.
//! * Mode 7 is teletext, a character-based display with no pixel graphics. Use
//!   [`Teletext`](crate::teletext::Teletext) for it; `ModeSpec::bbc(7)` panics.
//!
//! # Logical coordinates
//!
//! Drawing methods take *logical* coordinates: x to the right, y **up**, (0, 0) at
//! the bottom-left corner of the screen (before any graphics origin is applied,
//! see [`Screen::origin`](crate::Screen::origin)). Each pixel covers
//! [`x_units`](ModeSpec::x_units) × [`y_units`](ModeSpec::y_units) logical units,
//! so the logical space is [`logical_width`](ModeSpec::logical_width) ×
//! [`logical_height`](ModeSpec::logical_height): 1280×1024 in every BBC mode.
//!
//! Pixel column `px` (counted from the left) covers logical x from `px × x_units`
//! up to but not including `(px + 1) × x_units`. Pixel row `py` (counted *down*
//! from the top) covers logical y from `(height − 1 − py) × y_units` up to but not
//! including `(height − py) × y_units`. For example in MODE 2 logical x 0–7 all
//! fall in pixel column 0, and logical y 1020–1023 fall in the top row.
//!
//! # Colours
//!
//! A pixel holds a *logical colour*: a number from 0 to [`colours`](ModeSpec::colours)
//! − 1. Colour numbers outside that range are wrapped before use: when the colour
//! count is a power of two (2, 4, 16, 256, ...) only the low bits are kept
//! (`c AND (colours − 1)`, so 17 becomes 1 in MODE 2 and 5 becomes 1 in MODE 1);
//! otherwise the number is taken modulo the colour count. The palette then maps each
//! logical colour to one of the mode's [`physical`](ModeSpec::physical) colours.
//!
//! # Custom modes
//!
//! [`ModeSpec::new`] makes any size of screen with 2 to 256 colours, square pixels,
//! one logical unit per pixel and a grey palette. Chain the `with_*` methods to
//! change that:
//!
//! ```
//! use pixel_art::{palettes, ModeSpec, Screen};
//!
//! // A C64-like 320×200 screen that keeps a BBC-style coordinate range.
//! let spec = ModeSpec::new(320, 200, 16)
//!     .with_palette(&palettes::C64)
//!     .with_units(4, 5)
//!     .with_pixel_aspect(2, 2);
//! assert_eq!((spec.logical_width(), spec.logical_height()), (1280, 1000));
//! assert_eq!(spec.number, None);
//!
//! let s = Screen::new(&spec);
//! assert_eq!((s.width(), s.height(), s.colours()), (320, 200, 16));
//! ```

use crate::colour::{bbc_physical_set, Physical, Rgb};

/// Describes a screen mode: pixel size, colour count, logical units and palette.
///
/// The BBC graphics modes all share a 1280×1024 logical coordinate space
/// (origin bottom-left, y up) regardless of how many pixels they have, so a
/// picture drawn in one mode can be re-rendered in another. Each pixel
/// covers `x_units` × `y_units` logical units.
///
/// Get the standard modes with [`ModeSpec::bbc`] or simply pass the mode
/// number to [`Screen::new`](crate::Screen::new). Make your own with
/// [`ModeSpec::new`] and the `with_*` builder methods. See the
/// [module documentation](crate::mode) for a table of the BBC modes and an
/// explanation of how logical coordinates map to pixels.
///
/// All fields are public so a spec can be inspected or tweaked. A
/// [`Screen`](crate::Screen) takes its own copy when it is created or changes
/// mode, so editing a spec afterwards does not affect existing screens. Keep the
/// fields consistent: [`default_map`](ModeSpec::default_map) must have one
/// entry per logical colour, and `width`, `height`, `x_units` and `y_units` must
/// be non-zero.
///
/// # Examples
///
/// ```
/// use pixel_art::ModeSpec;
///
/// let m = ModeSpec::bbc(1);
/// assert_eq!((m.width, m.height, m.colours), (320, 256, 4));
/// assert_eq!((m.x_units, m.y_units), (4, 4));
/// assert_eq!(m.default_map, vec![0, 1, 3, 7]); // black, red, yellow, white
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct ModeSpec {
    /// The BBC mode number, if this is a standard mode.
    ///
    /// `Some(n)` for specs made by [`ModeSpec::bbc`] (including `Some(3)` and
    /// `Some(6)`, which draw exactly like modes 0 and 4); `None` for specs made by
    /// [`ModeSpec::new`]. It is informational only (it appears in the `Debug`
    /// output of a [`Screen`](crate::Screen)); changing it changes nothing else.
    pub number: Option<u8>,
    /// Width of the screen in pixels.
    ///
    /// 640, 320 or 160 in the BBC modes. Text columns are `width / 8`, because
    /// characters are 8 pixels wide (see [`ModeSpec::text_cols`]).
    pub width: u32,
    /// Height of the screen in pixels.
    ///
    /// 256 in all BBC modes. Text rows are `height / 8` (see
    /// [`ModeSpec::text_rows`]).
    pub height: u32,
    /// Number of logical colours (2 to 256): each pixel holds a value from 0 to
    /// `colours − 1`.
    ///
    /// 2, 4 or 16 in the BBC modes. Out-of-range colour numbers are wrapped to
    /// this range: by keeping the low bits (`c AND (colours − 1)`) when `colours`
    /// is a power of two, otherwise by taking `c` modulo `colours`. It also
    /// decides how the bitwise `GCOL` actions behave (see
    /// [`Screen::gcol`](crate::Screen::gcol)).
    pub colours: u16,
    /// Logical units per pixel horizontally.
    ///
    /// `1280 / width` in the BBC modes (2 in MODE 0, 4 in modes 1 and 4, 8 in
    /// modes 2 and 5); 1 for [`ModeSpec::new`]. Logical x from `px × x_units` up to
    /// (not including) `(px + 1) × x_units` falls in pixel column `px`.
    pub x_units: u32,
    /// Logical units per pixel vertically.
    ///
    /// 4 in every BBC mode (256 rows × 4 = 1024); 1 for [`ModeSpec::new`].
    pub y_units: u32,
    /// How many output pixels wide and tall each screen pixel is in an
    /// export at scale 1, as `(width, height)`.
    ///
    /// The exporter multiplies this by [`Export::scale`](crate::Export#structfield.scale)
    /// (and ignores it when [`Export::square_pixels`](crate::Export::square_pixels)
    /// is set). In the BBC modes it is `(640 / width, 2)`: `(1, 2)` in MODE 0
    /// (tall pixels), `(2, 2)` in modes 1 and 4 (square), `(4, 2)` in modes 2 and 5
    /// (wide). That gives every BBC mode its correct shape: all of them export
    /// at 640×512 at scale 1 and 1280×1024 at the default scale of 2.
    /// [`ModeSpec::new`] uses `(1, 1)`.
    pub pixel_aspect: (u32, u32),
    /// The physical colours the hardware can show; `VDU 19` picks from
    /// these.
    ///
    /// [`Screen::palette(l, p)`](crate::Screen::palette) makes logical colour `l`
    /// show as `physical[p % physical.len()]`. In the BBC modes this is the 16
    /// BBC colours in order (see [`bbc_physical`](crate::colour::bbc_physical)):
    /// 0–7 steady, 8–15 flashing. [`ModeSpec::new`] fills it with greys and
    /// [`ModeSpec::with_palette`] with the RGB colours you give.
    pub physical: Vec<Physical>,
    /// The physical colour each logical colour starts as: entry `i` is an index
    /// into [`physical`](ModeSpec::physical) for logical colour `i`.
    ///
    /// The screen's palette is rebuilt from this on creation, on a mode change
    /// and by [`Screen::reset_palette`](crate::Screen::reset_palette) (`VDU 20`).
    /// Its length is the number of palette entries, so it should equal
    /// [`colours`](ModeSpec::colours); indices are taken modulo `physical.len()`.
    /// BBC defaults: `[0, 7]` (2 colours), `[0, 1, 3, 7]` (4 colours) and
    /// `0..16` (16 colours).
    pub default_map: Vec<u8>,
    /// The logical colour that the text foreground (`COLOUR`) *and* the
    /// graphics foreground (`GCOL`) start as, and return to on `VDU 20`.
    ///
    /// 7 (white) in the 16-colour mode, `colours − 1` otherwise (also white with
    /// the default BBC palettes, and the lightest grey for [`ModeSpec::new`]). The
    /// text and graphics backgrounds always start as logical colour 0.
    pub default_text_fg: u8,
}

impl ModeSpec {
    /// One of the BBC Micro's screen modes: 0, 1, 2, 4 or 5 (3 and 6 are
    /// accepted as aliases of 0 and 4).
    ///
    /// | Mode | Pixels  | Colours | Units (x×y) | Text  | `pixel_aspect` | Default palette    |
    /// |------|---------|---------|-------------|-------|----------------|--------------------|
    /// | 0    | 640×256 | 2       | 2×4         | 80×32 | (1, 2)         | 0, 7               |
    /// | 1    | 320×256 | 4       | 4×4         | 40×32 | (2, 2)         | 0, 1, 3, 7         |
    /// | 2    | 160×256 | 16      | 8×4         | 20×32 | (4, 2)         | 0, 1, 2, ..., 15   |
    /// | 4    | 320×256 | 2       | 4×4         | 40×32 | (2, 2)         | 0, 7               |
    /// | 5    | 160×256 | 4       | 8×4         | 20×32 | (4, 2)         | 0, 1, 3, 7         |
    ///
    /// The default palette column lists the physical colour each logical colour
    /// starts as ([`default_map`](ModeSpec::default_map)): 0 black, 1 red, 3 yellow,
    /// 7 white; in MODE 2 logical `n` starts as physical `n`.
    ///
    /// Every mode has a 1280×1024 logical coordinate space, uses the 16 BBC
    /// physical colours ([`bbc_physical_set`]) and
    /// starts with white as the text and graphics foreground (logical 1, 3 or 7)
    /// and logical 0 (black) as the background.
    ///
    /// Modes 3 and 6 are text-only on the BBC; here they map to the nearest
    /// graphics mode (0 and 4) and keep their own number in
    /// [`number`](ModeSpec::number). For mode 7 use
    /// [`Teletext`](crate::teletext::Teletext).
    ///
    /// # BBC BASIC
    ///
    /// `MODE n`, or `VDU 22,n`. To change the mode of an existing screen use
    /// [`Screen::set_mode`](crate::Screen::set_mode).
    ///
    /// # Panics
    ///
    /// If `n` is 7 (MODE 7 is teletext) or greater than 7.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::ModeSpec;
    ///
    /// let m = ModeSpec::bbc(2);
    /// assert_eq!((m.width, m.height, m.colours), (160, 256, 16));
    /// assert_eq!((m.x_units, m.y_units), (8, 4));
    /// assert_eq!((m.logical_width(), m.logical_height()), (1280, 1024));
    /// assert_eq!((m.text_cols(), m.text_rows()), (20, 32));
    /// assert_eq!(m.pixel_aspect, (4, 2));
    /// assert_eq!(m.default_text_fg, 7);
    /// ```
    ///
    /// ```should_panic
    /// pixel_art::ModeSpec::bbc(7); // use pixel_art::teletext::Teletext instead
    /// ```
    pub fn bbc(n: u8) -> ModeSpec {
        let (width, colours) = match n {
            0 | 3 => (640, 2),
            1 => (320, 4),
            2 => (160, 16),
            4 | 6 => (320, 2),
            5 => (160, 4),
            7 => panic!("MODE 7 is teletext: use pixel_art::teletext::Teletext"),
            _ => panic!("no such BBC screen mode: {n}"),
        };
        let default_map: Vec<u8> = match colours {
            2 => vec![0, 7],
            4 => vec![0, 1, 3, 7],
            _ => (0..16).collect(),
        };
        let default_text_fg = if colours == 16 { 7 } else { (colours - 1) as u8 };
        ModeSpec {
            number: Some(n),
            width,
            height: 256,
            colours,
            x_units: 1280 / width,
            y_units: 4,
            pixel_aspect: (640 / width, 2),
            physical: bbc_physical_set(),
            default_map,
            default_text_fg,
        }
    }

    /// A custom mode with square pixels, one logical unit per pixel, and
    /// `colours` greys from black to white. Chain the `with_*` methods to
    /// change it.
    ///
    /// The result has:
    ///
    /// * [`number`](ModeSpec::number) `None`;
    /// * `x_units = y_units = 1`, so logical coordinates are pixel coordinates
    ///   measured *up* from the bottom-left (the logical space is `width` ×
    ///   `height`);
    /// * `pixel_aspect = (1, 1)`;
    /// * `colours` physical colours, evenly spaced greys from black to white
    ///   ([`palettes::grayscale`](crate::palettes::grayscale)), with logical colour
    ///   `i` starting as grey `i`;
    /// * the lightest grey (`colours − 1`) as the default foreground.
    ///
    /// # Arguments
    ///
    /// * `width`, `height` — size in pixels; both must be at least 1.
    /// * `colours` — number of logical colours, 2 to 256.
    ///
    /// # Panics
    ///
    /// If `width` or `height` is 0, or `colours` is outside `2..=256`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{palettes, ModeSpec};
    ///
    /// let spec = ModeSpec::new(320, 200, 16).with_palette(&palettes::C64);
    /// assert_eq!((spec.logical_width(), spec.logical_height()), (320, 200));
    ///
    /// let grey = ModeSpec::new(64, 64, 4);
    /// assert_eq!(grey.default_map, vec![0, 1, 2, 3]);
    /// assert_eq!(grey.default_text_fg, 3);
    /// ```
    pub fn new(width: u32, height: u32, colours: u16) -> ModeSpec {
        assert!(width > 0 && height > 0, "mode must have pixels");
        assert!((2..=256).contains(&colours), "colours must be between 2 and 256");
        let greys = crate::colour::palettes::grayscale(colours as usize);
        ModeSpec {
            number: None,
            width,
            height,
            colours,
            x_units: 1,
            y_units: 1,
            pixel_aspect: (1, 1),
            physical: greys.into_iter().map(Physical::Solid).collect(),
            default_map: (0..colours).map(|i| i as u8).collect(),
            default_text_fg: (colours - 1) as u8,
        }
    }

    /// Use these RGB colours as the physical palette, and make the number of
    /// logical colours match it.
    ///
    /// Precisely:
    ///
    /// * [`physical`](ModeSpec::physical) becomes `palette` (all steady colours);
    /// * if `palette` has 2 or more entries, [`colours`](ModeSpec::colours)
    ///   becomes `palette.len()` (larger *or smaller* than before); with a single
    ///   entry the colour count is left unchanged;
    /// * logical colour `i` starts as `palette[i % palette.len()]`
    ///   ([`default_map`](ModeSpec::default_map));
    /// * the default foreground becomes the last logical colour (`colours − 1`).
    ///
    /// Works on BBC modes too: `ModeSpec::bbc(2).with_palette(&palettes::C64)` is
    /// MODE 2's pixels with C64 colours (and `VDU 19` then picks from them).
    ///
    /// # Panics
    ///
    /// If `palette` is empty or has more than 256 entries.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{palettes, ModeSpec, Rgb};
    ///
    /// let spec = ModeSpec::new(160, 144, 16).with_palette(&palettes::GREEN_LCD);
    /// assert_eq!(spec.colours, 4); // shrinks to the palette's size
    /// assert_eq!(spec.physical[3].rgb(false), Rgb::hex(0x9BBC0F));
    /// ```
    pub fn with_palette(mut self, palette: &[Rgb]) -> ModeSpec {
        assert!(!palette.is_empty(), "palette must not be empty");
        assert!(palette.len() <= 256, "palette can hold at most 256 colours");
        self.physical = palette.iter().map(|&c| Physical::Solid(c)).collect();
        if palette.len() > 1 {
            self.colours = palette.len() as u16;
        }
        self.default_map = (0..self.colours)
            .map(|i| (i as usize % palette.len()) as u8)
            .collect();
        self.default_text_fg = (self.colours - 1) as u8;
        self
    }

    /// Set the logical units per pixel. `ModeSpec::new(320, 256, 4)
    /// .with_units(4, 4)` gives a mode that shares the BBC 1280×1024
    /// coordinate space.
    ///
    /// Larger units mean coarser pixels for the same coordinates: with
    /// `with_units(x, y)` each pixel covers `x` × `y` logical units and the logical
    /// space becomes `width × x` by `height × y`. This changes only how
    /// coordinates map to pixels, not how the export looks (see
    /// [`with_pixel_aspect`](ModeSpec::with_pixel_aspect) for that).
    ///
    /// # Panics
    ///
    /// If either value is 0.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{ModeSpec, Screen};
    ///
    /// let spec = ModeSpec::new(320, 256, 4).with_units(4, 4);
    /// assert_eq!((spec.logical_width(), spec.logical_height()), (1280, 1024));
    /// let s = Screen::new(spec);
    /// assert_eq!(s.to_pixel(1279, 0), (319, 255)); // bottom-right pixel
    /// ```
    pub fn with_units(mut self, x_units: u32, y_units: u32) -> ModeSpec {
        assert!(x_units > 0 && y_units > 0, "units must be positive");
        self.x_units = x_units;
        self.y_units = y_units;
        self
    }

    /// Set how many output pixels each screen pixel occupies at export
    /// scale 1, e.g. `(2, 1)` for wide pixels.
    ///
    /// Sets [`pixel_aspect`](ModeSpec::pixel_aspect) to `(w, h)`. It affects only
    /// exported images (PNG/GIF), not drawing or coordinates.
    ///
    /// # Panics
    ///
    /// If either value is 0.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::ModeSpec;
    ///
    /// // A 160×200 screen with wide pixels, like a C64 multicolour mode.
    /// let spec = ModeSpec::new(160, 200, 4).with_pixel_aspect(2, 1);
    /// assert_eq!(spec.pixel_aspect, (2, 1));
    /// ```
    pub fn with_pixel_aspect(mut self, w: u32, h: u32) -> ModeSpec {
        assert!(w > 0 && h > 0, "pixel aspect must be positive");
        self.pixel_aspect = (w, h);
        self
    }

    /// Width of the logical coordinate space: `width × x_units` (1280 in every BBC
    /// mode).
    pub fn logical_width(&self) -> u32 {
        self.width * self.x_units
    }

    /// Height of the logical coordinate space: `height × y_units` (1024 in every
    /// BBC mode).
    pub fn logical_height(&self) -> u32 {
        self.height * self.y_units
    }

    /// Text columns (characters are 8×8 pixels): `width / 8`, rounded down, and at
    /// least 1.
    ///
    /// 80 in MODE 0, 40 in modes 1 and 4, 20 in modes 2 and 5.
    pub fn text_cols(&self) -> u32 {
        (self.width / 8).max(1)
    }

    /// Text rows: `height / 8`, rounded down, and at least 1 (32 in every BBC
    /// mode).
    pub fn text_rows(&self) -> u32 {
        (self.height / 8).max(1)
    }

    /// Mask applied to colour numbers (`colours - 1` for powers of two).
    ///
    /// Wraps any colour number into `0..colours`: `c AND (colours − 1)` when the
    /// colour count is a power of two, `c % colours` otherwise.
    pub(crate) fn wrap_colour(&self, c: u32) -> u8 {
        let n = self.colours as u32;
        if n.is_power_of_two() {
            (c & (n - 1)) as u8
        } else {
            (c % n) as u8
        }
    }

    /// Pixels per byte of BBC screen memory (for decoding `VDU 23` pattern
    /// bytes): 8 in 2-colour modes, 4 in 4-colour, 2 in 16-colour.
    /// Other colour counts use 1 (each byte is a colour number).
    pub(crate) fn pixels_per_byte(&self) -> u32 {
        match self.colours {
            2 => 8,
            4 => 4,
            16 => 2,
            _ => 1,
        }
    }
}

/// A BBC mode number: `ModeSpec::from(2)` is [`ModeSpec::bbc(2)`](ModeSpec::bbc).
///
/// This is what lets [`Screen::new(2)`](crate::Screen::new) take a bare number.
/// Panics for 7 and above, as [`ModeSpec::bbc`] does.
impl From<u8> for ModeSpec {
    fn from(n: u8) -> ModeSpec {
        ModeSpec::bbc(n)
    }
}

/// A BBC mode number as an `i32` (the type of an unsuffixed integer literal), so
/// `Screen::new(2)` works without a `u8` suffix.
///
/// The number is converted with `as u8`, so values outside 0–255 wrap (258
/// becomes mode 2). Panics for 7 to 255, as [`ModeSpec::bbc`] does.
impl From<i32> for ModeSpec {
    fn from(n: i32) -> ModeSpec {
        ModeSpec::bbc(n as u8)
    }
}

/// Clones a borrowed spec, so `Screen::new(&spec)` keeps `spec` usable.
impl From<&ModeSpec> for ModeSpec {
    fn from(m: &ModeSpec) -> ModeSpec {
        m.clone()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{palettes, Export, Screen};

    #[test]
    fn full_256_colour_modes_work() {
        let spec = ModeSpec::new(16, 16, 256);
        assert_eq!(spec.default_text_fg, 255);
        let spec = ModeSpec::new(16, 16, 2).with_palette(&palettes::grayscale(256));
        assert_eq!((spec.colours, spec.default_text_fg), (256, 255));

        let mut s = Screen::new(spec);
        s.gcol(0, 255).rect_fill(0, 0, 8, 8);
        assert_eq!(s.pixel_at(0, 0), Some(255));
        let img = s.to_image(&Export::native());
        assert_eq!((img.width, img.height), (16, 16));
    }
}
