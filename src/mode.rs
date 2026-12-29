//! Screen modes: resolution, colour depth and the logical coordinate system.

use crate::colour::{bbc_physical_set, Physical, Rgb};

/// Describes a screen mode.
///
/// The BBC graphics modes all share a 1280×1024 logical coordinate space
/// (origin bottom-left, y up) regardless of how many pixels they have, so a
/// picture drawn in one mode can be re-rendered in another. Each pixel
/// covers `x_units` × `y_units` logical units.
///
/// Get the standard modes with `ModeSpec::bbc(n)` or simply pass the mode
/// number to [`Screen::new`](crate::Screen::new). Make your own with
/// [`ModeSpec::new`].
#[derive(Clone, Debug, PartialEq)]
pub struct ModeSpec {
    /// The BBC mode number, if this is a standard mode.
    pub number: Option<u8>,
    /// Width in pixels.
    pub width: u32,
    /// Height in pixels.
    pub height: u32,
    /// Number of logical colours (2 to 256).
    pub colours: u16,
    /// Logical units per pixel horizontally.
    pub x_units: u32,
    /// Logical units per pixel vertically.
    pub y_units: u32,
    /// How many output pixels wide and tall each screen pixel is in an
    /// export at scale 1. This gives the BBC modes their correct aspect
    /// ratio: all of them export at 640×512.
    pub pixel_aspect: (u32, u32),
    /// The physical colours the hardware can show; `VDU 19` picks from
    /// these.
    pub physical: Vec<Physical>,
    /// The physical colour each logical colour starts as.
    pub default_map: Vec<u8>,
    /// Default text foreground colour.
    pub default_text_fg: u8,
}

impl ModeSpec {
    /// One of the BBC Micro's graphics modes: 0, 1, 2, 4 or 5.
    ///
    /// | Mode | Pixels  | Colours | Text  |
    /// |------|---------|---------|-------|
    /// | 0    | 640×256 | 2       | 80×32 |
    /// | 1    | 320×256 | 4       | 40×32 |
    /// | 2    | 160×256 | 16      | 20×32 |
    /// | 4    | 320×256 | 2       | 40×32 |
    /// | 5    | 160×256 | 4       | 20×32 |
    ///
    /// Modes 3 and 6 are text-only and map to the nearest graphics mode
    /// (0 and 4). For mode 7 use [`Teletext`](crate::teletext::Teletext).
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
        let default_text_fg = if colours == 16 { 7 } else { colours as u8 - 1 };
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
    /// ```
    /// use pixel_art::{ModeSpec, palettes};
    /// let spec = ModeSpec::new(320, 200, 16).with_palette(&palettes::C64);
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
            default_text_fg: colours as u8 - 1,
        }
    }

    /// Use these RGB colours as the physical palette. Logical colour `i`
    /// starts as `palette[i % len]`, and the number of logical colours
    /// becomes the palette length unless it was set larger.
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
        self.default_text_fg = self.colours as u8 - 1;
        self
    }

    /// Set the logical units per pixel. `ModeSpec::new(320, 256, 4)
    /// .with_units(4, 4)` gives a mode that shares the BBC 1280×1024
    /// coordinate space.
    pub fn with_units(mut self, x_units: u32, y_units: u32) -> ModeSpec {
        assert!(x_units > 0 && y_units > 0, "units must be positive");
        self.x_units = x_units;
        self.y_units = y_units;
        self
    }

    /// Set how many output pixels each screen pixel occupies at export
    /// scale 1, e.g. `(2, 1)` for wide pixels.
    pub fn with_pixel_aspect(mut self, w: u32, h: u32) -> ModeSpec {
        assert!(w > 0 && h > 0, "pixel aspect must be positive");
        self.pixel_aspect = (w, h);
        self
    }

    /// Width of the logical coordinate space.
    pub fn logical_width(&self) -> u32 {
        self.width * self.x_units
    }

    /// Height of the logical coordinate space.
    pub fn logical_height(&self) -> u32 {
        self.height * self.y_units
    }

    /// Text columns (characters are 8×8 pixels).
    pub fn text_cols(&self) -> u32 {
        (self.width / 8).max(1)
    }

    /// Text rows.
    pub fn text_rows(&self) -> u32 {
        (self.height / 8).max(1)
    }

    /// Mask applied to colour numbers (`colours - 1` for powers of two).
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
    pub(crate) fn pixels_per_byte(&self) -> u32 {
        match self.colours {
            2 => 8,
            4 => 4,
            16 => 2,
            _ => 1,
        }
    }
}

impl From<u8> for ModeSpec {
    fn from(n: u8) -> ModeSpec {
        ModeSpec::bbc(n)
    }
}

impl From<i32> for ModeSpec {
    fn from(n: i32) -> ModeSpec {
        ModeSpec::bbc(n as u8)
    }
}

impl From<&ModeSpec> for ModeSpec {
    fn from(m: &ModeSpec) -> ModeSpec {
        m.clone()
    }
}
