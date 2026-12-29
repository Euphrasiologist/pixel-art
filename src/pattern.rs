//! Fill patterns and ordered dithering.
//!
//! With only 2, 4 or 8 colours on screen, BBC artists made extra shades by
//! mixing colours in fine patterns. The Graphics Extension ROM called these
//! *extended colour fills* (ECFs). A [`Pattern`] is a small tile of logical
//! colours repeated across the screen, aligned to the pixel grid, and can be
//! used anywhere a colour can ([`Paint`]).

/// The 4×4 Bayer ordered-dither matrix (values 0–15).
pub const BAYER4: [[u8; 4]; 4] = [[0, 8, 2, 10], [12, 4, 14, 6], [3, 11, 1, 9], [15, 7, 13, 5]];

/// The 8×8 Bayer ordered-dither matrix (values 0–63).
pub const BAYER8: [[u8; 8]; 8] = [
    [0, 32, 8, 40, 2, 34, 10, 42],
    [48, 16, 56, 24, 50, 18, 58, 26],
    [12, 44, 4, 36, 14, 46, 6, 38],
    [60, 28, 52, 20, 62, 30, 54, 22],
    [3, 35, 11, 43, 1, 33, 9, 41],
    [51, 19, 59, 27, 49, 17, 57, 25],
    [15, 47, 7, 39, 13, 45, 5, 37],
    [63, 31, 55, 23, 61, 29, 53, 21],
];

/// How shaded fills turn a smooth value into a few colours.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Default)]
pub enum Dither {
    /// No dithering: hard bands of colour (posterised).
    None,
    /// 4×4 ordered dither: coarse, very "8-bit" crosshatch (17 levels per step).
    Bayer4,
    /// 8×8 ordered dither: finer (65 levels per step). The default.
    #[default]
    Bayer8,
    /// Hash-based random threshold: a grainy, film-like stipple.
    Noise,
    /// Two-colour checkerboard at the midpoint, solid elsewhere (3 levels).
    Checker,
    /// Floyd–Steinberg error diffusion. Used by
    /// [`paint_rgb`](crate::Screen::paint_rgb) and
    /// [`draw_image`](crate::Screen::draw_image); ramp shading treats it as
    /// [`Dither::Bayer8`].
    FloydSteinberg,
}

impl Dither {
    /// The threshold in `(0, 1)` this dither uses at pixel `(x, y)`.
    pub fn threshold(self, x: i32, y: i32) -> f64 {
        match self {
            Dither::None => 0.5,
            Dither::Bayer4 => {
                (BAYER4[y.rem_euclid(4) as usize][x.rem_euclid(4) as usize] as f64 + 0.5) / 16.0
            }
            Dither::Bayer8 | Dither::FloydSteinberg => {
                (BAYER8[y.rem_euclid(8) as usize][x.rem_euclid(8) as usize] as f64 + 0.5) / 64.0
            }
            Dither::Noise => {
                let mut h = (x as u32).wrapping_mul(0x9E37_79B1) ^ (y as u32).wrapping_mul(0x85EB_CA77);
                h ^= h >> 15;
                h = h.wrapping_mul(0x2C1B_3C6D);
                h ^= h >> 12;
                (h & 0xFFFF) as f64 / 65536.0 + 0.5 / 65536.0
            }
            Dither::Checker => {
                if (x + y).rem_euclid(2) == 0 {
                    0.25
                } else {
                    0.75
                }
            }
        }
    }

    /// Choose a colour from `ramp` for value `t` (0 = first colour,
    /// 1 = last) at pixel `(x, y)`, dithering between neighbouring entries.
    pub fn pick(self, ramp: &[u8], t: f64, x: i32, y: i32) -> u8 {
        assert!(!ramp.is_empty(), "colour ramp must not be empty");
        if ramp.len() == 1 || t.is_nan() {
            return ramp[0];
        }
        let p = t.clamp(0.0, 1.0) * (ramp.len() - 1) as f64;
        let i = (p.floor() as usize).min(ramp.len() - 2);
        let frac = p - i as f64;
        if frac > self.threshold(x, y) {
            ramp[i + 1]
        } else {
            ramp[i]
        }
    }
}

/// A small tile of logical colours repeated across the screen.
///
/// Patterns are anchored to the screen's pixel grid (cell `(0, 0)` is the
/// top-left pixel of the screen), just like the BBC's ECF patterns, so
/// neighbouring shapes filled with the same pattern join seamlessly.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Pattern {
    w: u32,
    h: u32,
    cells: Vec<u8>,
}

impl Pattern {
    /// A pattern from a row-major list of colours, top row first.
    pub fn new(w: u32, h: u32, cells: Vec<u8>) -> Pattern {
        assert!(w > 0 && h > 0, "pattern must have cells");
        assert_eq!(cells.len(), (w * h) as usize, "pattern needs w*h cells");
        Pattern { w, h, cells }
    }

    /// A pattern from rows of colours, top row first. All rows must be the
    /// same length.
    ///
    /// ```
    /// use pixel_art::Pattern;
    /// let bricks = Pattern::from_rows(&[
    ///     &[1, 1, 1, 0],
    ///     &[0, 0, 0, 0],
    ///     &[1, 0, 1, 1],
    ///     &[0, 0, 0, 0],
    /// ]);
    /// ```
    pub fn from_rows(rows: &[&[u8]]) -> Pattern {
        assert!(!rows.is_empty() && !rows[0].is_empty(), "pattern must have cells");
        let w = rows[0].len();
        assert!(rows.iter().all(|r| r.len() == w), "pattern rows must be equal length");
        Pattern::new(w as u32, rows.len() as u32, rows.concat())
    }

    /// A pattern drawn as text: each character is looked up in `key`.
    ///
    /// ```
    /// use pixel_art::Pattern;
    /// let p = Pattern::from_art("#.\n.#", &[('#', 1), ('.', 0)]);
    /// assert_eq!(p.at(1, 1), 1);
    /// ```
    pub fn from_art(art: &str, key: &[(char, u8)]) -> Pattern {
        let rows: Vec<Vec<u8>> = art
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty())
            .map(|l| {
                l.chars()
                    .map(|c| {
                        key.iter()
                            .find(|(k, _)| *k == c)
                            .map(|(_, v)| *v)
                            .unwrap_or_else(|| panic!("pattern character {c:?} not in key"))
                    })
                    .collect()
            })
            .collect();
        let refs: Vec<&[u8]> = rows.iter().map(|r| r.as_slice()).collect();
        Pattern::from_rows(&refs)
    }

    /// A single colour.
    pub fn solid(c: u8) -> Pattern {
        Pattern::new(1, 1, vec![c])
    }

    /// A checkerboard of two colours (the classic 50% dither).
    pub fn checker(a: u8, b: u8) -> Pattern {
        Pattern::new(2, 2, vec![a, b, b, a])
    }

    /// Horizontal stripes: rows alternate `a`, `b`.
    pub fn hstripes(a: u8, b: u8) -> Pattern {
        Pattern::new(1, 2, vec![a, b])
    }

    /// Vertical stripes: columns alternate `a`, `b`.
    pub fn vstripes(a: u8, b: u8) -> Pattern {
        Pattern::new(2, 1, vec![a, b])
    }

    /// Diagonal lines of colour `b` on `a`, one every `period` pixels.
    pub fn diagonal(a: u8, b: u8, period: u32) -> Pattern {
        let p = period.max(2);
        let mut cells = vec![a; (p * p) as usize];
        for i in 0..p {
            cells[(i * p + (p - 1 - i)) as usize] = b;
        }
        Pattern::new(p, p, cells)
    }

    /// An ordered dither mixing colour `b` into `a`: `level` 0 is all `a`,
    /// 1 is all `b`, 0.5 a checkerboard. Uses the 4×4 Bayer matrix, so there
    /// are 17 distinct levels.
    pub fn dither(a: u8, b: u8, level: f64) -> Pattern {
        let n = (level.clamp(0.0, 1.0) * 16.0).round() as u8;
        let mut cells = Vec::with_capacity(16);
        for row in BAYER4 {
            for v in row {
                cells.push(if v < n { b } else { a });
            }
        }
        Pattern::new(4, 4, cells)
    }

    /// Like [`Pattern::dither`] with the 8×8 matrix (65 levels).
    pub fn dither8(a: u8, b: u8, level: f64) -> Pattern {
        let n = (level.clamp(0.0, 1.0) * 64.0).round() as u8;
        let mut cells = Vec::with_capacity(64);
        for row in BAYER8 {
            for v in row {
                cells.push(if v < n { b } else { a });
            }
        }
        Pattern::new(8, 8, cells)
    }

    /// Width in pixels.
    pub fn width(&self) -> u32 {
        self.w
    }

    /// Height in pixels.
    pub fn height(&self) -> u32 {
        self.h
    }

    /// The colour at screen pixel `(x, y)` (pixel coordinates, y down).
    pub fn at(&self, x: i32, y: i32) -> u8 {
        let cx = x.rem_euclid(self.w as i32) as u32;
        let cy = y.rem_euclid(self.h as i32) as u32;
        self.cells[(cy * self.w + cx) as usize]
    }

    /// The first cell's colour, used where BBC semantics need "the"
    /// foreground colour of a patterned paint.
    pub fn primary(&self) -> u8 {
        self.cells[0]
    }

    /// Replace each colour through a function.
    pub fn map(&self, f: impl Fn(u8) -> u8) -> Pattern {
        Pattern::new(self.w, self.h, self.cells.iter().map(|&c| f(c)).collect())
    }
}

/// What to paint with: a plain colour or a pattern.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Paint {
    /// A single logical colour.
    Colour(u8),
    /// A repeating pattern of logical colours.
    Pattern(Pattern),
    /// One of the four ECF pattern slots (0–3), looked up when plotting.
    Ecf(u8),
}

impl From<u8> for Paint {
    fn from(c: u8) -> Paint {
        Paint::Colour(c)
    }
}

impl From<i32> for Paint {
    fn from(c: i32) -> Paint {
        Paint::Colour(c as u8)
    }
}

impl From<Pattern> for Paint {
    fn from(p: Pattern) -> Paint {
        Paint::Pattern(p)
    }
}

impl From<&Pattern> for Paint {
    fn from(p: &Pattern) -> Paint {
        Paint::Pattern(p.clone())
    }
}
