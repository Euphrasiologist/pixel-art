//! Fill patterns and ordered dithering.
//!
//! With only 2, 4 or 8 colours on screen, BBC artists made extra shades by
//! mixing colours in fine patterns. The Graphics Extension ROM called these
//! *extended colour fills* (ECFs). A [`Pattern`] is a small tile of logical
//! colours repeated across the screen, aligned to the pixel grid, and can be
//! used anywhere a colour can ([`Paint`]).
//!
//! # Dithering
//!
//! *Dithering* fakes colours the screen cannot show by mixing ones it can: an
//! area meant to be a quarter of the way from red to yellow is drawn with a
//! quarter of its pixels yellow and the rest red, spread out so the eye blends
//! them. This module provides it in two forms:
//!
//! * **Fixed mixes** ([`Pattern::dither`], [`Pattern::checker`], ...): one mix
//!   for a whole shape, used as a paint with [`Screen::fg`](crate::Screen::fg) or
//!   stored in an ECF slot.
//! * **Shading** ([`Dither`]): the screen's dither setting
//!   ([`Screen::set_dither`](crate::Screen::set_dither)), used by every shaded
//!   fill (gradients, spheres, stipples, density plots, fractals, lit 3D solids)
//!   to pick, pixel by pixel, between neighbouring colours of a colour ramp.
//!
//! ## How ordered (Bayer) dithering works
//!
//! An *ordered dither* gives every pixel a fixed threshold between 0 and 1, read
//! from a small matrix tiled across the screen ([`BAYER4`] or [`BAYER8`]). To draw
//! a fraction `f` of the way from colour A to colour B, each pixel takes B if `f`
//! is greater than its threshold, and A otherwise. The 16 thresholds in a 4×4
//! tile are 1/32, 3/32, ..., 31/32, each used once, so the share of B pixels
//! in every tile is `f` rounded to the nearest sixteenth: 17 possible mixes from
//! all-A to all-B (65 with the 8×8 matrix). The Bayer matrix orders the
//! thresholds so that each extra B pixel lands as far as possible from those
//! already on, giving the even crosshatch textures typical of 8-bit graphics.
//! These are the 4×4 tiles of [`Pattern::dither`] at three levels (`#` = B):
//!
//! ```text
//!  25%    50%    75%
//! #.#.   #.#.   ####
//! ....   .#.#   .#.#
//! #.#.   #.#.   ####
//! ....   .#.#   .#.#
//! ```
//!
//! # Patterns and ECFs
//!
//! A [`Pattern`] is anchored to the screen, not to the shape: cell (0, 0) is
//! always the screen's top-left pixel, so shapes filled with the same pattern join
//! without seams and moving the graphics origin does not shift the pattern. Paint
//! with one directly (`s.fg(Pattern::checker(RED, YELLOW))`), or store it in one
//! of the four ECF slots and select it BBC-style with `GCOL 16..` (see
//! [`Paint::Ecf`] for how slots, `GCOL` and `VDU 23` relate).

/// The 4×4 Bayer ordered-dither matrix (values 0–15).
///
/// Indexed `[y][x]` (row first). Each value 0–15 appears once; [`Dither::Bayer4`]
/// turns value `v` into the threshold `(v + 0.5) / 16` for every pixel `(x, y)`
/// with `x mod 4`, `y mod 4` at that position, and [`Pattern::dither`] colours a
/// cell with the second colour when `v` is below `round(level × 16)`.
pub const BAYER4: [[u8; 4]; 4] = [[0, 8, 2, 10], [12, 4, 14, 6], [3, 11, 1, 9], [15, 7, 13, 5]];

/// The 8×8 Bayer ordered-dither matrix (values 0–63).
///
/// Indexed `[y][x]` (row first). Each value 0–63 appears once; [`Dither::Bayer8`]
/// turns value `v` into the threshold `(v + 0.5) / 64`, and [`Pattern::dither8`]
/// colours a cell with the second colour when `v` is below `round(level × 64)`.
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
///
/// Shaded fills (gradients, spheres, [`stipple`](crate::Screen::stipple),
/// [`density`](crate::Screen::density), fractals, lit 3D solids, ...) work out a
/// smooth value for every pixel and then use the screen's `Dither` to choose
/// between the two nearest colours of a *ramp* (a list of logical colours). Set it
/// with [`Screen::set_dither`](crate::Screen::set_dither); the default is
/// [`Dither::Bayer8`]. See the [module documentation](crate::pattern) for how
/// ordered dithering works.
///
/// Every variant gives a per-pixel threshold ([`Dither::threshold`]); a pixel
/// takes the upper colour when the value's fraction between two ramp entries is
/// greater than the threshold ([`Dither::pick`]).
///
/// | Variant           | Mixes per colour pair | Look                                   |
/// |-------------------|-----------------------|----------------------------------------|
/// | `None`            | 2 (nearest colour)    | hard bands                             |
/// | `Bayer4`          | 17                    | coarse regular crosshatch (4×4 repeat) |
/// | `Bayer8`          | 65                    | finer regular crosshatch (8×8 repeat)  |
/// | `Noise`           | many (random)         | irregular grain, no visible grid       |
/// | `Checker`         | 3                     | solid, 50% checkerboard, solid         |
/// | `FloydSteinberg`  | (error diffusion)     | organic, grid-free; photos only        |
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
///
/// let mut s = Screen::new(2);
/// s.set_dither(Dither::Bayer4)
///  .gradient(0, 0, 1280, 1024, &[BLUE, CYAN, WHITE], 90); // blue at the bottom
/// assert_eq!(s.dither(), Dither::Bayer4);
/// ```
#[derive(Copy, Clone, Debug, PartialEq, Eq, Default)]
pub enum Dither {
    /// No dithering: hard bands of colour (posterised).
    ///
    /// The threshold is 0.5 everywhere, so each pixel simply takes whichever
    /// ramp colour is nearer (exactly halfway goes to the lower one). Smooth
    /// gradients become flat stripes with sharp edges. Use it for a bold poster or
    /// cel-shaded look, or when exact solid colours matter more than smoothness.
    None,
    /// 4×4 ordered dither: coarse, very "8-bit" crosshatch (17 levels per step).
    ///
    /// Threshold `(BAYER4[y mod 4][x mod 4] + 0.5) / 16` (see [`BAYER4`]). Between
    /// each pair of neighbouring ramp colours there are 17 mixes, from solid
    /// through dotted grids and checkerboards back to solid, and the texture
    /// repeats every 4 pixels. Chunky and very recognisable; looks most authentic in
    /// the low-resolution modes such as MODE 2.
    Bayer4,
    /// 8×8 ordered dither: finer (65 levels per step). The default.
    ///
    /// Threshold `(BAYER8[y mod 8][x mod 8] + 0.5) / 64` (see [`BAYER8`]). Gives
    /// smoother gradients than [`Bayer4`](Dither::Bayer4) with a subtler texture
    /// that repeats every 8 pixels.
    #[default]
    Bayer8,
    /// Hash-based random threshold: a grainy, film-like stipple.
    ///
    /// Each pixel's threshold is a pseudo-random number in (0, 1) computed from a
    /// hash of its `(x, y)` position. It is deterministic: the same pixel always
    /// gets the same threshold, so redrawing gives identical results and
    /// neighbouring shapes match. There is no visible grid, which suits organic
    /// subjects (clouds, mist, sand, nebulae), but small areas look noisier than
    /// with a Bayer dither.
    Noise,
    /// Two-colour checkerboard at the midpoint, solid elsewhere (3 levels).
    ///
    /// The threshold is 0.25 on pixels where `x + y` is even and 0.75 where it is
    /// odd. So between two ramp colours there are only three looks: all the lower
    /// colour (fraction ≤ 0.25), a 50% checkerboard (up to 0.75), and all the upper
    /// colour. Gives bold bands with a single dithered step between them, like a lot
    /// of hand-drawn BBC art.
    Checker,
    /// Floyd–Steinberg error diffusion. Used by
    /// [`paint_rgb`](crate::Screen::paint_rgb) and
    /// [`draw_image`](crate::Screen::draw_image); ramp shading treats it as
    /// [`Dither::Bayer8`].
    ///
    /// When reducing a full-colour picture to the palette, each pixel is set to the
    /// nearest palette colour and the difference (the error) is passed on to the
    /// pixels not yet drawn: 7/16 to the right, 3/16 below-left, 5/16 below and
    /// 1/16 below-right. The result has no grid pattern and keeps fine detail,
    /// which makes it the best choice for photographs. Everything that uses a
    /// threshold ([`threshold`](Dither::threshold), [`pick`](Dither::pick),
    /// stipples, gradients) uses the [`Bayer8`](Dither::Bayer8) thresholds instead.
    FloydSteinberg,
}

impl Dither {
    /// The threshold in `(0, 1)` this dither uses at pixel `(x, y)`.
    ///
    /// `x` and `y` are *pixel* coordinates (x right, y down from the screen's
    /// top-left), so the dither texture is anchored to the screen. A value whose
    /// fraction is greater than the threshold takes the upper colour (see
    /// [`Dither::pick`]); for a coverage value it means "paint this pixel" (as in
    /// [`Screen::stipple`](crate::Screen::stipple)).
    ///
    /// | Variant                     | Threshold                                     |
    /// |-----------------------------|-----------------------------------------------|
    /// | `None`                      | 0.5                                           |
    /// | `Bayer4`                    | `(BAYER4[y mod 4][x mod 4] + 0.5) / 16`       |
    /// | `Bayer8`, `FloydSteinberg`  | `(BAYER8[y mod 8][x mod 8] + 0.5) / 64`       |
    /// | `Noise`                     | hash of `(x, y)`, uniform in (0, 1)           |
    /// | `Checker`                   | 0.25 if `x + y` is even, else 0.75            |
    ///
    /// Negative coordinates wrap with the Euclidean remainder, so the pattern
    /// continues seamlessly off the top and left edges.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Dither;
    ///
    /// assert_eq!(Dither::None.threshold(3, 7), 0.5);
    /// assert_eq!(Dither::Bayer4.threshold(0, 0), 0.5 / 16.0);
    /// assert_eq!(Dither::Bayer4.threshold(4, 4), 0.5 / 16.0); // repeats every 4
    /// assert_eq!(Dither::Checker.threshold(1, 0), 0.75);
    /// let t = Dither::Noise.threshold(10, 20);
    /// assert!(t > 0.0 && t < 1.0);
    /// assert_eq!(t, Dither::Noise.threshold(10, 20)); // deterministic
    /// ```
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
    ///
    /// The ramp's colours are spread evenly over `0..=1`. With `p = t × (len − 1)`,
    /// the two candidates are `ramp[i]` and `ramp[i + 1]` where `i = floor(p)`
    /// (at most `len − 2`), and the result is `ramp[i + 1]` if the fraction
    /// `p − i` is greater than [`threshold(x, y)`](Dither::threshold), otherwise
    /// `ramp[i]`.
    ///
    /// # Arguments
    ///
    /// * `ramp` — logical colours, in order; must not be empty.
    /// * `t` — position along the ramp. Clamped to `0..=1`; `NaN` gives `ramp[0]`.
    /// * `x`, `y` — the pixel (pixel coordinates, y down), which selects the
    ///   threshold.
    ///
    /// A one-colour ramp always returns that colour.
    ///
    /// # Panics
    ///
    /// If `ramp` is empty.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Dither;
    ///
    /// let ramp = [0, 4, 7];
    /// assert_eq!(Dither::None.pick(&ramp, 0.0, 0, 0), 0);
    /// assert_eq!(Dither::None.pick(&ramp, 0.5, 0, 0), 4);
    /// assert_eq!(Dither::None.pick(&ramp, 1.0, 0, 0), 7);
    ///
    /// // t = 0.125 is a quarter of the way from 0 to 4: with the 4×4 Bayer
    /// // dither exactly 4 of every 16 pixels take colour 4.
    /// let fours = (0..4)
    ///     .flat_map(|y| (0..4).map(move |x| (x, y)))
    ///     .filter(|&(x, y)| Dither::Bayer4.pick(&ramp, 0.125, x, y) == 4)
    ///     .count();
    /// assert_eq!(fours, 4);
    /// ```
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
///
/// Pixel `(px, py)` (pixel coordinates, y down) is painted with cell
/// `(px mod width, py mod height)`. The graphics origin and the shape's position
/// make no difference. A tile can be any size from 1×1 up, and each cell is a
/// logical colour number; out-of-range numbers are wrapped to the screen's colour
/// count when plotted, and the current `GCOL` action applies to every pixel as
/// usual (so an EOR pattern toggles each pixel by its own cell's colour).
///
/// Use a pattern anywhere a colour can be used: [`Screen::fg`](crate::Screen::fg),
/// [`Screen::bg`](crate::Screen::bg), or an ECF slot with
/// [`Screen::set_ecf`](crate::Screen::set_ecf). It converts into a [`Paint`].
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
///
/// let mut s = Screen::new(2);
/// let p = Pattern::checker(RED, YELLOW);
/// s.fg(&p).rect_fill(0, 0, 640, 1024).rect_fill(640, 0, 640, 1024);
/// // Every pixel matches the pattern at its own screen position, so the two
/// // rectangles meet without a seam.
/// for (px, py) in [(0, 0), (79, 10), (80, 10), (159, 255)] {
///     assert_eq!(s.get_px(px, py), Some(p.at(px, py)));
/// }
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Pattern {
    /// Tile width in pixels (at least 1).
    w: u32,
    /// Tile height in pixels (at least 1).
    h: u32,
    /// `w × h` logical colours, row-major, top row first.
    cells: Vec<u8>,
}

impl Pattern {
    /// A pattern from a row-major list of colours, top row first.
    ///
    /// `cells[y * w + x]` is the colour of tile cell `(x, y)`, with y counting
    /// down.
    ///
    /// # Panics
    ///
    /// If `w` or `h` is 0, or `cells.len()` is not `w × h`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Pattern;
    /// let p = Pattern::new(3, 1, vec![1, 2, 3]); // vertical stripes, 3 colours
    /// assert_eq!((p.at(0, 0), p.at(1, 5), p.at(5, 9)), (1, 2, 3));
    /// ```
    pub fn new(w: u32, h: u32, cells: Vec<u8>) -> Pattern {
        assert!(w > 0 && h > 0, "pattern must have cells");
        assert_eq!(cells.len(), (w * h) as usize, "pattern needs w*h cells");
        Pattern { w, h, cells }
    }

    /// A pattern from rows of colours, top row first. All rows must be the
    /// same length.
    ///
    /// The tile is `rows[0].len()` wide and `rows.len()` tall.
    ///
    /// # Panics
    ///
    /// If there are no rows, the first row is empty, or the rows differ in length.
    ///
    /// ```
    /// use pixel_art::Pattern;
    /// let bricks = Pattern::from_rows(&[
    ///     &[1, 1, 1, 0],
    ///     &[0, 0, 0, 0],
    ///     &[1, 0, 1, 1],
    ///     &[0, 0, 0, 0],
    /// ]);
    /// assert_eq!((bricks.width(), bricks.height()), (4, 4));
    /// assert_eq!(bricks.at(3, 0), 0);
    /// ```
    pub fn from_rows(rows: &[&[u8]]) -> Pattern {
        assert!(!rows.is_empty() && !rows[0].is_empty(), "pattern must have cells");
        let w = rows[0].len();
        assert!(rows.iter().all(|r| r.len() == w), "pattern rows must be equal length");
        Pattern::new(w as u32, rows.len() as u32, rows.concat())
    }

    /// A pattern drawn as text: each character is looked up in `key`.
    ///
    /// The format:
    ///
    /// * `art` is split into lines, one line per tile row, top row first;
    /// * each line is trimmed of leading and trailing whitespace, so you can
    ///   indent the art to match your code;
    /// * lines that are empty after trimming are skipped (so the art can start
    ///   and end with a newline);
    /// * every remaining character is a cell, looked up in `key` as
    ///   `(character, logical colour)` pairs (the first match wins);
    /// * all rows must have the same number of characters.
    ///
    /// Because of the trimming, a space can only be a cell in the middle of a row;
    /// use visible characters such as `.` and `#`.
    ///
    /// # Panics
    ///
    /// If a character is not in `key`, there are no non-blank lines, or the rows
    /// differ in length.
    ///
    /// ```
    /// use pixel_art::Pattern;
    /// let p = Pattern::from_art("#.\n.#", &[('#', 1), ('.', 0)]);
    /// assert_eq!(p.at(1, 1), 1);
    ///
    /// let bricks = Pattern::from_art("
    ///     BBBB.BBB
    ///     ........
    ///     BBB.BBBB
    ///     ........
    /// ", &[('B', 1), ('.', 0)]);
    /// assert_eq!((bricks.width(), bricks.height()), (8, 4));
    /// assert_eq!(bricks.at(4, 0), 0);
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

    /// A single colour: a 1×1 tile, which paints exactly like the plain colour
    /// `c`.
    pub fn solid(c: u8) -> Pattern {
        Pattern::new(1, 1, vec![c])
    }

    /// A checkerboard of two colours (the classic 50% dither).
    ///
    /// A 2×2 tile `[a, b / b, a]`: pixel `(x, y)` gets `a` where `x + y` is even
    /// (including the screen's top-left pixel) and `b` where it is odd.
    ///
    /// ```
    /// use pixel_art::Pattern;
    /// let p = Pattern::checker(1, 2);
    /// assert_eq!((p.at(0, 0), p.at(1, 0), p.at(0, 1), p.at(1, 1)), (1, 2, 2, 1));
    /// ```
    pub fn checker(a: u8, b: u8) -> Pattern {
        Pattern::new(2, 2, vec![a, b, b, a])
    }

    /// Horizontal stripes: rows alternate `a`, `b`.
    ///
    /// A 1×2 tile: even pixel rows (counting down from the top, starting at 0) are
    /// `a`, odd rows `b`. Each stripe is one pixel tall (4 logical units in the BBC
    /// modes).
    pub fn hstripes(a: u8, b: u8) -> Pattern {
        Pattern::new(1, 2, vec![a, b])
    }

    /// Vertical stripes: columns alternate `a`, `b`.
    ///
    /// A 2×1 tile: even pixel columns (from the left, starting at 0) are `a`, odd
    /// columns `b`. Each stripe is one pixel wide.
    pub fn vstripes(a: u8, b: u8) -> Pattern {
        Pattern::new(2, 1, vec![a, b])
    }

    /// Diagonal lines of colour `b` on `a`, one every `period` pixels.
    ///
    /// A `period` × `period` tile (`period` is raised to at least 2) of `a` with a
    /// one-pixel line of `b` running from its bottom-left to its top-right corner,
    /// so the lines slope up to the right like `/`. Pixel `(x, y)` is `b` exactly
    /// when `(x mod period) + (y mod period) = period − 1`. On non-square pixels
    /// (MODE 0, 2 and 5) the lines are not at 45° on the final picture.
    ///
    /// ```
    /// use pixel_art::Pattern;
    /// let p = Pattern::diagonal(0, 1, 4);
    /// assert_eq!((p.at(3, 0), p.at(2, 1), p.at(0, 3)), (1, 1, 1));
    /// assert_eq!(p.at(0, 0), 0);
    /// ```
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
    ///
    /// `level` is clamped to `0..=1` and rounded to the nearest sixteenth,
    /// `n = round(level × 16)`; the 4×4 tile has `b` in the `n` cells whose
    /// [`BAYER4`] value is below `n` and `a` elsewhere. See the
    /// [module documentation](crate::pattern) for pictures of the 25%, 50% and 75%
    /// tiles. Matches what [`Dither::Bayer4`] shading draws at the same mix.
    ///
    /// ```
    /// use pixel_art::Pattern;
    /// let half = Pattern::dither(0, 1, 0.5);
    /// assert_eq!(half, Pattern::dither(0, 1, 0.51)); // rounds to 8/16
    /// assert_eq!((half.at(0, 0), half.at(1, 0)), (1, 0)); // a checkerboard
    /// assert_eq!(Pattern::dither(0, 1, 0.0).at(0, 0), 0);
    /// ```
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
    ///
    /// `level` is clamped to `0..=1` and rounded to the nearest 64th,
    /// `n = round(level × 64)`; the 8×8 tile has `b` in the `n` cells whose
    /// [`BAYER8`] value is below `n`. Finer steps and a subtler texture than the
    /// 4×4 version.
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

    /// Width of the tile in pixels.
    pub fn width(&self) -> u32 {
        self.w
    }

    /// Height of the tile in pixels.
    pub fn height(&self) -> u32 {
        self.h
    }

    /// The colour at screen pixel `(x, y)` (pixel coordinates, y down).
    ///
    /// Returns cell `(x mod width, y mod height)`, using the Euclidean remainder
    /// so negative coordinates continue the tiling. The value is the stored
    /// logical colour, not yet wrapped to any screen's colour count.
    pub fn at(&self, x: i32, y: i32) -> u8 {
        let cx = x.rem_euclid(self.w as i32) as u32;
        let cy = y.rem_euclid(self.h as i32) as u32;
        self.cells[(cy * self.w + cx) as usize]
    }

    /// The first cell's colour, used where BBC semantics need "the"
    /// foreground colour of a patterned paint.
    ///
    /// This is the top-left cell. When the graphics foreground or background is a
    /// pattern, it stands for the whole pattern wherever a single colour number is
    /// needed: the boundary and target colours of the `PLOT` flood fills
    /// (128–143) and line fills (72–79, 88–95, 104–111, 120–127), and the colour
    /// a block move (`PLOT 185`/189) leaves behind.
    pub fn primary(&self) -> u8 {
        self.cells[0]
    }

    /// Replace each colour through a function, giving a new pattern of the same
    /// size.
    ///
    /// ```
    /// use pixel_art::Pattern;
    /// let p = Pattern::checker(1, 2).map(|c| c + 4); // shift both colours
    /// assert_eq!(p, Pattern::checker(5, 6));
    /// ```
    pub fn map(&self, f: impl Fn(u8) -> u8) -> Pattern {
        Pattern::new(self.w, self.h, self.cells.iter().map(|&c| f(c)).collect())
    }
}

/// What to paint with: a plain colour or a pattern.
///
/// The graphics foreground and background of a [`Screen`](crate::Screen) are
/// `Paint`s: set them with [`Screen::fg`](crate::Screen::fg) /
/// [`Screen::bg`](crate::Screen::bg) (anything that converts into a `Paint`) or
/// with [`Screen::gcol`](crate::Screen::gcol), and read the foreground with
/// [`Screen::foreground`](crate::Screen::foreground). Whatever the paint, the
/// current `GCOL` action combines it with the screen.
///
/// Conversions: a `u8` or `i32` becomes [`Paint::Colour`] (an `i32` is cast with
/// `as u8`, so 256 becomes 0); a [`Pattern`] or `&Pattern` becomes
/// [`Paint::Pattern`].
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
///
/// let mut s = Screen::new(2);
/// s.fg(RED);
/// assert_eq!(s.foreground(), &Paint::Colour(RED));
/// s.fg(Pattern::checker(RED, BLUE));
/// assert!(matches!(s.foreground(), Paint::Pattern(_)));
/// s.gcol(16, 0); // GCOL 16,0: ECF pattern 1
/// assert_eq!(s.foreground(), &Paint::Ecf(0));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Paint {
    /// A single logical colour.
    ///
    /// Wrapped to the screen's colour count when set through
    /// [`Screen::fg`](crate::Screen::fg), [`Screen::bg`](crate::Screen::bg) or
    /// [`Screen::gcol`](crate::Screen::gcol).
    Colour(u8),
    /// A repeating pattern of logical colours.
    ///
    /// The pattern is stored in the paint itself, so later changes to the ECF
    /// slots do not affect it. Cells are wrapped to the screen's colour count when
    /// plotted.
    Pattern(Pattern),
    /// One of the four ECF pattern slots (0–3), looked up when plotting.
    ///
    /// Only the low two bits are used (`n AND 3`). The slot's pattern is read
    /// each time a pixel is plotted, so redefining the slot changes what later
    /// drawing produces (but not pixels already drawn). Slot numbers here count
    /// from 0, while BBC ECF patterns count from 1:
    ///
    /// | `Ecf(n)` | ECF pattern | `GCOL` action | `set_ecf` | Define with | Simple define |
    /// |---|---|---|---|---|---|
    /// | 0 | 1 | 16–31 | slot 1 | `VDU 23,2,b1,...,b8` | `VDU 23,12,c1,...,c8` |
    /// | 1 | 2 | 32–47 | slot 2 | `VDU 23,3,b1,...,b8` | `VDU 23,13,c1,...,c8` |
    /// | 2 | 3 | 48–63 | slot 3 | `VDU 23,4,b1,...,b8` | `VDU 23,14,c1,...,c8` |
    /// | 3 | 4 | 64–79 | slot 4 | `VDU 23,5,b1,...,b8` | `VDU 23,15,c1,...,c8` |
    ///
    /// ([`Screen::set_ecf`](crate::Screen::set_ecf) numbers its slots 1–4, like the
    /// BBC.)
    ///
    /// * `GCOL a,c` with `a` of 16 or more selects ECF pattern `a DIV 16`
    ///   (wrapping after 4) and uses `a AND 7` as the action; see
    ///   [`Screen::gcol`](crate::Screen::gcol).
    /// * `VDU 23,2..5` take eight bytes in BBC screen-memory format, one byte per
    ///   pixel row, giving an 8×8 tile in 2-colour modes, 4×8 in 4-colour modes
    ///   and 2×8 in 16-colour modes (in custom modes with other colour counts,
    ///   1×8 with each byte a colour number).
    /// * `VDU 23,12..15` take eight colour numbers forming a 2-wide, 4-tall tile,
    ///   row by row.
    /// * `VDU 23,11` restores all four default patterns.
    ///
    /// All the `VDU` forms are sent with [`Screen::vdu`](crate::Screen::vdu).
    Ecf(u8),
}

/// A plain logical colour: `Paint::from(3u8)` is `Paint::Colour(3)`.
impl From<u8> for Paint {
    fn from(c: u8) -> Paint {
        Paint::Colour(c)
    }
}

/// A plain logical colour from an integer literal, cast with `as u8` (so values
/// outside 0–255 wrap: 256 becomes 0, −1 becomes 255).
impl From<i32> for Paint {
    fn from(c: i32) -> Paint {
        Paint::Colour(c as u8)
    }
}

/// Paint with a pattern (moved into the paint).
impl From<Pattern> for Paint {
    fn from(p: Pattern) -> Paint {
        Paint::Pattern(p)
    }
}

/// Paint with a pattern (cloned into the paint).
impl From<&Pattern> for Paint {
    fn from(p: &Pattern) -> Paint {
        Paint::Pattern(p.clone())
    }
}
