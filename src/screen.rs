//! The [`Screen`]: a framebuffer plus the BBC Micro's graphics and text
//! state (colours, actions, palette, windows, origin and cursors).
//!
//! A [`Screen`] plays the part of both the BBC Micro's screen memory and its *VDU
//! driver*, the part of the operating system that does all drawing and text
//! output. The drawing methods live in other modules ([`draw`](crate::draw),
//! [`plot`](crate::plot), [`shade`](crate::shade), [`vdu`](mod@crate::vdu), ...); this
//! module holds the state they all share and the methods that set it.
//!
//! # What a screen holds
//!
//! * **Mode**: a [`ModeSpec`] giving the size in pixels, the number of logical
//!   colours and the logical units per pixel. Chosen by [`Screen::new`] and
//!   [`Screen::set_mode`] (`MODE n`).
//! * **Framebuffer**: one *logical colour* number per pixel, row by row from the
//!   top-left ([`Screen::pixels`]). Pixels never hold RGB values; what they look
//!   like is decided by the palette when the picture is exported.
//! * **Palette**: for each logical colour, the [`Physical`] colour it shows as
//!   ([`Screen::palette`], `VDU 19`). Changing an entry recolours every pixel of
//!   that logical colour at once, including ones drawn earlier.
//! * **Graphics foreground and background**: each is a [`Paint`] (a colour or a
//!   pattern) plus an [`Action`] saying how it combines with what is already on
//!   screen (set, OR, AND, EOR, invert, ...). Set both with [`Screen::gcol`]
//!   (`GCOL`). Nearly every drawing method uses the foreground; [`Screen::clg`]
//!   and the background `PLOT` codes use the background.
//! * **Graphics origin**: the absolute logical point that all coordinates are
//!   measured from ([`Screen::origin`], `VDU 29`). Initially (0, 0), the
//!   bottom-left corner.
//! * **Graphics window**: a rectangle of pixels that all graphics are clipped to
//!   ([`Screen::graphics_window`], `VDU 24`). Initially the whole screen.
//! * **Graphics cursor and point history**: the last three points visited by
//!   `MOVE`, `DRAW`, every `PLOT` and most drawing methods. The newest is the
//!   *graphics cursor* ([`Screen::cursor`]). `PLOT` codes use the history: `DRAW`
//!   draws from the cursor, `PLOT 85` fills the triangle formed by the two
//!   previous points and the new one, and circles, arcs, ellipses and
//!   parallelograms use the earlier points as centres and corners.
//! * **Dot pattern**: the on/off bit pattern of dotted lines and its repeat
//!   length ([`Screen::set_dot_pattern`], `VDU 23,6`).
//! * **ECF patterns**: four pattern slots, selected with `GCOL 16..79`
//!   ([`Screen::set_ecf`]).
//! * **Dither**: how shaded fills mix colours ([`Screen::set_dither`]).
//! * **Font**: the 256 8×8 character shapes ([`Screen::define_char`], `VDU 23`).
//! * **Text state**: the text foreground and background colours
//!   ([`Screen::colour`], `COLOUR`), the text window, a rectangle of character
//!   cells that text is confined to ([`Screen::text_window`], `VDU 28`), and the
//!   text cursor where the next character goes ([`Screen::tab`]).
//! * **VDU 4 / VDU 5 switch**: whether [`Screen::print`] writes at the text cursor
//!   in the text colours (`VDU 4`, the default) or at the graphics cursor in the
//!   graphics foreground colour and action (`VDU 5`).
//! * **VDU queue**: any half-received multi-byte [`Screen::vdu`] command, and
//!   whether output is switched off by `VDU 21`.
//!
//! # Coordinates
//!
//! * **Logical coordinates** (`x`, `y`, any number type, see [`Coord`]) are used by
//!   almost every drawing method. x goes right and y goes **up**, measured from
//!   the graphics origin. In the BBC modes the screen is 1280×1024 logical units
//!   whatever its resolution ([`Screen::logical_size`]), and each pixel covers
//!   [`Screen::units`] logical units. Fractions are allowed.
//! * **Pixel coordinates** (`px`, `py`, `i32`) count whole pixels from the
//!   top-left pixel (0, 0), with y going **down**. Used by [`Screen::get_px`],
//!   [`Screen::set_px`], patterns and dithers.
//!
//! [`Screen::to_pixel`] maps a logical point to the pixel containing it, and
//! [`Screen::from_pixel`] gives the logical centre of a pixel.
//!
//! # Colours and actions
//!
//! Every pixel written by a drawing method is computed from the colour already
//! there (`S`) and the paint's colour at that pixel (`C`) using the current
//! action, then wrapped to the mode's colour count. The [`Screen::gcol`] docs have
//! the full table. A few methods bypass actions and windows and write colours
//! directly: [`Screen::set_px`], [`Screen::clear`], [`Screen::cls`] and `VDU 4`
//! text.
//!
//! # What resets what
//!
//! | Call | BBC | Resets |
//! |------|-----|--------|
//! | [`Screen::set_mode`] | `MODE n`, `VDU 22` | everything except the font and the dither |
//! | [`Screen::reset_palette`] | `VDU 20` | palette, graphics and text colours, actions |
//! | [`Screen::reset_windows`] | `VDU 26` | both windows, origin, text cursor |
//! | [`Screen::clg`] | `CLG`, `VDU 16` | graphics window pixels (to the background) |
//! | [`Screen::cls`] | `CLS`, `VDU 12` | text window pixels, text cursor |
//! | [`Screen::clear`] | — | all pixels |
//!
//! # Examples
//!
//! ```
//! use pixel_art::prelude::*;
//!
//! let mut s = Screen::new(1);                 // MODE 1: 320×256, 4 colours
//! s.palette(3, CYAN);                         // VDU 19,3,6,0,0,0
//! s.gcol(0, 128 + 1).clg();                   // GCOL 0,129: CLG (red background)
//! s.origin(640, 512);                         // VDU 29,640;512;
//! s.gcol(0, 3).circle_fill(0, 0, 200);        // a cyan disc at the new origin
//! assert_eq!(s.pixel_at(0, 0), Some(3));
//! assert_eq!(s.pixel_at(-600, -500), Some(1));
//! ```

use crate::colour::{Physical, Rgb};
use crate::font::{Font, Glyph};
use crate::mode::ModeSpec;
use crate::pattern::{Dither, Paint, Pattern};
use crate::raster::{PixelSet, PxRect, Span};

/// Anything usable as a coordinate: all integer and float types.
///
/// Drawing methods take `impl Coord`, so `s.draw(640, 512)` and
/// `s.draw(x * 1.5, y)` both work.
///
/// Implemented for `i8`, `i16`, `i32`, `i64`, `isize`, `u8`, `u16`, `u32`, `u64`,
/// `usize`, `f32` and `f64`. Every value is converted to `f64` with `as` (so
/// integers beyond 2⁵³ lose precision). Nothing is rounded on the way in:
/// fractional logical coordinates are kept until a point is finally mapped to a
/// pixel.
///
/// What a coordinate means depends on the argument: usually a logical position
/// relative to the graphics origin (see [`Screen`]), sometimes a length in logical
/// units (a radius or width) or an angle in degrees. Each method says which.
///
/// # Examples
///
/// ```
/// use pixel_art::Coord;
///
/// assert_eq!(3u8.f(), 3.0);
/// assert_eq!((-2i64).f(), -2.0);
/// assert_eq!(2.5f32.f(), 2.5);
/// ```
pub trait Coord: Copy {
    /// The value as an `f64` (converted with `as`).
    fn f(self) -> f64;
}

macro_rules! coord_impl {
    ($($t:ty),*) => { $(impl Coord for $t { #[inline] fn f(self) -> f64 { self as f64 } })* };
}
coord_impl!(i8, i16, i32, i64, isize, u8, u16, u32, u64, usize, f32, f64);

/// How a plotted colour combines with what is already on screen: the first
/// argument of BBC BASIC's `GCOL action, colour`.
///
/// Write `S` for the logical colour already at a pixel and `C` for the colour
/// being plotted (for a pattern, its colour at that pixel). The new pixel is:
///
/// | No. | Variant                    | New pixel       |
/// |-----|----------------------------|-----------------|
/// | 0   | [`Set`](Action::Set)       | `C`             |
/// | 1   | [`Or`](Action::Or)         | `S OR C`        |
/// | 2   | [`And`](Action::And)       | `S AND C`       |
/// | 3   | [`Eor`](Action::Eor)       | `S EOR C`       |
/// | 4   | [`Invert`](Action::Invert) | `NOT S`         |
/// | 5   | [`Keep`](Action::Keep)     | `S`             |
/// | 6   | [`AndNot`](Action::AndNot) | `S AND (NOT C)` |
/// | 7   | [`OrNot`](Action::OrNot)   | `S OR (NOT C)`  |
///
/// The operations are bitwise on the colour numbers; with a power-of-two colour
/// count `NOT x` flips the bits within the colour range (`x EOR (colours − 1)`),
/// and every result is wrapped to the mode's colour count. See [`Screen::gcol`]
/// for typical uses and for colour counts that are not a power of two.
///
/// Set the foreground action with [`Screen::gcol`] (by number, together with the
/// colour) or [`Screen::action`] (by name); read it with
/// [`Screen::current_action`]. The background action can only be set with
/// `gcol(action, 128 + colour)`. The default is [`Action::Set`], and the enum's
/// discriminant is the BBC action number.
///
/// # Examples
///
/// ```
/// use pixel_art::Action;
///
/// assert_eq!(Action::from_u8(3), Action::Eor);
/// assert_eq!(Action::Eor as u8, 3);
/// assert_eq!(Action::default(), Action::Set);
/// ```
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum Action {
    /// 0: replace the pixel.
    ///
    /// New pixel = `C`: ordinary opaque drawing. The default action.
    #[default]
    Set = 0,
    /// 1: OR with the pixel.
    ///
    /// New pixel = `S OR C`: bits can only be added. In MODE 1, OR-ing colour 2
    /// onto colour 1 gives 3. Drawing two shapes in different bit planes (say
    /// colours 1 and 2) with OR makes their overlap colour 3, whose palette entry
    /// you can then choose freely.
    Or = 1,
    /// 2: AND with the pixel.
    ///
    /// New pixel = `S AND C`: bits can only be removed. AND with 0 gives colour 0,
    /// AND with `colours − 1` changes nothing. Useful for masking (cutting a
    /// shape's silhouette out of a background before OR-ing the shape in).
    And = 2,
    /// 3: exclusive-OR with the pixel. Plotting the same thing twice
    /// restores what was there: the basis of countless BBC effects.
    ///
    /// New pixel = `S EOR C`. EOR with 0 changes nothing. Used for moving
    /// sprites, rubber-band lines and cursors that must not damage the picture
    /// underneath, and for interference (moiré) patterns.
    Eor = 3,
    /// 4: invert the pixel (ignores the colour).
    ///
    /// New pixel = `NOT S`, which is `S EOR (colours − 1)` when the colour count is
    /// a power of two (in MODE 1 it swaps 0↔3 and 1↔2) and `colours − 1 − S`
    /// otherwise. Inverting twice restores the pixel. `PLOT` codes with
    /// `k AND 3 = 2` always invert, whatever the current action.
    Invert = 4,
    /// 5: leave the pixel alone.
    ///
    /// New pixel = `S`: nothing is drawn, but cursors and the point history still
    /// move as usual.
    Keep = 5,
    /// 6: AND with the inverse of the colour.
    ///
    /// New pixel = `S AND (NOT C)`: clears exactly the bits that are set in `C`
    /// (the opposite of [`Or`](Action::Or)). In MODE 1, colour 1 AND NOT onto 3
    /// gives 2.
    AndNot = 6,
    /// 7: OR with the inverse of the colour.
    ///
    /// New pixel = `S OR (NOT C)`: sets every bit that is *clear* in `C`. In MODE 1,
    /// colour 1 OR NOT onto 0 gives 2.
    OrNot = 7,
}

impl Action {
    /// The action for a `GCOL` action number (low 3 bits).
    ///
    /// Only `n AND 7` is used, so 3, 11 and 19 all give [`Action::Eor`]. (In
    /// [`Screen::gcol`] the higher bits select ECF patterns.)
    ///
    /// ```
    /// use pixel_art::Action;
    /// assert_eq!(Action::from_u8(0), Action::Set);
    /// assert_eq!(Action::from_u8(7), Action::OrNot);
    /// assert_eq!(Action::from_u8(19), Action::Eor); // 19 AND 7 = 3
    /// ```
    pub fn from_u8(n: u8) -> Action {
        match n & 7 {
            0 => Action::Set,
            1 => Action::Or,
            2 => Action::And,
            3 => Action::Eor,
            4 => Action::Invert,
            5 => Action::Keep,
            6 => Action::AndNot,
            _ => Action::OrNot,
        }
    }
}

/// What a pixel write uses.
#[derive(Copy, Clone, Debug)]
pub(crate) enum Ink {
    /// Graphics foreground paint and action.
    Fg,
    /// Graphics background paint and action.
    Bg,
    /// Logical inversion of the existing pixel.
    Invert,
    /// A specific colour, with the foreground action.
    Colour(u8),
    /// A specific colour written as-is.
    Raw(u8),
}

/// A BBC Micro-style screen.
///
/// A `Screen` is a framebuffer of logical colour numbers plus all the graphics and
/// text state the BBC Micro's VDU driver keeps: palette, graphics colours and
/// actions, origin, windows, cursors, patterns and font.
///
/// Coordinates are *logical*: by default the BBC's 1280×1024 space with
/// (0, 0) at the bottom-left, whatever the mode's real resolution. Methods
/// that work in actual pixels say so and use `px`/`py` (y down from the
/// top). Drawing uses the current graphics colour and action set by
/// [`gcol`](Screen::gcol) (or [`fg`](Screen::fg)), and every drawing method
/// returns `&mut Self` so calls chain:
///
/// ```
/// use pixel_art::{Screen, bbc::*};
/// let mut s = Screen::new(2);
/// s.gcol(0, BLUE).rect_fill(0, 0, 1280, 400)
///  .gcol(0, YELLOW).circle_fill(640, 700, 150);
/// ```
///
/// # State
///
/// See the [module documentation](crate::screen) for the full model. In short, a
/// screen holds:
///
/// * the mode ([`ModeSpec`]) and one logical colour per pixel;
/// * the palette, mapping logical colours to physical ones
///   ([`palette`](Screen::palette));
/// * the graphics foreground and background, each a paint plus an [`Action`]
///   ([`gcol`](Screen::gcol));
/// * the graphics origin ([`origin`](Screen::origin)) and graphics window
///   ([`graphics_window`](Screen::graphics_window));
/// * the graphics cursor and the two points visited before it, used by `PLOT`
///   ([`cursor`](Screen::cursor));
/// * the dot pattern, four ECF patterns, the dither setting and the font;
/// * the text colours, text window, text cursor and the `VDU 4`/`VDU 5` switch.
///
/// # Where the methods are
///
/// `Screen`'s methods are documented in the module that defines them:
///
/// * state, palette, windows and pixel access: [`screen`](crate::screen);
/// * shapes (`line`, `rect_fill`, `circle`, `polygon_fill`, `fill`, ...):
///   [`draw`](crate::draw);
/// * the BBC `PLOT` codes: [`plot`](crate::plot);
/// * the `VDU` byte stream and text (`vdu`, `print`, `text`, `tab`):
///   [`vdu`](mod@crate::vdu);
/// * gradients, stippling, images and sprites: [`shade`](crate::shade);
/// * saving PNGs and GIFs: [`export`](crate::export);
/// * graphs and fractals, 3D, turtle graphics and scenes: [`maths`](crate::maths),
///   [`three`](crate::three), [`turtle`](crate::turtle), [`scene`](crate::scene).
#[derive(Clone)]
pub struct Screen {
    /// The screen mode.
    pub(crate) spec: ModeSpec,
    /// Framebuffer: one logical colour per pixel, row-major from the top-left.
    pub(crate) pix: Vec<u8>,
    /// Logical → physical colour, one entry per logical colour.
    pub(crate) palette: Vec<Physical>,
    /// The 256 character shapes.
    pub(crate) font: Font,
    /// Graphics foreground paint.
    pub(crate) fg: Paint,
    /// Graphics foreground action.
    pub(crate) fg_action: Action,
    /// Graphics background paint.
    pub(crate) bg: Paint,
    /// Graphics background action.
    pub(crate) bg_action: Action,
    /// Graphics origin in absolute logical coordinates.
    pub(crate) origin: (f64, f64),
    /// Graphics window, inclusive pixel rectangle.
    pub(crate) gwin: PxRect,
    /// Graphics cursor history, absolute logical coords: [current, previous, one before].
    pub(crate) pts: [(f64, f64); 3],
    /// Dotted-line bit pattern, MSB first.
    pub(crate) dot_pattern: u8,
    /// Pixels per repeat of the dot pattern (1–64).
    pub(crate) dot_len: u32,
    /// Current position within the dot pattern.
    pub(crate) dot_pos: u32,
    /// ECF pattern slots 1–4 (indices 0–3).
    pub(crate) ecf: [Pattern; 4],
    /// Dither used by shaded fills.
    pub(crate) dither: Dither,
    /// Text foreground colour (`COLOUR c`).
    pub(crate) tfg: u8,
    /// Text background colour (`COLOUR 128 + c`).
    pub(crate) tbg: u8,
    /// Text cursor (column, row) in absolute character cells.
    pub(crate) tcur: (i32, i32),
    /// Text window (left, top, right, bottom), inclusive character cells.
    pub(crate) twin: (i32, i32, i32, i32),
    /// True after `VDU 5`: text goes to the graphics cursor.
    pub(crate) vdu5: bool,
    /// Bytes of a VDU command still being received.
    pub(crate) vq: Vec<u8>,
    /// Parameter bytes still needed by the queued VDU command.
    pub(crate) vneed: usize,
    /// True after `VDU 21` (output disabled until `VDU 6`).
    pub(crate) vdisabled: bool,
}

/// Shows the mode number, size and colour count only.
impl std::fmt::Debug for Screen {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Screen")
            .field("mode", &self.spec.number)
            .field("width", &self.spec.width)
            .field("height", &self.spec.height)
            .field("colours", &self.spec.colours)
            .finish_non_exhaustive()
    }
}

impl Screen {
    /// A new, cleared screen in the given mode: a BBC mode number (0, 1, 2,
    /// 4 or 5) or a [`ModeSpec`].
    ///
    /// # Arguments
    ///
    /// * `mode` — a BBC mode number as a `u8` or `i32` (0–6, see
    ///   [`ModeSpec::bbc`]; 3 and 6 act like 0 and 4), or a [`ModeSpec`] by value or
    ///   by reference for a custom screen.
    ///
    /// # Initial state
    ///
    /// * every pixel is logical colour 0, and the palette is the mode's default;
    /// * the graphics and text foregrounds are the mode's default foreground
    ///   ([`ModeSpec::default_text_fg`]: white in the BBC modes) and both
    ///   backgrounds are colour 0, all with [`Action::Set`];
    /// * the origin is (0, 0), both windows cover the whole screen, the graphics
    ///   cursor and its history are all (0, 0) and the text cursor is at the
    ///   top-left;
    /// * the dot pattern is `0b1010_1010` with length 8, the ECF slots hold the
    ///   mode's default patterns (see [`set_ecf`](Screen::set_ecf)), the dither is
    ///   [`Dither::Bayer8`] and the font is the built-in one;
    /// * text goes to the text cursor (`VDU 4`).
    ///
    /// # BBC BASIC
    ///
    /// `MODE n` (`VDU 22,n`).
    ///
    /// # Panics
    ///
    /// For mode number 7 (teletext: use [`Teletext`](crate::teletext::Teletext))
    /// or any number above 7, as [`ModeSpec::bbc`] does. An `i32` is first
    /// converted with `as u8`, so for example 258 means mode 2.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let s = Screen::new(2);
    /// assert_eq!((s.width(), s.height(), s.colours()), (160, 256, 16));
    /// assert_eq!(s.pixel_at(640, 512), Some(BLACK));
    /// assert_eq!(s.foreground(), &Paint::Colour(WHITE));
    /// assert_eq!(s.cursor(), (0.0, 0.0));
    ///
    /// let custom = Screen::new(ModeSpec::new(64, 48, 4));
    /// assert_eq!(custom.logical_size(), (64, 48));
    /// ```
    pub fn new(mode: impl Into<ModeSpec>) -> Screen {
        let spec: ModeSpec = mode.into();
        let mut s = Screen {
            pix: Vec::new(),
            palette: Vec::new(),
            font: Font::default(),
            fg: Paint::Colour(0),
            fg_action: Action::Set,
            bg: Paint::Colour(0),
            bg_action: Action::Set,
            origin: (0.0, 0.0),
            gwin: PxRect { x0: 0, y0: 0, x1: 0, y1: 0 },
            pts: [(0.0, 0.0); 3],
            dot_pattern: 0xAA,
            dot_len: 8,
            dot_pos: 0,
            ecf: std::array::from_fn(|_| Pattern::solid(0)),
            dither: Dither::default(),
            tfg: 0,
            tbg: 0,
            tcur: (0, 0),
            twin: (0, 0, 0, 0),
            vdu5: false,
            vq: Vec::new(),
            vneed: 0,
            vdisabled: false,
            spec,
        };
        s.reset_state();
        s
    }

    /// Change mode (`MODE n` / `VDU 22,n`): clears the screen and resets
    /// colours, palette, windows and cursors. Character definitions are
    /// kept.
    ///
    /// Afterwards the screen is in the same state as a fresh
    /// [`Screen::new`]`(mode)` (all pixels 0, default palette and colours, all
    /// actions [`Set`](Action::Set), origin (0, 0), full-screen windows, cursors
    /// home, default dot pattern and ECF patterns, `VDU 4`, VDU queue emptied and
    /// `VDU 21` cancelled), except that the font (characters redefined with
    /// [`define_char`](Screen::define_char)) and the dither setting are kept.
    ///
    /// `mode` is a BBC mode number or a [`ModeSpec`], as for [`Screen::new`].
    /// Through [`vdu`](Screen::vdu), `VDU 22,n` uses `n AND 7` and ignores mode 7.
    ///
    /// # Panics
    ///
    /// For mode number 7 or above, as [`ModeSpec::bbc`] does.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.define_char(200, [0xFF; 8]).clear(YELLOW);
    /// s.set_mode(1);                              // MODE 1
    /// assert_eq!((s.width(), s.colours()), (320, 4));
    /// assert_eq!(s.get_px(0, 0), Some(0));        // cleared
    /// assert_eq!(s.glyph(200), [0xFF; 8]);        // character definitions survive
    /// ```
    pub fn set_mode(&mut self, mode: impl Into<ModeSpec>) -> &mut Self {
        self.spec = mode.into();
        self.reset_state();
        self
    }

    /// Reinitialise everything except the font and the dither for the current spec.
    fn reset_state(&mut self) {
        let n = (self.spec.width * self.spec.height) as usize;
        self.pix = vec![0; n];
        self.reset_palette_only();
        self.reset_colours();
        self.reset_windows_only();
        self.pts = [(0.0, 0.0); 3];
        self.dot_pattern = 0xAA;
        self.dot_len = 8;
        self.dot_pos = 0;
        self.ecf = default_ecf(self.spec.colours);
        self.tcur = (self.twin.0, self.twin.1);
        self.vdu5 = false;
        self.vq.clear();
        self.vneed = 0;
        self.vdisabled = false;
    }

    /// Rebuild the palette from the spec's `default_map`.
    fn reset_palette_only(&mut self) {
        let spec = &self.spec;
        self.palette = spec
            .default_map
            .iter()
            .map(|&p| spec.physical[p as usize % spec.physical.len()])
            .collect();
    }

    /// Default graphics and text colours, both actions `Set`.
    fn reset_colours(&mut self) {
        let f = self.spec.default_text_fg;
        self.fg = Paint::Colour(f);
        self.bg = Paint::Colour(0);
        self.fg_action = Action::Set;
        self.bg_action = Action::Set;
        self.tfg = f;
        self.tbg = 0;
    }

    /// Full-screen graphics and text windows, origin (0, 0); cursors untouched.
    fn reset_windows_only(&mut self) {
        self.gwin = self.full_rect();
        self.origin = (0.0, 0.0);
        self.twin = (0, 0, self.spec.text_cols() as i32 - 1, self.spec.text_rows() as i32 - 1);
    }

    /// The whole screen as an inclusive pixel rectangle.
    pub(crate) fn full_rect(&self) -> PxRect {
        PxRect { x0: 0, y0: 0, x1: self.spec.width as i32 - 1, y1: self.spec.height as i32 - 1 }
    }

    // ------------------------------------------------------------------
    // Geometry and coordinate conversion
    // ------------------------------------------------------------------

    /// The mode description: size, colour count, units and palette defaults.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let s = Screen::new(5);
    /// assert_eq!(s.spec().number, Some(5));
    /// assert_eq!(s.spec().text_cols(), 20);
    /// ```
    pub fn spec(&self) -> &ModeSpec {
        &self.spec
    }

    /// Width in pixels (640, 320 or 160 in the BBC modes).
    pub fn width(&self) -> u32 {
        self.spec.width
    }

    /// Height in pixels (256 in the BBC modes).
    pub fn height(&self) -> u32 {
        self.spec.height
    }

    /// Number of logical colours (2, 4 or 16 in the BBC modes): pixels hold values
    /// from 0 to `colours() − 1`.
    pub fn colours(&self) -> u16 {
        self.spec.colours
    }

    /// Size of the logical coordinate space (1280×1024 in BBC modes).
    ///
    /// `(width × x_units, height × y_units)`. This is the extent of the screen in
    /// absolute logical units; it does not change when the graphics origin moves.
    ///
    /// ```
    /// use pixel_art::{ModeSpec, Screen};
    /// assert_eq!(Screen::new(0).logical_size(), (1280, 1024));
    /// assert_eq!(Screen::new(ModeSpec::new(100, 50, 2)).logical_size(), (100, 50));
    /// ```
    pub fn logical_size(&self) -> (u32, u32) {
        (self.spec.logical_width(), self.spec.logical_height())
    }

    /// The raw framebuffer: one logical colour per pixel, row-major from
    /// the top-left.
    ///
    /// The slice has `width × height` entries; pixel `(px, py)` is at index
    /// `py × width + px`. Every value is already wrapped to `0..colours()`. These
    /// are logical colours: look them up with
    /// [`physical_colour`](Screen::physical_colour) or
    /// [`palette_rgb_list`](Screen::palette_rgb_list) to get RGB.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(2);
    /// s.set_px(3, 1, 9);
    /// assert_eq!(s.pixels().len(), 160 * 256);
    /// assert_eq!(s.pixels()[160 + 3], 9);
    /// ```
    pub fn pixels(&self) -> &[u8] {
        &self.pix
    }

    /// Logical units per pixel `(x, y)`.
    ///
    /// The mode's [`x_units`](ModeSpec::x_units) and
    /// [`y_units`](ModeSpec::y_units) as `f64`: (2, 4) in MODE 0, (4, 4) in modes 1
    /// and 4, (8, 4) in modes 2 and 5, (1, 1) for [`ModeSpec::new`]. A pixel covers
    /// a `units().0` × `units().1` block of logical space.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// assert_eq!(Screen::new(0).units(), (2.0, 4.0));
    /// assert_eq!(Screen::new(2).units(), (8.0, 4.0));
    /// ```
    pub fn units(&self) -> (f64, f64) {
        (self.spec.x_units as f64, self.spec.y_units as f64)
    }

    /// Absolute logical → pixel (snapped).
    ///
    /// Floors to the containing pixel; y is flipped. Not clamped to the screen.
    pub(crate) fn px_of(&self, ax: f64, ay: f64) -> (i32, i32) {
        let (xu, yu) = self.units();
        let px = (ax / xu).floor().clamp(-1e9, 1e9) as i32;
        let py = self.spec.height as i32 - 1 - (ay / yu).floor().clamp(-1e9, 1e9) as i32;
        (px, py)
    }

    /// Centre of pixel `(px, py)` in absolute logical coordinates.
    pub(crate) fn centre_abs(&self, px: i32, py: i32) -> (f64, f64) {
        let (xu, yu) = self.units();
        ((px as f64 + 0.5) * xu, ((self.spec.height as i32 - 1 - py) as f64 + 0.5) * yu)
    }

    /// Snap an absolute logical point to the centre of its pixel.
    pub(crate) fn snap_abs(&self, ax: f64, ay: f64) -> (f64, f64) {
        let (px, py) = self.px_of(ax, ay);
        self.centre_abs(px, py)
    }

    /// User coordinates (relative to the graphics origin) → absolute.
    #[inline]
    pub(crate) fn abs(&self, x: f64, y: f64) -> (f64, f64) {
        (x + self.origin.0, y + self.origin.1)
    }

    /// The pixel that logical point `(x, y)` falls in (x right, y down).
    ///
    /// **In:** logical coordinates relative to the graphics origin (y up).
    /// **Out:** pixel coordinates `(px, py)` from the top-left pixel (y down).
    ///
    /// With the origin at `(ox, oy)` and `units() = (xu, yu)`:
    ///
    /// * `px = floor((x + ox) / xu)`
    /// * `py = height − 1 − floor((y + oy) / yu)`
    ///
    /// Both round towards minus infinity, so each pixel owns a half-open block of
    /// logical space: in MODE 2, x from 0 up to (not including) 8 is column 0.
    /// The result is *not* clamped to the screen: points off the screen give
    /// negative values or values ≥ the width/height.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let s = Screen::new(2);                        // 8×4 logical units per pixel
    /// assert_eq!(s.to_pixel(0, 0), (0, 255));        // bottom-left pixel
    /// assert_eq!(s.to_pixel(7.9, 3.9), (0, 255));    // still the same pixel
    /// assert_eq!(s.to_pixel(8, 4), (1, 254));
    /// assert_eq!(s.to_pixel(1279, 1023), (159, 0));  // top-right pixel
    /// assert_eq!(s.to_pixel(-1, 0), (-1, 255));      // off-screen, not clamped
    /// ```
    pub fn to_pixel(&self, x: impl Coord, y: impl Coord) -> (i32, i32) {
        let (ax, ay) = self.abs(x.f(), y.f());
        self.px_of(ax, ay)
    }

    /// The logical coordinates (relative to the origin) of the centre of
    /// pixel `(px, py)`.
    ///
    /// **In:** pixel coordinates from the top-left pixel (y down); any values,
    /// including off-screen ones.
    /// **Out:** logical coordinates relative to the graphics origin (y up), as
    /// `f64`.
    ///
    /// With the origin at `(ox, oy)` and `units() = (xu, yu)`:
    ///
    /// * `x = (px + 0.5) × xu − ox`
    /// * `y = (height − 1 − py + 0.5) × yu − oy`
    ///
    /// There is no rounding, and [`to_pixel`](Screen::to_pixel) of the result
    /// gives back `(px, py)`.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(2);
    /// assert_eq!(s.from_pixel(0, 255), (4.0, 2.0));
    /// assert_eq!(s.from_pixel(159, 0), (1276.0, 1022.0));
    /// s.origin(640, 512);
    /// assert_eq!(s.from_pixel(0, 255), (-636.0, -510.0));
    /// assert_eq!(s.to_pixel(-636.0, -510.0), (0, 255));
    /// ```
    pub fn from_pixel(&self, px: i32, py: i32) -> (f64, f64) {
        let (ax, ay) = self.centre_abs(px, py);
        (ax - self.origin.0, ay - self.origin.1)
    }

    /// The graphics cursor, relative to the origin.
    ///
    /// The graphics cursor is the last point visited: the point given to the
    /// latest `MOVE`, `DRAW` or `PLOT`, and also updated by most other drawing
    /// methods (each says where it leaves the cursor; circles, for example, leave
    /// it at the centre). It is where `DRAW`, relative `PLOT` codes and `VDU 5`
    /// text start from. It is stored in absolute logical coordinates and reported
    /// relative to the current graphics origin, unrounded.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.move_to(100, 200);
    /// assert_eq!(s.cursor(), (100.0, 200.0));
    /// s.origin(50, 50);                        // the cursor stays put on screen...
    /// assert_eq!(s.cursor(), (50.0, 150.0));   // ...so its relative position changes
    /// ```
    pub fn cursor(&self) -> (f64, f64) {
        (self.pts[0].0 - self.origin.0, self.pts[0].1 - self.origin.1)
    }

    /// Record a newly visited absolute point, shifting the history along.
    pub(crate) fn push_point(&mut self, ax: f64, ay: f64) {
        self.pts = [(ax, ay), self.pts[0], self.pts[1]];
    }

    // ------------------------------------------------------------------
    // Pixel access
    // ------------------------------------------------------------------

    /// The colour of pixel `(px, py)`, or `None` off-screen.
    ///
    /// Pixel coordinates (from the top-left, y down). Returns the stored logical
    /// colour; the graphics window is ignored (compare
    /// [`pixel_at`](Screen::pixel_at), which takes logical coordinates and respects
    /// the window).
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.set_px(10, 20, 2);
    /// assert_eq!(s.get_px(10, 20), Some(2));
    /// assert_eq!(s.get_px(320, 0), None); // off the right edge
    /// ```
    pub fn get_px(&self, px: i32, py: i32) -> Option<u8> {
        self.full_rect()
            .contains(px, py)
            .then(|| self.pix[(py as u32 * self.spec.width + px as u32) as usize])
    }

    /// Set pixel `(px, py)` to a colour directly, ignoring the graphics
    /// window and action.
    ///
    /// Pixel coordinates (from the top-left, y down). `colour` is a logical colour,
    /// wrapped to the mode's colour count. Pixels off the screen are silently
    /// skipped. Neither the graphics cursor nor any other state changes.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.graphics_window(0, 0, 100, 100);    // a small window at the bottom-left
    /// s.set_px(319, 0, 2);                  // outside it, but written anyway
    /// assert_eq!(s.get_px(319, 0), Some(2));
    /// s.set_px(0, 0, 7);                    // wrapped: 7 AND 3 = 3
    /// assert_eq!(s.get_px(0, 0), Some(3));
    /// ```
    pub fn set_px(&mut self, px: i32, py: i32, colour: u8) -> &mut Self {
        if self.full_rect().contains(px, py) {
            let c = self.spec.wrap_colour(colour as u32);
            let w = self.spec.width;
            self.pix[(py as u32 * w + px as u32) as usize] = c;
        }
        self
    }

    /// BBC BASIC's `POINT(x, y)`: the colour at a logical point, or `None`
    /// outside the graphics window.
    ///
    /// `(x, y)` is in logical coordinates relative to the graphics origin; the
    /// pixel is found as by [`to_pixel`](Screen::to_pixel). Returns the logical
    /// colour stored there, or `None` if that pixel is outside the graphics window
    /// (and so also if it is off the screen), where BBC BASIC's `POINT` returns −1.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 1).point(100, 100);
    /// assert_eq!(s.pixel_at(100, 100), Some(1));
    /// assert_eq!(s.pixel_at(102, 103), Some(1)); // the same 4×4-unit pixel
    /// assert_eq!(s.pixel_at(-4, 0), None);       // off the screen
    /// ```
    pub fn pixel_at(&self, x: impl Coord, y: impl Coord) -> Option<u8> {
        let (px, py) = self.to_pixel(x, y);
        if self.gwin.contains(px, py) {
            self.get_px(px, py)
        } else {
            None
        }
    }

    /// The stored colour at an on-screen pixel (no bounds check beyond indexing).
    #[inline]
    pub(crate) fn raw(&self, px: i32, py: i32) -> u8 {
        self.pix[(py as u32 * self.spec.width + px as u32) as usize]
    }

    /// The (unwrapped) colour a paint gives at a pixel, resolving ECF slots.
    pub(crate) fn paint_at(&self, paint: &Paint, px: i32, py: i32) -> u8 {
        match paint {
            Paint::Colour(c) => *c,
            Paint::Pattern(p) => p.at(px, py),
            Paint::Ecf(n) => self.ecf[(*n & 3) as usize].at(px, py),
        }
    }

    /// The single colour that stands for a paint (a pattern's first cell).
    pub(crate) fn paint_primary(&self, paint: &Paint) -> u8 {
        match paint {
            Paint::Colour(c) => *c,
            Paint::Pattern(p) => p.primary(),
            Paint::Ecf(n) => self.ecf[(*n & 3) as usize].primary(),
        }
    }

    /// The foreground colour number (first cell of a pattern).
    pub(crate) fn fg_colour(&self) -> u8 {
        self.spec.wrap_colour(self.paint_primary(&self.fg) as u32)
    }

    /// The background colour number.
    pub(crate) fn bg_colour(&self) -> u8 {
        self.spec.wrap_colour(self.paint_primary(&self.bg) as u32)
    }

    /// Apply a GCOL action to screen colour `cur` and plotted colour `c`; the
    /// result is wrapped to the colour count. See [`Screen::gcol`].
    fn combine(&self, action: Action, cur: u8, c: u8) -> u8 {
        let n = self.spec.colours as u32;
        let (cur, c) = (cur as u32, c as u32);
        let mask = if n.is_power_of_two() { n - 1 } else { 255 };
        let v = match action {
            Action::Set => c,
            Action::Or => cur | c,
            Action::And => cur & c,
            Action::Eor => cur ^ c,
            Action::Invert => {
                if n.is_power_of_two() {
                    cur ^ mask
                } else {
                    n - 1 - cur.min(n - 1)
                }
            }
            Action::Keep => cur,
            Action::AndNot => cur & !c & mask,
            Action::OrNot => cur | (!c & mask),
        };
        self.spec.wrap_colour(v)
    }

    /// Write one pixel with an ink, clipped to the graphics window.
    #[inline]
    pub(crate) fn put(&mut self, px: i32, py: i32, ink: Ink) {
        if self.gwin.contains(px, py) {
            self.put_unclipped(px, py, ink);
        }
    }

    /// Write one pixel that is known to be on screen.
    pub(crate) fn put_unclipped(&mut self, px: i32, py: i32, ink: Ink) {
        let i = (py as u32 * self.spec.width + px as u32) as usize;
        let cur = self.pix[i];
        let v = match ink {
            Ink::Fg => {
                let c = self.paint_at(&self.fg, px, py);
                self.combine(self.fg_action, cur, c)
            }
            Ink::Bg => {
                let c = self.paint_at(&self.bg, px, py);
                self.combine(self.bg_action, cur, c)
            }
            Ink::Invert => self.combine(Action::Invert, cur, 0),
            Ink::Colour(c) => self.combine(self.fg_action, cur, c),
            Ink::Raw(c) => self.spec.wrap_colour(c as u32),
        };
        self.pix[i] = v;
    }

    /// Write a horizontal run of pixels, clipped to the graphics window.
    pub(crate) fn put_span(&mut self, s: Span, ink: Ink) {
        if s.y < self.gwin.y0 || s.y > self.gwin.y1 {
            return;
        }
        let x0 = s.x0.max(self.gwin.x0);
        let x1 = s.x1.min(self.gwin.x1);
        for x in x0..=x1 {
            self.put_unclipped(x, s.y, ink);
        }
    }

    /// Write every pixel of a set once, clipped to the graphics window.
    pub(crate) fn put_set(&mut self, set: &PixelSet, ink: Ink) {
        let mut pts = Vec::new();
        set.for_each(|x, y| pts.push((x, y)));
        for (x, y) in pts {
            self.put(x, y, ink);
        }
    }

    // ------------------------------------------------------------------
    // Colour state
    // ------------------------------------------------------------------

    /// BBC BASIC's `GCOL action, colour`.
    ///
    /// `colour` below 128 sets the graphics foreground, 128 and above the
    /// background (`colour - 128`). `action` is 0 set, 1 OR, 2 AND, 3 EOR,
    /// 4 invert, 5 no change, 6 AND-NOT, 7 OR-NOT. Adding 16, 32, 48 or 64
    /// to the action selects ECF pattern 1–4 instead of a plain colour, as
    /// with the Graphics Extension ROM.
    ///
    /// # Arguments
    ///
    /// * `action` — the low three bits (`action AND 7`) choose how plotted pixels
    ///   combine with the screen (table below). The high four bits
    ///   (`action DIV 16`), if not zero, choose an ECF pattern instead of a colour:
    ///   16–31 pattern 1, 32–47 pattern 2, 48–63 pattern 3, 64–79 pattern 4, and
    ///   from 80 upwards the patterns repeat (80–95 is pattern 1 again). Bit 3
    ///   (value 8) is ignored.
    /// * `colour` — a logical colour. Below 128 it sets the graphics
    ///   **foreground**, which nearly all drawing uses. 128 and above set the
    ///   graphics **background** to `colour − 128`. The number is wrapped to the
    ///   mode's colour count (in MODE 1, `GCOL 0,5` is the same as `GCOL 0,1`).
    ///   When an ECF pattern is selected the colour number only decides
    ///   foreground or background.
    ///
    /// The paint and the action are set together: `gcol` replaces both the
    /// foreground paint and the foreground action (or both background ones) and
    /// leaves the other pair alone. To change only one, use [`fg`](Screen::fg),
    /// [`bg`](Screen::bg) or [`action`](Screen::action).
    ///
    /// # Actions
    ///
    /// `S` is the logical colour already on screen at a pixel and `C` the colour
    /// being plotted there (for a pattern, the pattern's colour at that pixel).
    ///
    /// | `action` | Variant | New pixel | Typical use |
    /// |---|---|---|---|
    /// | 0 | [`Set`](Action::Set) | `C` | ordinary drawing |
    /// | 1 | [`Or`](Action::Or) | `S OR C` | overlaying bit planes; bits only get added |
    /// | 2 | [`And`](Action::And) | `S AND C` | masking; bits only get removed |
    /// | 3 | [`Eor`](Action::Eor) | `S EOR C` | reversible drawing: plot twice to undo |
    /// | 4 | [`Invert`](Action::Invert) | `NOT S` (`C` ignored) | highlighting, cursors |
    /// | 5 | [`Keep`](Action::Keep) | `S` | draw nothing, but still move the cursor |
    /// | 6 | [`AndNot`](Action::AndNot) | `S AND (NOT C)` | erase the bits of `C` |
    /// | 7 | [`OrNot`](Action::OrNot) | `S OR (NOT C)` | set the bits not in `C` |
    ///
    /// Every result is wrapped to the mode's colour count.
    ///
    /// With a power-of-two colour count (every BBC mode) `NOT x` is
    /// `x EOR (colours − 1)`: in MODE 1 `NOT 1` is 2, in MODE 2 `NOT 1` (red) is 14.
    /// The bitwise actions then treat each bit of a colour number as a separate
    /// *bit plane*, which is the basis of many BBC tricks: draw shapes in colours 1
    /// and 2 with OR and their overlap becomes colour 3, whose palette entry you
    /// can choose freely; EOR something on twice and it vanishes.
    ///
    /// With a colour count that is not a power of two (possible with
    /// [`ModeSpec::new`]), `Set`, `Keep`, `AND` and `AND NOT` still behave as
    /// above and `Invert` gives `colours − 1 − S`, but `OR`, `EOR` and `OR NOT` can
    /// produce numbers of `colours` or more, which are then taken modulo `colours`.
    /// `NOT C` in `OR NOT` flips all 8 bits there, so it rarely gives a useful
    /// colour.
    ///
    /// # Background (`colour` ≥ 128)
    ///
    /// `gcol(a, 128 + c)` sets the background paint to colour `c` (or to the ECF
    /// pattern chosen by `a`) and the background action to `a AND 7`, leaving the
    /// foreground unchanged. The background is used by [`clg`](Screen::clg)
    /// (`CLG`), by `PLOT` codes with `k AND 3 = 3`, as the reference colour of the
    /// flood fill and line fills that look for the background colour (`PLOT`
    /// groups 128, 72 and 88), and to fill the hole left by a block move (`PLOT`
    /// 185/189). The foreground colour is likewise the reference for `PLOT` groups
    /// 136, 104 and 120. For a pattern, its first cell is the reference colour.
    ///
    /// # ECF patterns (`action` ≥ 16)
    ///
    /// As with the BBC's Graphics Extension ROM, adding 16, 32, 48 or 64 to the
    /// action paints with *extended colour fill* pattern 1, 2, 3 or 4 instead of a
    /// flat colour, still combined using the action's low three bits: `GCOL 16,0`
    /// fills with pattern 1 (set), `GCOL 19,0` EORs pattern 1 onto the screen. The
    /// paint becomes [`Paint::Ecf`]`(0..=3)`, which reads the slot each time a pixel
    /// is plotted. Define patterns with [`set_ecf`](Screen::set_ecf) or
    /// `VDU 23,2..5`; every mode starts with four default patterns.
    ///
    /// # BBC BASIC
    ///
    /// `GCOL a,c` is `VDU 18,a,c`, which [`vdu`](Screen::vdu) also accepts.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, RED).point(640, 512);            // GCOL 0,1: plot red
    /// assert_eq!(s.pixel_at(640, 512), Some(RED));
    /// s.gcol(3, YELLOW).point(640, 512);         // GCOL 3,3: EOR, 1 EOR 3 = 2
    /// assert_eq!(s.pixel_at(640, 512), Some(GREEN));
    /// s.point(640, 512);                         // EOR again restores red
    /// assert_eq!(s.pixel_at(640, 512), Some(RED));
    ///
    /// s.gcol(0, 128 + BLUE).clg();               // GCOL 0,132: blue background, CLG
    /// assert_eq!(s.pixel_at(0, 0), Some(BLUE));
    ///
    /// s.set_ecf(1, Pattern::checker(RED, YELLOW));
    /// s.gcol(16, 0).rect_fill(0, 0, 1280, 1024); // GCOL 16,0: fill with ECF 1
    /// assert_eq!((s.get_px(0, 0), s.get_px(1, 0)), (Some(RED), Some(YELLOW)));
    /// ```
    pub fn gcol(&mut self, action: u8, colour: u8) -> &mut Self {
        let act = Action::from_u8(action);
        let ecf = action >> 4;
        let paint = if ecf > 0 {
            Paint::Ecf((ecf - 1) & 3)
        } else {
            Paint::Colour(self.spec.wrap_colour((colour & 127) as u32))
        };
        if colour >= 128 {
            self.bg = paint;
            self.bg_action = act;
        } else {
            self.fg = paint;
            self.fg_action = act;
        }
        self
    }

    /// Set the graphics foreground to a colour or pattern, keeping the
    /// current action.
    ///
    /// Accepts anything that converts into a [`Paint`]: a logical colour (`u8` or
    /// `i32`, wrapped to the mode's colour count), a [`Pattern`] or `&Pattern`, or
    /// a `Paint` itself (including [`Paint::Ecf`] to use an ECF slot). The
    /// foreground is what nearly every drawing method plots with.
    ///
    /// Unlike [`gcol`](Screen::gcol) this leaves the foreground action unchanged,
    /// and it can take a pattern directly without using an ECF slot.
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(1);
    /// s.gcol(3, 1);                       // EOR with colour 1
    /// s.fg(2);                            // now EOR with colour 2
    /// assert_eq!(s.current_action(), Action::Eor);
    /// assert_eq!(s.foreground(), &Paint::Colour(2));
    /// s.fg(6);                            // wrapped to the mode: 6 AND 3 = 2
    /// assert_eq!(s.foreground(), &Paint::Colour(2));
    /// s.fg(Pattern::checker(1, 3));       // or paint with a pattern
    /// ```
    pub fn fg(&mut self, paint: impl Into<Paint>) -> &mut Self {
        self.fg = self.wrap_paint(paint.into());
        self
    }

    /// Set the graphics background to a colour or pattern (used by
    /// [`clg`](Screen::clg) and background plots).
    ///
    /// Takes the same kinds of value as [`fg`](Screen::fg) and keeps the current
    /// background action. Equivalent to `GCOL a,128+c` with the current action `a`.
    /// The background is used by `CLG`, by `PLOT` codes with `k AND 3 = 3`, as the
    /// reference colour of the "background" flood and line fills (for a pattern,
    /// its first cell), and for the hole left by a block move.
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.bg(Pattern::checker(BLUE, CYAN)).clg();
    /// assert_eq!((s.get_px(0, 0), s.get_px(1, 0)), (Some(BLUE), Some(CYAN)));
    /// ```
    pub fn bg(&mut self, paint: impl Into<Paint>) -> &mut Self {
        self.bg = self.wrap_paint(paint.into());
        self
    }

    /// Wrap a plain colour to the mode; patterns are wrapped when plotted.
    fn wrap_paint(&self, p: Paint) -> Paint {
        match p {
            Paint::Colour(c) => Paint::Colour(self.spec.wrap_colour(c as u32)),
            other => other,
        }
    }

    /// Set the foreground plotting action.
    ///
    /// Changes only the foreground action, not the paint; the same as the low
    /// three bits of `GCOL action, colour` without changing the colour. See
    /// [`Action`] and [`gcol`](Screen::gcol) for what each action does. The
    /// action applies to everything drawn in the foreground, including shading,
    /// sprites and `VDU 5` text. (The background action can only be changed with
    /// `gcol(action, 128 + colour)`.)
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, RED).rect_fill(0, 0, 1280, 1024);
    /// s.action(Action::Eor).fg(YELLOW).rect_fill(0, 0, 640, 1024);
    /// assert_eq!(s.get_px(0, 0), Some(GREEN));   // 1 EOR 3 = 2
    /// assert_eq!(s.get_px(159, 0), Some(RED));   // right half untouched
    /// ```
    pub fn action(&mut self, action: Action) -> &mut Self {
        self.fg_action = action;
        self
    }

    /// The current foreground paint.
    ///
    /// As last set by [`gcol`](Screen::gcol), [`fg`](Screen::fg) or a reset. Plain
    /// colours are already wrapped to the mode; an ECF selection appears as
    /// [`Paint::Ecf`] with the slot counted from 0 (so `GCOL 16,0` gives
    /// `Paint::Ecf(0)`).
    pub fn foreground(&self) -> &Paint {
        &self.fg
    }

    /// The current foreground action (see [`Action`]).
    pub fn current_action(&self) -> Action {
        self.fg_action
    }

    /// BBC BASIC's `COLOUR c`: text foreground, or background if `c >= 128`.
    ///
    /// Sets the colours used for text printed at the text cursor (`VDU 4` mode,
    /// the default) and for [`cls`](Screen::cls) and text-window scrolling. Below
    /// 128, `c` sets the text foreground; 128 and above set the text background to
    /// `c − 128`. Either way the number is wrapped to the mode's colour count.
    ///
    /// Text colours are separate from the graphics colours: they do not affect
    /// drawing, [`text`](Screen::text) or `VDU 5` text, which use the graphics
    /// foreground from [`gcol`](Screen::gcol). Text colours are written directly,
    /// with no action.
    ///
    /// # BBC BASIC
    ///
    /// `COLOUR c` is `VDU 17,c`.
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.colour(YELLOW).colour(128 + BLUE);    // COLOUR 3: COLOUR 132
    /// s.cls();                                // clears to the text background
    /// assert_eq!(s.get_px(0, 0), Some(BLUE));
    /// s.print("A");                           // yellow on blue, top-left cell
    /// assert_eq!(s.get_px(2, 0), Some(YELLOW));
    /// ```
    pub fn colour(&mut self, c: u8) -> &mut Self {
        if c >= 128 {
            self.tbg = self.spec.wrap_colour((c - 128) as u32);
        } else {
            self.tfg = self.spec.wrap_colour(c as u32);
        }
        self
    }

    /// `VDU 19,logical,physical,0,0,0`: make a logical colour show as one of
    /// the mode's physical colours (BBC colours 0–15 in the standard modes).
    ///
    /// The pixels keep their logical colour numbers; only what that number *looks
    /// like* changes, so everything already drawn in `logical` changes colour too.
    /// This is how BBC programs get colours other than the defaults in the 2- and
    /// 4-colour modes, and how they animate by "palette switching".
    ///
    /// # Arguments
    ///
    /// * `logical` — the logical colour to change, wrapped to the mode's colour
    ///   count.
    /// * `physical` — an index into the mode's
    ///   [`physical`](ModeSpec::physical) colours, taken modulo their number. In the
    ///   BBC modes these are the 16 BBC colours (the [`bbc`](crate::bbc) constants):
    ///
    /// | No. | Colour  | No. | Colour                 |
    /// |-----|---------|-----|------------------------|
    /// | 0   | black   | 8   | flashing black/white   |
    /// | 1   | red     | 9   | flashing red/cyan      |
    /// | 2   | green   | 10  | flashing green/magenta |
    /// | 3   | yellow  | 11  | flashing yellow/blue   |
    /// | 4   | blue    | 12  | flashing blue/yellow   |
    /// | 5   | magenta | 13  | flashing magenta/green |
    /// | 6   | cyan    | 14  | flashing cyan/red      |
    /// | 7   | white   | 15  | flashing white/black   |
    ///
    /// For any other RGB colour use [`palette_rgb`](Screen::palette_rgb); to undo
    /// all palette changes use [`reset_palette`](Screen::reset_palette).
    ///
    /// # BBC BASIC
    ///
    /// `VDU 19,l,p,0,0,0` (the three zeros are padding on the BBC Micro). Through
    /// [`vdu`](Screen::vdu), a physical colour of 16 is special: it takes the next
    /// three bytes as red, green and blue (see `palette_rgb`).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(1);              // MODE 1: 0 black, 1 red, 2 yellow, 3 white
    /// s.gcol(0, 2).rect_fill(0, 0, 640, 1024); // draw in logical colour 2 (yellow)
    /// s.palette(2, BLUE);                      // VDU 19,2,4,0,0,0
    /// assert_eq!(s.get_px(0, 0), Some(2));     // the pixels still hold 2...
    /// assert_eq!(s.physical_colour(2).rgb(false), Rgb(0, 0, 255)); // ...now blue
    /// ```
    pub fn palette(&mut self, logical: u8, physical: u8) -> &mut Self {
        let l = self.spec.wrap_colour(logical as u32) as usize;
        let n = self.spec.physical.len();
        self.palette[l] = self.spec.physical[physical as usize % n];
        self
    }

    /// Make a logical colour show as any RGB colour, beyond the BBC's eight.
    /// (The Archimedes spelled this `VDU 19,l,16,r,g,b`.)
    ///
    /// Sets palette entry `logical` (wrapped to the mode's colour count) to the
    /// steady colour `rgb`, whatever the mode's physical colours are. As with
    /// [`palette`](Screen::palette), existing pixels of that logical colour change
    /// appearance too.
    ///
    /// # BBC BASIC
    ///
    /// No BBC Micro equivalent (its hardware had only the 16 colours of
    /// [`palette`](Screen::palette)). Later Acorn machines used
    /// `VDU 19,l,16,r,g,b`, and [`vdu`](Screen::vdu) accepts that form.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{Physical, Rgb, Screen};
    ///
    /// let mut s = Screen::new(1);
    /// s.palette_rgb(1, Rgb::hex(0xFF8800));    // orange
    /// assert_eq!(s.physical_colour(1), Physical::Solid(Rgb(255, 136, 0)));
    /// s.vdu(&[19, 2, 16, 0, 128, 255]);        // the same through the VDU stream
    /// assert_eq!(s.physical_colour(2).rgb(false), Rgb(0, 128, 255));
    /// ```
    pub fn palette_rgb(&mut self, logical: u8, rgb: Rgb) -> &mut Self {
        let l = self.spec.wrap_colour(logical as u32) as usize;
        self.palette[l] = Physical::Solid(rgb);
        self
    }

    /// Make a logical colour flash between two RGB colours.
    ///
    /// Like the BBC's flashing colours 8–15, but with any pair of colours. Palette
    /// entry `logical` (wrapped to the mode's colour count) becomes
    /// [`Physical::Flashing`]`(a, b)`: `a` shows in the first flash phase
    /// (`false`), `b` in the second. A PNG shows one phase (see
    /// [`Export::phase`](crate::Export::phase));
    /// [`save_flashing_gif`](Screen::save_flashing_gif) alternates them.
    ///
    /// ```
    /// use pixel_art::{Rgb, Screen};
    ///
    /// let mut s = Screen::new(1);
    /// s.palette_flash(3, Rgb(255, 0, 0), Rgb(255, 255, 0));
    /// assert!(s.has_flashing());
    /// assert_eq!(s.palette_rgb_list(false)[3], Rgb(255, 0, 0));
    /// assert_eq!(s.palette_rgb_list(true)[3], Rgb(255, 255, 0));
    /// ```
    pub fn palette_flash(&mut self, logical: u8, a: Rgb, b: Rgb) -> &mut Self {
        let l = self.spec.wrap_colour(logical as u32) as usize;
        self.palette[l] = Physical::Flashing(a, b);
        self
    }

    /// `VDU 20`: restore the default palette and text/graphics colours.
    ///
    /// Precisely: the palette is rebuilt from the mode's
    /// [`default_map`](ModeSpec::default_map); the graphics foreground and the text
    /// foreground become the mode's default foreground colour (white in the BBC
    /// modes) and both backgrounds become colour 0; both graphics actions become
    /// [`Action::Set`]. Pixels, windows, the origin, cursors and the ECF patterns
    /// are not changed.
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.palette(1, BLUE).gcol(3, YELLOW);
    /// s.reset_palette();                        // VDU 20
    /// assert_eq!(s.physical_colour(1).rgb(false), Rgb(255, 0, 0));
    /// assert_eq!(s.current_action(), Action::Set);
    /// assert_eq!(s.foreground(), &Paint::Colour(WHITE));
    /// ```
    pub fn reset_palette(&mut self) -> &mut Self {
        self.reset_palette_only();
        self.reset_colours();
        self
    }

    /// What a logical colour currently looks like.
    ///
    /// The palette entry for `logical`, which is wrapped to the mode's colour count
    /// first (so in MODE 1, colour 5 reports the same as colour 1).
    ///
    /// ```
    /// use pixel_art::{Rgb, Screen};
    /// let s = Screen::new(1);
    /// assert_eq!(s.physical_colour(2).rgb(false), Rgb(255, 255, 0)); // yellow
    /// assert_eq!(s.physical_colour(5), s.physical_colour(1));
    /// ```
    pub fn physical_colour(&self, logical: u8) -> Physical {
        self.palette[self.spec.wrap_colour(logical as u32) as usize]
    }

    /// The whole logical → physical palette.
    ///
    /// Entry `i` is what logical colour `i` looks like; there is one entry per
    /// logical colour.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// assert_eq!(Screen::new(1).palette_entries().len(), 4);
    /// ```
    pub fn palette_entries(&self) -> &[Physical] {
        &self.palette
    }

    /// The palette resolved to RGB for one flash phase.
    ///
    /// One [`Rgb`] per logical colour: steady colours as they are, flashing ones
    /// in the given phase (`false` = first colour, `true` = second). This is the
    /// colour table the exporters use.
    ///
    /// ```
    /// use pixel_art::{Rgb, Screen};
    /// let s = Screen::new(0);
    /// assert_eq!(s.palette_rgb_list(false), vec![Rgb(0, 0, 0), Rgb(255, 255, 255)]);
    /// ```
    pub fn palette_rgb_list(&self, phase: bool) -> Vec<Rgb> {
        self.palette.iter().map(|p| p.rgb(phase)).collect()
    }

    /// Store a pattern in ECF slot 1–4, for use with `GCOL 16*slot+action, 0`
    /// or `Paint::Ecf(slot - 1)`.
    ///
    /// ECF (*extended colour fill*) patterns come from the BBC's Graphics Extension
    /// ROM: four numbered patterns that `GCOL` can select in place of a colour.
    /// After `set_ecf(n, p)`, `gcol(16 × n + action, c)` paints with `p` (as the
    /// foreground if `c` < 128, the background otherwise). Anything already
    /// painting with slot `n` (a [`Paint::Ecf`]) uses the new pattern from now on;
    /// pixels already drawn are not changed.
    ///
    /// The pattern can be any size and use any logical colours; it is anchored to
    /// the screen's pixel grid (see [`Pattern`]). The BBC way to define one is
    /// `VDU 23,(1 + n),b1,...,b8` with bytes in screen-memory format, which
    /// [`vdu`](Screen::vdu) also accepts (see [`Paint::Ecf`] for the details).
    ///
    /// # Default patterns
    ///
    /// Every mode change (and `VDU 23,11`) loads this crate's defaults:
    ///
    /// | Colours | Slot 1 | Slot 2 | Slot 3 | Slot 4 |
    /// |---|---|---|---|---|
    /// | 2 | 25% of 1 on 0 | checker 0/1 | 75% of 1 on 0 | stripes 0/1 |
    /// | 4 | checker 1/2 | checker 2/3 | checker 1/3 | checker 0/1 |
    /// | 16 | checker 1/3 | checker 4/6 | checker 1/5 | checker 2/6 |
    /// | other `n` | 25% of `n−1` on 0 | checker 0/`n−1` | 75% of `n−1` on 0 | stripes 0/`n−1` |
    ///
    /// "25%" and "75%" are [`Pattern::dither`] mixes and "stripes" are
    /// [`Pattern::hstripes`]. With the default palettes the 4-colour checkers look
    /// orange (red/yellow), pale yellow (yellow/white), pink (red/white) and dark
    /// red (black/red); the 16-colour ones look orange (red/yellow), sky blue
    /// (blue/cyan), purple (red/magenta) and sea green (green/cyan).
    ///
    /// # Panics
    ///
    /// If `slot` is not 1, 2, 3 or 4.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.set_ecf(2, Pattern::hstripes(RED, BLUE));
    /// s.gcol(32, 0).rect_fill(0, 0, 1280, 1024); // GCOL 32,0: ECF pattern 2
    /// assert_eq!(s.get_px(0, 0), Some(RED));
    /// assert_eq!(s.get_px(0, 1), Some(BLUE));
    /// ```
    pub fn set_ecf(&mut self, slot: u8, pattern: Pattern) -> &mut Self {
        assert!((1..=4).contains(&slot), "ECF slots are numbered 1 to 4");
        self.ecf[(slot - 1) as usize] = pattern;
        self
    }

    /// The dot-dash pattern for dotted lines (`VDU 23,6,...`): each set bit,
    /// most significant first, is a plotted pixel. Default `0b10101010`.
    ///
    /// Dotted lines ([`dotted_line`](Screen::dotted_line) and `PLOT` codes 16–31
    /// and 48–63) step along the line one pixel at a time and consult one bit of
    /// the pattern per pixel: bit 7 first, then bit 6, and so on; a 1 plots the
    /// pixel and a 0 skips it. After 8 pixels (or the length set by
    /// [`set_dot_length`](Screen::set_dot_length)) the pattern repeats. Each
    /// dotted line starts from the beginning of the pattern, except `PLOT` 48–63,
    /// which continue where the previous dotted line stopped. Calling this also
    /// restarts the pattern.
    ///
    /// The default `0b1010_1010` plots every other pixel.
    ///
    /// # BBC BASIC
    ///
    /// `VDU 23,6,bits,0,0,0,0,0,0,0` (only the first byte is used).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 3).set_dot_pattern(0b1111_0000);  // dashes: 4 on, 4 off
    /// s.dotted_line(0, 1020, 1279, 1020);         // along the top pixel row
    /// let row: Vec<u8> = (0..10).map(|x| s.get_px(x, 0).unwrap()).collect();
    /// assert_eq!(row, [3, 3, 3, 3, 0, 0, 0, 0, 3, 3]);
    /// ```
    pub fn set_dot_pattern(&mut self, bits: u8) -> &mut Self {
        self.dot_pattern = bits;
        self.dot_pos = 0;
        self
    }

    /// How many pixels of the dot pattern are used before it repeats
    /// (1–64, default 8; `*FX 163,242,n` on the BBC). Lengths over 8 stretch
    /// each bit across several pixels.
    ///
    /// `n` is clamped to 1–64. For `n` up to 8, the first `n` bits of the
    /// [dot pattern](Screen::set_dot_pattern) (most significant first) are used,
    /// one per pixel, repeating every `n` pixels. For `n` over 8, pixel `i` of each
    /// repeat uses bit `i × 8 / n` (rounded down), so each of the 8 bits covers
    /// about `n / 8` pixels. Also restarts the pattern.
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 3).set_dot_pattern(0b1000_0000).set_dot_length(16);
    /// s.dotted_line(0, 1020, 1279, 1020);  // 2 pixels on, 14 off
    /// let row: Vec<u8> = (0..18).map(|x| s.get_px(x, 0).unwrap()).collect();
    /// assert_eq!(row, [3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 3]);
    /// ```
    pub fn set_dot_length(&mut self, n: u32) -> &mut Self {
        self.dot_len = n.clamp(1, 64);
        self.dot_pos = 0;
        self
    }

    /// Whether step `i` of a dotted line plots, per the dot pattern and length.
    pub(crate) fn dot_on(&self, i: u32) -> bool {
        let len = self.dot_len.max(1);
        let pos = i % len;
        let bit = if len <= 8 { pos } else { pos * 8 / len };
        self.dot_pattern & (0x80 >> bit) != 0
    }

    /// Choose how shaded fills dither between colours.
    ///
    /// Affects everything drawn afterwards that blends a smooth value into a ramp
    /// of colours (gradients, shaded shapes, spheres, stipples and glows, density
    /// plots, fractals, lit 3D solids) and how [`paint_rgb`](Screen::paint_rgb) and
    /// [`draw_image`](Screen::draw_image) reduce full colour to the palette. See
    /// [`Dither`] for what each option looks like. Pixels already drawn are not
    /// changed. The default is [`Dither::Bayer8`], and the setting survives
    /// [`set_mode`](Screen::set_mode). No BBC equivalent.
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.set_dither(Dither::None).shade(&[BLACK, WHITE], |x, _| x / 1280.0);
    /// assert_eq!(s.get_px(0, 0), Some(BLACK));   // left edge: t ≈ 0
    /// assert_eq!(s.get_px(159, 0), Some(WHITE)); // right edge: t ≈ 1
    /// ```
    pub fn set_dither(&mut self, dither: Dither) -> &mut Self {
        self.dither = dither;
        self
    }

    /// The current dither (see [`set_dither`](Screen::set_dither)).
    pub fn dither(&self) -> Dither {
        self.dither
    }

    /// Redefine a character (`VDU 23,code,b0,...,b7`); top row first, MSB
    /// leftmost.
    ///
    /// # Arguments
    ///
    /// * `code` — the character code, 0–255. Codes 32–126 are ASCII and start
    ///   with the built-in font; the others start blank. [`print`](Screen::print)
    ///   treats 0–31 and 127 as VDU control codes, so glyphs for those codes only
    ///   appear through [`text`](Screen::text). To print codes 128–255 use the
    ///   characters `'\u{80}'` to `'\u{FF}'`.
    /// * `glyph` — eight bytes, one per pixel row, top row first. In each byte bit
    ///   7 (the most significant, `0x80`) is the leftmost pixel and bit 0 the
    ///   rightmost; a 1 is drawn in the text or graphics foreground colour and a 0
    ///   in the text background (`VDU 4` text) or left transparent (`VDU 5` text and
    ///   [`text`](Screen::text)).
    ///
    /// Only text drawn afterwards uses the new shape. Definitions survive
    /// [`set_mode`](Screen::set_mode). Ready-made shapes are in
    /// [`font::udg`](crate::font::udg).
    ///
    /// # BBC BASIC
    ///
    /// `VDU 23,code,b0,b1,b2,b3,b4,b5,b6,b7` (codes 32–255 through
    /// [`vdu`](Screen::vdu); lower codes after 23 are other commands).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    /// use pixel_art::font::udg;
    ///
    /// let mut s = Screen::new(1);
    /// s.define_char(128, udg::ALIEN);           // VDU 23,128,24,60,126,...
    /// assert_eq!(s.glyph(128), udg::ALIEN);
    /// s.gcol(0, 2).text(0, 1023, "\u{80}");     // draw it at the top-left
    /// assert_eq!(s.get_px(3, 0), Some(2));      // first row is 0x18 = 0b0001_1000
    /// assert_eq!(s.get_px(0, 0), Some(0));
    /// ```
    pub fn define_char(&mut self, code: u8, glyph: Glyph) -> &mut Self {
        self.font.define(code, glyph);
        self
    }

    /// The glyph currently defined for a character: eight row bytes, top row
    /// first, most significant bit leftmost (see
    /// [`define_char`](Screen::define_char)).
    pub fn glyph(&self, code: u8) -> Glyph {
        *self.font.glyph(code)
    }

    // ------------------------------------------------------------------
    // Windows and origin
    // ------------------------------------------------------------------

    /// `VDU 29,x;y;`: move the graphics origin. All later coordinates are
    /// relative to it.
    ///
    /// `(x, y)` is in *absolute* logical coordinates, measured from the bottom-left
    /// corner of the screen; it is not relative to the previous origin. After
    /// this, a drawing call at `(0, 0)` draws at `(x, y)` on the screen, and
    /// negative coordinates reach the area left of or below the origin.
    ///
    /// Moving the origin does not move the graphics cursor on the screen (so
    /// [`cursor`](Screen::cursor) reports a different relative position), the
    /// graphics window, or patterns and dithers (which are anchored to pixels).
    /// It is reset to (0, 0) by [`reset_windows`](Screen::reset_windows) and mode
    /// changes.
    ///
    /// # BBC BASIC
    ///
    /// `VDU 29,x;y;` (in [`vdu!`](crate::vdu!) write `vdu!(s => 29, x; y;)`).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);
    /// s.origin(640, 512);                       // the centre of the screen
    /// s.gcol(0, 1).point(0, 0);
    /// assert_eq!(s.to_pixel(0, 0), (160, 127));
    /// assert_eq!(s.pixel_at(0, 0), Some(1));
    /// assert_eq!(s.pixel_at(-640, -512), Some(0)); // the bottom-left corner
    /// ```
    pub fn origin(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.origin = (x.f(), y.f());
        self
    }

    /// `VDU 24,l;b;r;t;`: restrict graphics to a rectangle (logical
    /// coordinates relative to the origin, inclusive).
    ///
    /// # Arguments
    ///
    /// `left`, `bottom`, `right`, `top`: the edges in logical coordinates relative
    /// to the current graphics origin, in the same order as BBC BASIC's `VDU 24`.
    /// The window is every pixel from the one containing `(left, bottom)` to the
    /// one containing `(right, top)`, both included. Edges given the wrong way
    /// round are swapped.
    ///
    /// # Behaviour
    ///
    /// * The rectangle is converted to pixels immediately, so moving the origin
    ///   later does not move the window.
    /// * It is clipped to the screen. If it lies completely off the screen, the
    ///   call is ignored and the previous window stays.
    /// * All graphics drawing is clipped to the window: `PLOT` and every shape,
    ///   fill, shading, sprite and image method, [`text`](Screen::text) and `VDU 5`
    ///   text. [`clg`](Screen::clg) fills exactly the window, and
    ///   [`pixel_at`](Screen::pixel_at) returns `None` outside it.
    /// * Not clipped: [`set_px`](Screen::set_px), [`clear`](Screen::clear),
    ///   [`cls`](Screen::cls) and `VDU 4` text, which uses the
    ///   [text window](Screen::text_window) instead.
    /// * The graphics cursor does not move. [`reset_windows`](Screen::reset_windows)
    ///   (`VDU 26`) and mode changes restore the full-screen window.
    ///
    /// # BBC BASIC
    ///
    /// `VDU 24,l;b;r;t;` (in [`vdu!`](crate::vdu!) write
    /// `vdu!(s => 24, l; b; r; t;)`).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);
    /// s.graphics_window(0, 0, 639, 511);        // the bottom-left quarter
    /// s.gcol(0, 128 + 2).clg();                 // fill it with background colour 2
    /// assert_eq!(s.pixel_at(100, 100), Some(2));
    /// assert_eq!(s.pixel_at(1000, 800), None);  // outside the window
    /// assert_eq!(s.get_px(319, 0), Some(0));    // pixels outside are untouched
    /// ```
    pub fn graphics_window(
        &mut self,
        left: impl Coord,
        bottom: impl Coord,
        right: impl Coord,
        top: impl Coord,
    ) -> &mut Self {
        let (l, b) = self.abs(left.f(), bottom.f());
        let (r, t) = self.abs(right.f(), top.f());
        let (x0, y1) = self.px_of(l.min(r), b.min(t));
        let (x1, y0) = self.px_of(l.max(r), b.max(t));
        if let Some(w) = (PxRect { x0, y0, x1, y1 }).intersect(&self.full_rect()) {
            self.gwin = w;
        }
        self
    }

    /// `VDU 28,l,b,r,t`: restrict text to a rectangle of character cells.
    ///
    /// # Arguments
    ///
    /// `left`, `bottom`, `right`, `top`: character cells, in the same order as BBC
    /// BASIC's `VDU 28`. Columns count from 0 at the left; rows count from 0 at the
    /// **top**, so `bottom` is the larger row number. All four edges are included.
    /// A cell is 8×8 pixels, so the screen has
    /// [`text_cols`](ModeSpec::text_cols) × [`text_rows`](ModeSpec::text_rows)
    /// cells (40×32 in MODE 1).
    ///
    /// # Behaviour
    ///
    /// * The window is accepted only if `left ≤ right`, `top ≤ bottom`, `right` is
    ///   less than the number of columns and `bottom` less than the number of rows.
    ///   Otherwise the call is ignored completely.
    /// * When accepted, the text cursor moves to the window's top-left cell.
    /// * `VDU 4` text ([`print`](Screen::print)), [`tab`](Screen::tab),
    ///   [`cls`](Screen::cls) and scrolling are confined to the window; text
    ///   cursor positions are reported relative to it. Graphics are not affected.
    /// * [`reset_windows`](Screen::reset_windows) (`VDU 26`) and mode changes
    ///   restore the full-screen text window.
    ///
    /// # BBC BASIC
    ///
    /// `VDU 28,l,b,r,t`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);                    // 40×32 characters
    /// s.text_window(5, 20, 34, 10);                  // columns 5–34, rows 10–20
    /// s.colour(128 + 1).cls();                       // clear just the window to red
    /// assert_eq!(s.get_px(5 * 8, 10 * 8), Some(1));  // the window's top-left pixel
    /// assert_eq!(s.get_px(0, 0), Some(0));           // outside the window
    /// assert_eq!(s.text_cursor(), (0, 0));           // home, relative to the window
    /// ```
    pub fn text_window(&mut self, left: u8, bottom: u8, right: u8, top: u8) -> &mut Self {
        let cols = self.spec.text_cols() as i32;
        let rows = self.spec.text_rows() as i32;
        let (l, b, r, t) = (left as i32, bottom as i32, right as i32, top as i32);
        if l <= r && t <= b && r < cols && b < rows {
            self.twin = (l, t, r, b);
            self.tcur = (l, t);
        }
        self
    }

    /// `VDU 26`: restore full-screen windows and reset the origin.
    ///
    /// The graphics window and the text window both become the whole screen, the
    /// graphics origin returns to (0, 0) and the text cursor moves to the top-left
    /// cell. The graphics cursor stays where it is on the screen. Colours, the
    /// palette and pixels are not changed.
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);
    /// s.origin(640, 512).graphics_window(0, 0, 100, 100).text_window(0, 5, 10, 0);
    /// s.reset_windows();                             // VDU 26
    /// assert_eq!(s.to_pixel(0, 0), (0, 255));        // origin back at the bottom-left
    /// assert_eq!(s.pixel_at(1279, 1023), Some(0));   // the whole screen is in the window
    /// ```
    pub fn reset_windows(&mut self) -> &mut Self {
        self.reset_windows_only();
        self.tcur = (self.twin.0, self.twin.1);
        self
    }

    // ------------------------------------------------------------------
    // Clearing
    // ------------------------------------------------------------------

    /// `CLG`: fill the graphics window with the background paint and action.
    ///
    /// Every pixel of the [graphics window](Screen::graphics_window) is combined
    /// with the graphics background (set with `gcol(action, 128 + colour)` or
    /// [`bg`](Screen::bg)) using the background action. With the default action
    /// [`Set`](Action::Set) that simply fills the window; a pattern background
    /// fills it with the pattern; an EOR background toggles it. No cursor moves.
    ///
    /// The three ways to clear compare like this:
    ///
    /// | Method | BBC | Area | Colour | Action |
    /// |---|---|---|---|---|
    /// | `clg` | `CLG`, `VDU 16` | graphics window | graphics background | background action |
    /// | [`cls`](Screen::cls) | `CLS`, `VDU 12` | text window | text background | none |
    /// | [`clear`](Screen::clear) | — | whole screen | the argument | none |
    ///
    /// # BBC BASIC
    ///
    /// `CLG`, or `VDU 16`. In `VDU 5` mode, `VDU 12` (normally `CLS`) does a `CLG`
    /// too, and also moves the graphics cursor to the window's top-left.
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 128 + 1).clg();               // GCOL 0,129: CLG
    /// assert_eq!(s.get_px(0, 0), Some(1));
    /// s.gcol(3, 128 + 3).clg();               // EOR background: 1 EOR 3 = 2
    /// assert_eq!(s.get_px(0, 0), Some(2));
    /// ```
    pub fn clg(&mut self) -> &mut Self {
        let w = self.gwin;
        for y in w.y0..=w.y1 {
            self.put_span(Span { y, x0: w.x0, x1: w.x1 }, Ink::Bg);
        }
        self
    }

    /// `CLS`: clear the text window to the text background colour and home
    /// the text cursor.
    ///
    /// Every pixel of the [text window](Screen::text_window) is set directly to the
    /// text background colour (`COLOUR 128 + c`, see [`colour`](Screen::colour)),
    /// ignoring the graphics window, graphics colours and actions. The text cursor
    /// moves to the window's top-left cell; the graphics cursor does not move. This
    /// method always clears the text window, whether or not `VDU 5` is active (see
    /// [`clg`](Screen::clg) for how the three clearing methods differ).
    ///
    /// # BBC BASIC
    ///
    /// `CLS`, or `VDU 12` in `VDU 4` mode.
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 128 + 2).clg();
    /// s.colour(128 + 1).cls();
    /// assert_eq!(s.get_px(0, 0), Some(1)); // the text background, not the graphics one
    /// ```
    pub fn cls(&mut self) -> &mut Self {
        let (l, t, r, b) = self.twin;
        let c = self.tbg;
        for py in t * 8..(b + 1) * 8 {
            for px in l * 8..(r + 1) * 8 {
                self.set_px(px, py, c);
            }
        }
        self.tcur = (l, t);
        self
    }

    /// Fill the whole screen with one colour, ignoring windows and actions.
    ///
    /// `colour` is a logical colour, wrapped to the mode's colour count. Every
    /// pixel is set, whatever the graphics and text windows; no cursor or other
    /// state changes. No direct BBC equivalent (the nearest is `CLG` with a
    /// full-screen window).
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.graphics_window(0, 0, 100, 100).clear(BLUE);
    /// assert_eq!(s.get_px(159, 0), Some(BLUE)); // outside the window too
    /// ```
    pub fn clear(&mut self, colour: u8) -> &mut Self {
        let c = self.spec.wrap_colour(colour as u32);
        self.pix.fill(c);
        self
    }
}

/// The ECF patterns a mode starts with (see [`Screen::set_ecf`]).
pub(crate) fn default_ecf(colours: u16) -> [Pattern; 4] {
    use crate::pattern::Pattern as P;
    match colours {
        2 => [P::dither(0, 1, 0.25), P::checker(0, 1), P::dither(0, 1, 0.75), P::hstripes(0, 1)],
        4 => [P::checker(1, 2), P::checker(2, 3), P::checker(1, 3), P::checker(0, 1)],
        16 => [P::checker(1, 3), P::checker(4, 6), P::checker(1, 5), P::checker(2, 6)],
        n => {
            let top = (n - 1) as u8;
            [P::dither(0, top, 0.25), P::checker(0, top), P::dither(0, top, 0.75), P::hstripes(0, top)]
        }
    }
}
