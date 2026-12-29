//! The [`Screen`]: a framebuffer plus the BBC Micro's graphics and text
//! state (colours, actions, palette, windows, origin and cursors).

use crate::colour::{Physical, Rgb};
use crate::font::{Font, Glyph};
use crate::mode::ModeSpec;
use crate::pattern::{Dither, Paint, Pattern};
use crate::raster::{PixelSet, PxRect, Span};

/// Anything usable as a coordinate: all integer and float types.
///
/// Drawing methods take `impl Coord`, so `s.draw(640, 512)` and
/// `s.draw(x * 1.5, y)` both work.
pub trait Coord: Copy {
    /// The value as an `f64`.
    fn f(self) -> f64;
}

macro_rules! coord_impl {
    ($($t:ty),*) => { $(impl Coord for $t { #[inline] fn f(self) -> f64 { self as f64 } })* };
}
coord_impl!(i8, i16, i32, i64, isize, u8, u16, u32, u64, usize, f32, f64);

/// How a plotted colour combines with what is already on screen: the first
/// argument of BBC BASIC's `GCOL action, colour`.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum Action {
    /// 0: replace the pixel.
    #[default]
    Set = 0,
    /// 1: OR with the pixel.
    Or = 1,
    /// 2: AND with the pixel.
    And = 2,
    /// 3: exclusive-OR with the pixel. Plotting the same thing twice
    /// restores what was there: the basis of countless BBC effects.
    Eor = 3,
    /// 4: invert the pixel (ignores the colour).
    Invert = 4,
    /// 5: leave the pixel alone.
    Keep = 5,
    /// 6: AND with the inverse of the colour.
    AndNot = 6,
    /// 7: OR with the inverse of the colour.
    OrNot = 7,
}

impl Action {
    /// The action for a `GCOL` action number (low 3 bits).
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
#[derive(Clone)]
pub struct Screen {
    pub(crate) spec: ModeSpec,
    pub(crate) pix: Vec<u8>,
    pub(crate) palette: Vec<Physical>,
    pub(crate) font: Font,
    pub(crate) fg: Paint,
    pub(crate) fg_action: Action,
    pub(crate) bg: Paint,
    pub(crate) bg_action: Action,
    pub(crate) origin: (f64, f64),
    pub(crate) gwin: PxRect,
    /// Graphics cursor history, absolute logical coords: [current, previous, one before].
    pub(crate) pts: [(f64, f64); 3],
    pub(crate) dot_pattern: u8,
    pub(crate) dot_len: u32,
    pub(crate) dot_pos: u32,
    pub(crate) ecf: [Pattern; 4],
    pub(crate) dither: Dither,
    pub(crate) tfg: u8,
    pub(crate) tbg: u8,
    /// Text cursor (column, row) in absolute character cells.
    pub(crate) tcur: (i32, i32),
    /// Text window (left, top, right, bottom), inclusive character cells.
    pub(crate) twin: (i32, i32, i32, i32),
    pub(crate) vdu5: bool,
    pub(crate) vq: Vec<u8>,
    pub(crate) vneed: usize,
    pub(crate) vdisabled: bool,
}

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
    pub fn set_mode(&mut self, mode: impl Into<ModeSpec>) -> &mut Self {
        self.spec = mode.into();
        self.reset_state();
        self
    }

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

    fn reset_palette_only(&mut self) {
        let spec = &self.spec;
        self.palette = spec
            .default_map
            .iter()
            .map(|&p| spec.physical[p as usize % spec.physical.len()])
            .collect();
    }

    fn reset_colours(&mut self) {
        let f = self.spec.default_text_fg;
        self.fg = Paint::Colour(f);
        self.bg = Paint::Colour(0);
        self.fg_action = Action::Set;
        self.bg_action = Action::Set;
        self.tfg = f;
        self.tbg = 0;
    }

    fn reset_windows_only(&mut self) {
        self.gwin = self.full_rect();
        self.origin = (0.0, 0.0);
        self.twin = (0, 0, self.spec.text_cols() as i32 - 1, self.spec.text_rows() as i32 - 1);
    }

    pub(crate) fn full_rect(&self) -> PxRect {
        PxRect { x0: 0, y0: 0, x1: self.spec.width as i32 - 1, y1: self.spec.height as i32 - 1 }
    }

    // ------------------------------------------------------------------
    // Geometry and coordinate conversion
    // ------------------------------------------------------------------

    /// The mode description.
    pub fn spec(&self) -> &ModeSpec {
        &self.spec
    }

    /// Width in pixels.
    pub fn width(&self) -> u32 {
        self.spec.width
    }

    /// Height in pixels.
    pub fn height(&self) -> u32 {
        self.spec.height
    }

    /// Number of logical colours.
    pub fn colours(&self) -> u16 {
        self.spec.colours
    }

    /// Size of the logical coordinate space (1280×1024 in BBC modes).
    pub fn logical_size(&self) -> (u32, u32) {
        (self.spec.logical_width(), self.spec.logical_height())
    }

    /// The raw framebuffer: one logical colour per pixel, row-major from
    /// the top-left.
    pub fn pixels(&self) -> &[u8] {
        &self.pix
    }

    /// Logical units per pixel `(x, y)`.
    pub fn units(&self) -> (f64, f64) {
        (self.spec.x_units as f64, self.spec.y_units as f64)
    }

    /// Absolute logical → pixel (snapped).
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
    pub fn to_pixel(&self, x: impl Coord, y: impl Coord) -> (i32, i32) {
        let (ax, ay) = self.abs(x.f(), y.f());
        self.px_of(ax, ay)
    }

    /// The logical coordinates (relative to the origin) of the centre of
    /// pixel `(px, py)`.
    pub fn from_pixel(&self, px: i32, py: i32) -> (f64, f64) {
        let (ax, ay) = self.centre_abs(px, py);
        (ax - self.origin.0, ay - self.origin.1)
    }

    /// The graphics cursor, relative to the origin.
    pub fn cursor(&self) -> (f64, f64) {
        (self.pts[0].0 - self.origin.0, self.pts[0].1 - self.origin.1)
    }

    pub(crate) fn push_point(&mut self, ax: f64, ay: f64) {
        self.pts = [(ax, ay), self.pts[0], self.pts[1]];
    }

    // ------------------------------------------------------------------
    // Pixel access
    // ------------------------------------------------------------------

    /// The colour of pixel `(px, py)`, or `None` off-screen.
    pub fn get_px(&self, px: i32, py: i32) -> Option<u8> {
        self.full_rect()
            .contains(px, py)
            .then(|| self.pix[(py as u32 * self.spec.width + px as u32) as usize])
    }

    /// Set pixel `(px, py)` to a colour directly, ignoring the graphics
    /// window and action.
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
    pub fn pixel_at(&self, x: impl Coord, y: impl Coord) -> Option<u8> {
        let (px, py) = self.to_pixel(x, y);
        if self.gwin.contains(px, py) {
            self.get_px(px, py)
        } else {
            None
        }
    }

    #[inline]
    pub(crate) fn raw(&self, px: i32, py: i32) -> u8 {
        self.pix[(py as u32 * self.spec.width + px as u32) as usize]
    }

    pub(crate) fn paint_at(&self, paint: &Paint, px: i32, py: i32) -> u8 {
        match paint {
            Paint::Colour(c) => *c,
            Paint::Pattern(p) => p.at(px, py),
            Paint::Ecf(n) => self.ecf[(*n & 3) as usize].at(px, py),
        }
    }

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
    pub fn fg(&mut self, paint: impl Into<Paint>) -> &mut Self {
        self.fg = self.wrap_paint(paint.into());
        self
    }

    /// Set the graphics background to a colour or pattern (used by
    /// [`clg`](Screen::clg) and background plots).
    pub fn bg(&mut self, paint: impl Into<Paint>) -> &mut Self {
        self.bg = self.wrap_paint(paint.into());
        self
    }

    fn wrap_paint(&self, p: Paint) -> Paint {
        match p {
            Paint::Colour(c) => Paint::Colour(self.spec.wrap_colour(c as u32)),
            other => other,
        }
    }

    /// Set the foreground plotting action.
    pub fn action(&mut self, action: Action) -> &mut Self {
        self.fg_action = action;
        self
    }

    /// The current foreground paint.
    pub fn foreground(&self) -> &Paint {
        &self.fg
    }

    /// The current foreground action.
    pub fn current_action(&self) -> Action {
        self.fg_action
    }

    /// BBC BASIC's `COLOUR c`: text foreground, or background if `c >= 128`.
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
    pub fn palette(&mut self, logical: u8, physical: u8) -> &mut Self {
        let l = self.spec.wrap_colour(logical as u32) as usize;
        let n = self.spec.physical.len();
        self.palette[l] = self.spec.physical[physical as usize % n];
        self
    }

    /// Make a logical colour show as any RGB colour, beyond the BBC's eight.
    /// (The Archimedes spelled this `VDU 19,l,16,r,g,b`.)
    pub fn palette_rgb(&mut self, logical: u8, rgb: Rgb) -> &mut Self {
        let l = self.spec.wrap_colour(logical as u32) as usize;
        self.palette[l] = Physical::Solid(rgb);
        self
    }

    /// Make a logical colour flash between two RGB colours.
    pub fn palette_flash(&mut self, logical: u8, a: Rgb, b: Rgb) -> &mut Self {
        let l = self.spec.wrap_colour(logical as u32) as usize;
        self.palette[l] = Physical::Flashing(a, b);
        self
    }

    /// `VDU 20`: restore the default palette and text/graphics colours.
    pub fn reset_palette(&mut self) -> &mut Self {
        self.reset_palette_only();
        self.reset_colours();
        self
    }

    /// What a logical colour currently looks like.
    pub fn physical_colour(&self, logical: u8) -> Physical {
        self.palette[self.spec.wrap_colour(logical as u32) as usize]
    }

    /// The whole logical → physical palette.
    pub fn palette_entries(&self) -> &[Physical] {
        &self.palette
    }

    /// The palette resolved to RGB for one flash phase.
    pub fn palette_rgb_list(&self, phase: bool) -> Vec<Rgb> {
        self.palette.iter().map(|p| p.rgb(phase)).collect()
    }

    /// Store a pattern in ECF slot 1–4, for use with `GCOL 16*slot+action, 0`
    /// or `Paint::Ecf(slot - 1)`.
    pub fn set_ecf(&mut self, slot: u8, pattern: Pattern) -> &mut Self {
        assert!((1..=4).contains(&slot), "ECF slots are numbered 1 to 4");
        self.ecf[(slot - 1) as usize] = pattern;
        self
    }

    /// The dot-dash pattern for dotted lines (`VDU 23,6,...`): each set bit,
    /// most significant first, is a plotted pixel. Default `0b10101010`.
    pub fn set_dot_pattern(&mut self, bits: u8) -> &mut Self {
        self.dot_pattern = bits;
        self.dot_pos = 0;
        self
    }

    /// How many pixels of the dot pattern are used before it repeats
    /// (1–64, default 8; `*FX 163,242,n` on the BBC). Lengths over 8 stretch
    /// each bit across several pixels.
    pub fn set_dot_length(&mut self, n: u32) -> &mut Self {
        self.dot_len = n.clamp(1, 64);
        self.dot_pos = 0;
        self
    }

    pub(crate) fn dot_on(&self, i: u32) -> bool {
        let len = self.dot_len.max(1);
        let pos = i % len;
        let bit = if len <= 8 { pos } else { pos * 8 / len };
        self.dot_pattern & (0x80 >> bit) != 0
    }

    /// Choose how shaded fills dither between colours.
    pub fn set_dither(&mut self, dither: Dither) -> &mut Self {
        self.dither = dither;
        self
    }

    /// The current dither.
    pub fn dither(&self) -> Dither {
        self.dither
    }

    /// Redefine a character (`VDU 23,code,b0,...,b7`); top row first, MSB
    /// leftmost.
    pub fn define_char(&mut self, code: u8, glyph: Glyph) -> &mut Self {
        self.font.define(code, glyph);
        self
    }

    /// The glyph currently defined for a character.
    pub fn glyph(&self, code: u8) -> Glyph {
        *self.font.glyph(code)
    }

    // ------------------------------------------------------------------
    // Windows and origin
    // ------------------------------------------------------------------

    /// `VDU 29,x;y;`: move the graphics origin. All later coordinates are
    /// relative to it.
    pub fn origin(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.origin = (x.f(), y.f());
        self
    }

    /// `VDU 24,l;b;r;t;`: restrict graphics to a rectangle (logical
    /// coordinates relative to the origin, inclusive).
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
    pub fn reset_windows(&mut self) -> &mut Self {
        self.reset_windows_only();
        self.tcur = (self.twin.0, self.twin.1);
        self
    }

    // ------------------------------------------------------------------
    // Clearing
    // ------------------------------------------------------------------

    /// `CLG`: fill the graphics window with the background paint and action.
    pub fn clg(&mut self) -> &mut Self {
        let w = self.gwin;
        for y in w.y0..=w.y1 {
            self.put_span(Span { y, x0: w.x0, x1: w.x1 }, Ink::Bg);
        }
        self
    }

    /// `CLS`: clear the text window to the text background colour and home
    /// the text cursor.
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
    pub fn clear(&mut self, colour: u8) -> &mut Self {
        let c = self.spec.wrap_colour(colour as u32);
        self.pix.fill(c);
        self
    }
}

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
