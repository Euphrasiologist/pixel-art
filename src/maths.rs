//! Mathematical art: graphs, curves, fractals, strange attractors and the
//! classic hidden-line surface plot.
//!
//! Everything here follows one pattern. *Generators* (the free functions
//! such as [`lissajous`] or [`clifford`]) return plain lists of points in
//! their own natural coordinates: a Lissajous figure lives in `[-1, 1]²`,
//! the Barnsley fern in `[-2.2, 2.7] × [0, 10]`. A [`Viewport`] then maps
//! those numbers onto the screen, and ordinary drawing methods such as
//! [`Screen::polyline`], [`Screen::scatter`] or [`Screen::density`] draw
//! them. The plotting methods added to [`Screen`] here use the current
//! graphics foreground colour and `GCOL` action, and are clipped to the
//! graphics window.
//!
//! # The viewport model
//!
//! A [`Viewport`] is a linear map from a rectangle of *data space* (the `x`
//! and `y` ranges, in whatever units your mathematics uses) to a rectangle
//! of *logical screen space* (`rect`, in the screen's logical coordinates
//! measured from the graphics origin: `0..1280` across and `0..1024` up in
//! the BBC modes, y pointing up):
//!
//! ```text
//! sx = left   + (x − x.0) / (x.1 − x.0) · (right − left)
//! sy = bottom + (y − y.0) / (y.1 − y.0) · (top − bottom)
//! ```
//!
//! | Method | What it does |
//! |---|---|
//! | [`Viewport::new`] | data ranges onto the whole 1280×1024 BBC screen |
//! | [`Viewport::fit`] | data ranges onto a screen's logical area, inset by a margin |
//! | [`Viewport::on`] | choose the screen rectangle `(left, bottom, right, top)` |
//! | [`Viewport::equal_aspect`] | widen one range so circles stay round (call after `on`) |
//! | [`Viewport::map`], [`Viewport::map_all`] | data → screen |
//! | [`Viewport::unmap`] | screen → data |
//!
//! ```
//! use pixel_art::maths::{self, Viewport};
//! use pixel_art::Screen;
//!
//! let mut s = Screen::new(1);
//! // A rose lives in [-1, 1]²: show it, undistorted, in the left half of the screen.
//! let vp = Viewport::new((-1.0, 1.0), (-1.0, 1.0)).on(0, 0, 640, 1024).equal_aspect();
//! s.polyline(&vp.map_all(&maths::rose(3.0, 1.0, 600)));
//! assert_eq!(vp.map((0.0, 0.0)), (320.0, 512.0));
//! ```
//!
//! # Graph plotting
//!
//! | Method | Draws |
//! |---|---|
//! | [`Screen::axes`] | x and y axes through the data origin, with tick marks |
//! | [`Screen::grid`] | dotted grid lines at multiples of a spacing |
//! | [`Screen::graph`] | `y = f(x)`, sampled once per pixel column |
//! | [`Screen::graph_parametric`] | `t ↦ (x, y)` |
//! | [`Screen::graph_polar`] | `r = f(θ)` (radians) |
//! | [`Screen::scatter`] | one pixel per data point |
//!
//! The three `graph` methods are clipped to the viewport's rectangle and
//! break the line wherever the function returns `NaN` or ±∞.
//!
//! # Curves
//!
//! Apart from [`phyllotaxis`] (`n` points) and [`hilbert`] (`4^order`
//! points), each returns `samples + 1` points (`samples` at least 2), first
//! to last inclusive, so a closed curve ends exactly where it started.
//! Angles are in radians.
//!
//! | Function | Equation | Fits in |
//! |---|---|---|
//! | [`lissajous`] | `x = sin(a·t + δ)`, `y = sin(b·t)` | `[-1, 1]²` |
//! | [`rose`] | `r = cos(k·θ)`, `k = n/d` | unit disc |
//! | [`hypotrochoid`] | wheel of radius `r` rolling inside a ring of radius `R` | `R − r + d` |
//! | [`epitrochoid`] | wheel of radius `r` rolling outside a ring of radius `R` | `R + r + d` |
//! | [`harmonograph`] | `x = ½e^(−λt)(sin(f₀t + p₀) + sin(f₁t + p₁))`, `y` alike | `[-1, 1]²` |
//! | [`superformula`] | `r = (abs(cos(mθ/4))^n₂ + abs(sin(mθ/4))^n₃)^(−1/n₁)` | varies |
//! | [`spiral`] | `r = u`, `θ = 2π·turns·u`, `u ∈ [0, 1]` | unit disc |
//! | [`phyllotaxis`] | point `i` at `r = √((i + ½)/n)`, `θ = i·137.5°` (`n` points) | unit disc |
//! | [`hilbert`] | Hilbert curve through `4^order` cell centres | `(0, 1)²` |
//!
//! # Attractors and iterated function systems
//!
//! These return clouds of points, best drawn with [`Screen::density`]
//! (which colours each pixel by how often it is hit) or [`Screen::scatter`].
//!
//! | Function | Next point | Fits in |
//! |---|---|---|
//! | [`clifford`] | `(sin(ay) + c·cos(ax), sin(bx) + d·cos(by))` | `±(1+abs(c)) × ±(1+abs(d))` |
//! | [`de_jong`] | `(sin(ay) − cos(bx), sin(cx) − cos(dy))` | `[-2, 2]²` |
//! | [`lorenz`] | ODE `ẋ = σ(y − x)`, `ẏ = x(ρ − z) − y`, `ż = xy − βz` | `±20 × ±27 × [0, 50]` |
//! | [`barnsley_fern`] | one of four affine maps, picked at random | `[-2.2, 2.7] × [0, 10]` |
//! | [`chaos_game`] | jump `ratio` of the way to a random vertex | the vertices' hull |
//!
//! Classic parameters to try: Clifford `(-1.4, 1.6, 1.0, 0.7)`, de Jong
//! `(1.4, -2.3, 2.4, -2.1)`, Lorenz with `dt = 0.01` (3D points, for
//! [`Screen::polyline_3d`]), the chaos game on a triangle with ratio 0.5
//! (the Sierpiński triangle). Each function's docs list more.
//!
//! # Escape-time fractals
//!
//! [`Screen::fractal`] colours every pixel of the graphics window by how
//! quickly the iteration of a [`Fractal`] (Mandelbrot, Julia, Burning Ship,
//! Tricorn) escapes, as described by a [`FractalView`]: which part of the
//! complex plane to show, the iteration limit and how to spread the colour
//! ramp.
//!
//! # Surfaces
//!
//! [`Screen::surface`] draws `height = f(x, z)` as the classic BBC Micro
//! "floating horizon" hidden-line plot, configured by [`Surface`]. For a
//! true 3D mesh of a height field that can be rotated, lit and shaded, see
//! [`Mesh::surface`](crate::three::Mesh::surface).

use crate::draw::Point;
use crate::rng::Rng;
use crate::screen::{Coord, Ink, Screen};
use std::f64::consts::{PI, TAU};

// ----------------------------------------------------------------------
// Viewport
// ----------------------------------------------------------------------

/// A linear map from a rectangle of data coordinates onto a rectangle of
/// the screen.
///
/// *Data space* is whatever units your mathematics uses (radians, metres,
/// the complex plane...). *Screen space* is the screen's logical
/// coordinates, measured from the graphics origin: in the BBC modes
/// `0..1280` across and `0..1024` up, with y pointing up. A point maps as
///
/// ```text
/// sx = rect.0 + (x − x.0) / (x.1 − x.0) · (rect.2 − rect.0)
/// sy = rect.1 + (y − y.0) / (y.1 − y.0) · (rect.3 − rect.1)
/// ```
///
/// so `x.0` lands on the left edge of the rectangle, `x.1` on the right,
/// `y.0` on the bottom and `y.1` on the top. Nothing is clamped: data
/// outside the ranges maps outside the rectangle. A reversed range
/// (`x.0 > x.1`) flips that axis; an empty range (`x.0 == x.1`) divides by
/// zero and gives non-finite results.
///
/// Build one with [`new`](Viewport::new) or [`fit`](Viewport::fit), pick
/// the screen area with [`on`](Viewport::on), then optionally call
/// [`equal_aspect`](Viewport::equal_aspect) so circles stay circular. The
/// fields are public, so you can also write one out in full. A viewport is
/// just numbers: it holds no reference to a [`Screen`].
///
/// # Examples
///
/// ```
/// use pixel_art::maths::Viewport;
///
/// // x from -2 to 2 and y from -1 to 1 across the whole BBC screen.
/// let vp = Viewport::new((-2.0, 2.0), (-1.0, 1.0));
/// assert_eq!(vp.map((0.0, 0.0)), (640.0, 512.0));   // data origin → screen centre
/// assert_eq!(vp.map((-2.0, -1.0)), (0.0, 0.0));     // → bottom-left corner
/// assert_eq!(vp.map((1.0, 0.5)), (960.0, 768.0));
/// assert_eq!(vp.unmap((960.0, 768.0)), (1.0, 0.5)); // and back again
/// ```
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Viewport {
    /// Data range shown across the rectangle, `(left, right)`: `x.0` maps
    /// to the left edge (`rect.0`) and `x.1` to the right edge (`rect.2`).
    ///
    /// Usually `x.0 < x.1`; swap them to mirror the picture left to right
    /// (but then [`Screen::axes`] draws no ticks and [`Screen::grid`] no
    /// lines along that axis).
    pub x: (f64, f64),
    /// Data range shown up the rectangle, `(bottom, top)`: `y.0` maps to
    /// the bottom edge (`rect.1`) and `y.1` to the top edge (`rect.3`).
    ///
    /// Usually `y.0 < y.1`; swap them to turn the picture upside down.
    pub y: (f64, f64),
    /// Screen rectangle `(left, bottom, right, top)` in logical
    /// coordinates, relative to the graphics origin.
    ///
    /// [`Viewport::new`] sets `(0, 0, 1280, 1024)`, the whole BBC screen.
    /// Note the order: right and top, not width and height.
    pub rect: (f64, f64, f64, f64),
}

impl Viewport {
    /// Data ranges `x` and `y` mapped onto the BBC's full 1280×1024 logical
    /// screen.
    ///
    /// The rectangle is always `(0, 0, 1280, 1024)`, whatever the screen:
    /// for a custom [`ModeSpec`](crate::ModeSpec) with a different logical
    /// size use [`fit`](Viewport::fit) or [`on`](Viewport::on). The ranges
    /// are used exactly as given. The BBC screen is 5:4, so equal ranges on
    /// both axes stretch x by 1.25; call
    /// [`equal_aspect`](Viewport::equal_aspect) if a unit should be the same
    /// length on both axes.
    ///
    /// # Arguments
    ///
    /// * `x` — `(left, right)`: the data values at the left and right edges
    ///   of the screen.
    /// * `y` — `(bottom, top)`: the data values at the bottom and top edges.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::Viewport;
    /// let vp = Viewport::new((0.0, 10.0), (0.0, 1.0));
    /// assert_eq!(vp.rect, (0.0, 0.0, 1280.0, 1024.0));
    /// assert_eq!(vp.map((5.0, 0.25)), (640.0, 256.0));
    /// ```
    pub fn new(x: (f64, f64), y: (f64, f64)) -> Viewport {
        Viewport { x, y, rect: (0.0, 0.0, 1280.0, 1024.0) }
    }

    /// Data ranges mapped onto a screen's whole logical area, inset by
    /// `margin` logical units on every side.
    ///
    /// The rectangle becomes `(margin, margin, w − margin, h − margin)`,
    /// where `(w, h)` is the screen's [`logical_size`](Screen::logical_size)
    /// (1280×1024 in the BBC modes). Only the size is read from `screen`.
    ///
    /// # Arguments
    ///
    /// * `screen` — the screen whose logical size to use.
    /// * `x`, `y` — the data ranges, as for [`new`](Viewport::new).
    /// * `margin` — gap between the rectangle and the screen edges, in
    ///   logical units (`64.0` is 16 pixels in MODE 1, 32 in MODE 0).
    ///   Negative values push the rectangle past the edges.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::Viewport, Screen};
    /// let s = Screen::new(1);
    /// let vp = Viewport::fit(&s, (-1.0, 1.0), (-1.0, 1.0), 64.0);
    /// assert_eq!(vp.rect, (64.0, 64.0, 1216.0, 960.0));
    /// assert_eq!(vp.map((-1.0, -1.0)), (64.0, 64.0));
    /// ```
    pub fn fit(screen: &Screen, x: (f64, f64), y: (f64, f64), margin: f64) -> Viewport {
        let (w, h) = screen.logical_size();
        Viewport { x, y, rect: (margin, margin, w as f64 - margin, h as f64 - margin) }
    }

    /// Choose the screen rectangle `(left, bottom, right, top)` that the
    /// data ranges map onto.
    ///
    /// Coordinates are logical, relative to the graphics origin, and may be
    /// any number type. `left > right` (or `bottom > top`) mirrors the
    /// picture. Call this *before* [`equal_aspect`](Viewport::equal_aspect),
    /// which works from the current rectangle.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::Viewport;
    /// // The unit square drawn in a 400×200 box near the top-right corner.
    /// let vp = Viewport::new((0.0, 1.0), (0.0, 1.0)).on(800, 700, 1200, 900);
    /// assert_eq!(vp.rect, (800.0, 700.0, 1200.0, 900.0));
    /// assert_eq!(vp.map((0.5, 0.5)), (1000.0, 800.0));
    /// ```
    pub fn on(mut self, left: impl Coord, bottom: impl Coord, right: impl Coord, top: impl Coord) -> Viewport {
        self.rect = (left.f(), bottom.f(), right.f(), top.f());
        self
    }

    /// Widen one of the data ranges so that a data unit is the same length
    /// on screen along both axes: circles stay circular, squares square.
    ///
    /// The scale becomes `k = min(screen_w / data_w, screen_h / data_h)`
    /// logical units per data unit. The range on the axis that limits `k`
    /// is kept; the other range is widened symmetrically about its centre
    /// until it fills the rectangle. Nothing you asked to see is cut off;
    /// you just see more along one axis. Assumes increasing ranges and a
    /// rectangle of non-zero size.
    ///
    /// Call it *after* [`on`](Viewport::on): changing the rectangle
    /// afterwards breaks the aspect ratio again. Logical units are square
    /// on the exported image in every BBC mode, so equal logical lengths
    /// look equal in the PNG.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::Viewport;
    /// // The 1280×1024 screen is wider than it is tall, so x is widened.
    /// let vp = Viewport::new((-1.0, 1.0), (-1.0, 1.0)).equal_aspect();
    /// assert_eq!(vp.x, (-1.25, 1.25));
    /// assert_eq!(vp.y, (-1.0, 1.0));
    ///
    /// // In a tall, narrow rectangle, y is widened instead.
    /// let vp = Viewport::new((-1.0, 1.0), (-1.0, 1.0)).on(0, 0, 400, 800).equal_aspect();
    /// assert_eq!(vp.x, (-1.0, 1.0));
    /// assert_eq!(vp.y, (-2.0, 2.0));
    /// ```
    pub fn equal_aspect(mut self) -> Viewport {
        let sw = self.rect.2 - self.rect.0;
        let sh = self.rect.3 - self.rect.1;
        let dw = self.x.1 - self.x.0;
        let dh = self.y.1 - self.y.0;
        let k = (sw / dw).min(sh / dh);
        let (nw, nh) = (sw / k, sh / k);
        let (cx, cy) = ((self.x.0 + self.x.1) / 2.0, (self.y.0 + self.y.1) / 2.0);
        self.x = (cx - nw / 2.0, cx + nw / 2.0);
        self.y = (cy - nh / 2.0, cy + nh / 2.0);
        self
    }

    /// Data → screen: the logical screen position of data point `p`.
    ///
    /// `p` is any [`Point`]: an `(x, y)` tuple or `[x, y]` array of any
    /// number type. The result is in logical coordinates relative to the
    /// graphics origin, ready to pass to any drawing method. See
    /// [`Viewport`] for the formula; points outside the data ranges map
    /// outside the rectangle (no clamping).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::Viewport, Screen};
    /// let vp = Viewport::new((-1.0, 1.0), (-1.0, 1.0));
    /// let (x, y) = vp.map((0.5, 0.5));
    /// assert_eq!((x, y), (960.0, 768.0));
    /// assert_eq!(vp.map([2, 0]), (1920.0, 512.0));   // off the right of the screen
    ///
    /// let mut s = Screen::new(1);
    /// s.circle_fill(x, y, 40);                         // a dot at data (0.5, 0.5)
    /// ```
    pub fn map(&self, p: impl Point) -> (f64, f64) {
        let (x, y) = p.xy();
        let u = (x - self.x.0) / (self.x.1 - self.x.0);
        let v = (y - self.y.0) / (self.y.1 - self.y.0);
        (self.rect.0 + u * (self.rect.2 - self.rect.0), self.rect.1 + v * (self.rect.3 - self.rect.1))
    }

    /// Screen → data: the inverse of [`map`](Viewport::map).
    ///
    /// Takes a logical screen position (relative to the graphics origin)
    /// and returns the data point drawn there. Useful for working out the
    /// data value under a pixel: combine it with
    /// [`Screen::from_pixel`], which turns a pixel into logical
    /// coordinates.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::Viewport, Screen};
    /// let vp = Viewport::new((-2.0, 2.0), (-1.0, 1.0));
    /// assert_eq!(vp.unmap((640.0, 512.0)), (0.0, 0.0));
    ///
    /// // Which data x does the left-most pixel column of MODE 1 show?
    /// let s = Screen::new(1);
    /// let (x, _) = vp.unmap(s.from_pixel(0, 0));      // pixel centre is at logical x = 2
    /// assert_eq!(x, -2.0 + 2.0 * 4.0 / 1280.0);
    /// ```
    pub fn unmap(&self, p: impl Point) -> (f64, f64) {
        let (sx, sy) = p.xy();
        let u = (sx - self.rect.0) / (self.rect.2 - self.rect.0);
        let v = (sy - self.rect.1) / (self.rect.3 - self.rect.1);
        (self.x.0 + u * (self.x.1 - self.x.0), self.y.0 + v * (self.y.1 - self.y.0))
    }

    /// Map a whole list of data points to logical screen positions, in
    /// order.
    ///
    /// The usual way to draw a generated curve or point cloud: pass the
    /// result to [`Screen::polyline`], [`Screen::density`],
    /// [`Screen::polygon_fill`] and so on.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::{self, Viewport}, Screen};
    /// let vp = Viewport::new((-1.0, 1.0), (-1.0, 1.0)).equal_aspect();
    /// let pts = vp.map_all(&maths::lissajous(3.0, 2.0, 0.5, 600));
    /// assert_eq!(pts.len(), 601);
    ///
    /// let mut s = Screen::new(1);
    /// s.polyline(&pts);
    /// ```
    pub fn map_all<P: Point>(&self, pts: &[P]) -> Vec<(f64, f64)> {
        pts.iter().map(|p| self.map(*p)).collect()
    }
}

impl Screen {
    /// Run `f` with the graphics window temporarily narrowed to the overlap
    /// of the current graphics window and a viewport's screen rectangle,
    /// then restore the original window. (If the rectangle is entirely off
    /// screen the window is left as it was.)
    fn within(&mut self, vp: &Viewport, f: impl FnOnce(&mut Screen)) {
        let saved = self.gwin;
        let (l, b, r, t) = vp.rect;
        self.graphics_window(l, b, r, t);
        if let Some(w) = self.gwin.intersect(&saved) {
            self.gwin = w;
        }
        f(self);
        self.gwin = saved;
    }

    /// Draw x and y axes, with optional tick marks, in the graphics
    /// foreground colour.
    ///
    /// The x axis is drawn at data `y = 0` and the y axis at data `x = 0`.
    /// If 0 is outside a range, that axis sits on the nearest end of the
    /// range instead, so the axes always lie inside the viewport. Each axis
    /// spans its whole data range: from `(x.0, 0)` to `(x.1, 0)` and from
    /// `(0, y.0)` to `(0, y.1)`.
    ///
    /// Ticks go at every whole multiple of the spacing inside the range
    /// (`… −2·tick_x, −tick_x, 0, tick_x, 2·tick_x …`), so they line up with
    /// 0 rather than with the ends of the range. Each tick is a short line
    /// across the axis, reaching `2 · max(x_units, y_units)` logical units
    /// either side (2 pixels in MODE 1; see [`Screen::units`]). There are
    /// no labels: add them with [`Screen::text`].
    ///
    /// Lines are drawn with [`Screen::line`]: graphics foreground colour
    /// and `GCOL` action, clipped to the graphics window (but *not* to the
    /// viewport's rectangle), leaving the graphics cursor at the last point.
    ///
    /// # Arguments
    ///
    /// * `vp` — the data ranges and the screen rectangle.
    /// * `tick_x` — spacing of the ticks along the x axis, in data units.
    ///   `0.0` (or anything ≤ 0) for none.
    /// * `tick_y` — spacing of the ticks along the y axis, in data units.
    ///   `0.0` for none.
    ///
    /// Ticks are only drawn for increasing ranges (`x.0 < x.1`, `y.0 < y.1`).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::Viewport, Screen};
    /// let mut s = Screen::new(1);
    /// let vp = Viewport::new((-1.0, 1.0), (-1.0, 1.0));
    /// s.gcol(0, 2).axes(&vp, 0.25, 0.25);       // ticks every quarter unit
    /// // The axes cross at the data origin: the centre of the screen.
    /// assert_eq!(s.pixel_at(640, 512), Some(2));
    /// ```
    pub fn axes(&mut self, vp: &Viewport, tick_x: f64, tick_y: f64) -> &mut Self {
        let ox = 0.0f64.clamp(vp.x.0.min(vp.x.1), vp.x.0.max(vp.x.1));
        let oy = 0.0f64.clamp(vp.y.0.min(vp.y.1), vp.y.0.max(vp.y.1));
        let (sx0, sy) = vp.map((vp.x.0, oy));
        let (sx1, _) = vp.map((vp.x.1, oy));
        let (sx, sy0) = vp.map((ox, vp.y.0));
        let (_, sy1) = vp.map((ox, vp.y.1));
        let (xu, yu) = self.units();
        let tl = 2.0 * xu.max(yu);
        self.line(sx0, sy, sx1, sy).line(sx, sy0, sx, sy1);
        if tick_x > 0.0 {
            let mut v = (vp.x.0 / tick_x).ceil() * tick_x;
            while v <= vp.x.1 + 1e-9 {
                let (px, py) = vp.map((v, oy));
                self.line(px, py - tl, px, py + tl);
                v += tick_x;
            }
        }
        if tick_y > 0.0 {
            let mut v = (vp.y.0 / tick_y).ceil() * tick_y;
            while v <= vp.y.1 + 1e-9 {
                let (px, py) = vp.map((ox, v));
                self.line(px - tl, py, px + tl, py);
                v += tick_y;
            }
        }
        self
    }

    /// Draw dotted grid lines every `step_x` / `step_y` data units across
    /// the whole viewport.
    ///
    /// Vertical lines go at every whole multiple of `step_x` inside the x
    /// range, each running from `y.0` to `y.1`; horizontal lines at every
    /// multiple of `step_y` inside the y range, from `x.0` to `x.1`. The
    /// spacing works exactly like the ticks of [`axes`](Screen::axes), so
    /// `grid(&vp, 1.0, 0.5)` lines up with `axes(&vp, 1.0, 0.5)`. Draw the
    /// grid first and the axes and graphs on top.
    ///
    /// Lines are drawn with [`Screen::dotted_line`] (`PLOT 21`), so they
    /// use the dot pattern from [`Screen::set_dot_pattern`] (default
    /// `0b10101010`, every other pixel) and the graphics foreground colour
    /// and action. They are clipped to the graphics window, not to the
    /// viewport's rectangle. Lines are only drawn for increasing ranges.
    ///
    /// # Arguments
    ///
    /// * `vp` — the data ranges and the screen rectangle.
    /// * `step_x` — spacing of the vertical lines in data units; ≤ 0 for none.
    /// * `step_y` — spacing of the horizontal lines in data units; ≤ 0 for
    ///   none.
    ///
    /// # Examples
    ///
    /// Graph paper, as in `examples/maths.rs`:
    ///
    /// ```
    /// use pixel_art::{maths::Viewport, Screen};
    /// let mut s = Screen::new(0);
    /// let vp = Viewport::fit(&s, (-7.0, 7.0), (-1.6, 1.6), 64.0);
    /// s.set_dot_pattern(0b1000_1000).grid(&vp, 1.0, 0.5);   // sparse dots
    /// s.axes(&vp, 1.0, 0.5);
    /// s.graph(&vp, |x| x.sin());
    /// ```
    pub fn grid(&mut self, vp: &Viewport, step_x: f64, step_y: f64) -> &mut Self {
        if step_x > 0.0 {
            let mut v = (vp.x.0 / step_x).ceil() * step_x;
            while v <= vp.x.1 + 1e-9 {
                let (a, b) = (vp.map((v, vp.y.0)), vp.map((v, vp.y.1)));
                self.dotted_line(a.0, a.1, b.0, b.1);
                v += step_x;
            }
        }
        if step_y > 0.0 {
            let mut v = (vp.y.0 / step_y).ceil() * step_y;
            while v <= vp.y.1 + 1e-9 {
                let (a, b) = (vp.map((vp.x.0, v)), vp.map((vp.x.1, v)));
                self.dotted_line(a.0, a.1, b.0, b.1);
                v += step_y;
            }
        }
        self
    }

    /// Graph `y = f(x)` across the viewport, sampling once per pixel
    /// column.
    ///
    /// `f` is evaluated at `cols + 1` evenly spaced x values from `x.0` to
    /// `x.1` inclusive, where `cols` is the width of the viewport's
    /// rectangle in pixels (at least 2), and the samples are joined with
    /// straight lines.
    ///
    /// Wherever `f` returns a non-finite value (`NaN` or ±∞) the line is
    /// broken, so `|x| x.sqrt()` simply starts at `x = 0`. A pole where the
    /// samples either side are finite (such as `tan x` at `π/2`) is joined
    /// by a near-vertical line: return `f64::NAN` close to it to break the
    /// line deliberately, as below.
    ///
    /// The curve is clipped to the viewport's rectangle (within the current
    /// graphics window); the graphics window is restored afterwards. It is
    /// drawn with [`Screen::polyline`] in the graphics foreground colour and
    /// action; shared corners are plotted once, so EOR plotting (`GCOL 3`)
    /// works.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::Viewport, Screen};
    /// use std::f64::consts::PI;
    ///
    /// let mut s = Screen::new(1);                  // 320×256 pixels
    /// let vp = Viewport::new((-1.0, 1.0), (-0.5, 1.5));
    /// s.graph(&vp, |x| x.sqrt());                  // NaN for x < 0: nothing drawn there
    /// let lit: Vec<usize> = (0..s.pixels().len()).filter(|&i| s.pixels()[i] != 0).collect();
    /// assert!(!lit.is_empty());
    /// assert!(lit.iter().all(|&i| i % 320 >= 159)); // only in the right half
    ///
    /// // Break the line at the poles of tan x by returning NaN near them.
    /// let vp = Viewport::new((-PI, PI), (-4.0, 4.0));
    /// s.graph(&vp, |x| if x.cos().abs() < 0.05 { f64::NAN } else { x.tan() });
    /// ```
    pub fn graph(&mut self, vp: &Viewport, f: impl Fn(f64) -> f64) -> &mut Self {
        let (xu, _) = self.units();
        let cols = ((vp.rect.2 - vp.rect.0).abs() / xu).ceil().max(2.0) as usize;
        let pts: Vec<Option<(f64, f64)>> = (0..=cols)
            .map(|i| {
                let x = vp.x.0 + (vp.x.1 - vp.x.0) * i as f64 / cols as f64;
                let y = f(x);
                y.is_finite().then(|| vp.map((x, y)))
            })
            .collect();
        self.within(vp, |s| s.broken_polyline(&pts));
        self
    }

    /// Graph a parametric curve `t ↦ (x, y)` for `t` from `t0` to `t1`.
    ///
    /// `f` is evaluated at the `steps + 1` values
    /// `t = t0 + (t1 − t0)·i/steps` for `i = 0..=steps` (`steps` is at least
    /// 1), and the points are joined with straight lines. The line breaks
    /// wherever `x` or `y` is not finite. Like [`graph`](Screen::graph) it
    /// is clipped to the viewport's rectangle and drawn in the graphics
    /// foreground colour and action.
    ///
    /// # Arguments
    ///
    /// * `vp` — maps the curve's data coordinates onto the screen.
    /// * `t0`, `t1` — the parameter interval (any units; `t1 < t0` simply
    ///   runs backwards).
    /// * `steps` — number of straight segments. Use enough that each is
    ///   only a few pixels long: a few hundred for a circle, thousands for
    ///   intricate curves.
    /// * `f` — the curve: the data point `(x, y)` at parameter `t`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::Viewport, Screen};
    /// use std::f64::consts::TAU;
    ///
    /// let mut s = Screen::new(1);
    /// let vp = Viewport::new((-1.2, 1.2), (-1.2, 1.2)).equal_aspect();
    /// s.graph_parametric(&vp, 0.0, TAU, 200, |t| (t.cos(), t.sin()));   // unit circle
    /// let (x, y) = vp.map((1.0, 0.0));            // the point at t = 0
    /// assert_eq!(s.pixel_at(x, y), Some(3));
    /// ```
    pub fn graph_parametric(
        &mut self,
        vp: &Viewport,
        t0: f64,
        t1: f64,
        steps: usize,
        f: impl Fn(f64) -> (f64, f64),
    ) -> &mut Self {
        let steps = steps.max(1);
        let pts: Vec<Option<(f64, f64)>> = (0..=steps)
            .map(|i| {
                let (x, y) = f(t0 + (t1 - t0) * i as f64 / steps as f64);
                (x.is_finite() && y.is_finite()).then(|| vp.map((x, y)))
            })
            .collect();
        self.within(vp, |s| s.broken_polyline(&pts));
        self
    }

    /// Graph a polar curve `r = f(θ)` for `θ` from `th0` to `th1`
    /// (radians).
    ///
    /// Each sample is converted with `x = r·cos θ`, `y = r·sin θ`: θ = 0
    /// points along +x, angles increase anticlockwise, and a negative `r`
    /// plots on the opposite side of the origin. Otherwise it is
    /// [`graph_parametric`](Screen::graph_parametric): `steps + 1` samples,
    /// the line broken where `r` is not finite, clipped to the viewport.
    ///
    /// # Arguments
    ///
    /// * `vp` — maps data coordinates onto the screen (the pole is data
    ///   `(0, 0)`).
    /// * `th0`, `th1` — the angle interval in **radians**: `0.0` to `TAU`
    ///   for one turn. Curves such as `r = cos(5θ/7)` need several turns.
    /// * `steps` — number of segments; 500–2000 is typical.
    /// * `r` — the radius as a function of the angle.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::Viewport, Screen};
    /// use std::f64::consts::TAU;
    ///
    /// let mut s = Screen::new(1);
    /// let vp = Viewport::new((-1.0, 2.5), (-1.5, 1.5)).equal_aspect();
    /// s.graph_polar(&vp, 0.0, TAU, 1000, |t| 1.0 + t.cos());   // a cardioid
    /// let (x, y) = vp.map((2.0, 0.0));                        // r = 2 at θ = 0
    /// assert_eq!(s.pixel_at(x, y), Some(3));
    /// ```
    pub fn graph_polar(
        &mut self,
        vp: &Viewport,
        th0: f64,
        th1: f64,
        steps: usize,
        r: impl Fn(f64) -> f64,
    ) -> &mut Self {
        self.graph_parametric(vp, th0, th1, steps, |t| {
            let rr = r(t);
            (rr * t.cos(), rr * t.sin())
        })
    }

    /// Plot data points as single pixels in the graphics foreground colour.
    ///
    /// Each point is mapped through `vp` and plotted with [`Screen::point`]
    /// (`PLOT 69`): one pixel, with the current `GCOL` action, clipped to
    /// the graphics window but *not* to the viewport's rectangle. The
    /// graphics cursor is left at the last point. For big clouds where you
    /// want to see how often each pixel is hit, use [`Screen::density`] on
    /// [`Viewport::map_all`] instead; to draw bigger dots, map the points
    /// and call [`Screen::circle_fill`] for each.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::Viewport, Screen};
    /// let mut s = Screen::new(1);
    /// let vp = Viewport::new((-1.0, 1.0), (-1.0, 1.0));
    /// s.scatter(&vp, &[(0.0, 0.0), (0.5, 0.5), (-0.5, -0.5)]);
    /// assert_eq!(s.pixels().iter().filter(|&&c| c != 0).count(), 3);
    /// assert_eq!(s.pixel_at(640, 512), Some(3));
    /// ```
    pub fn scatter<P: Point>(&mut self, vp: &Viewport, pts: &[P]) -> &mut Self {
        for p in pts {
            let (x, y) = vp.map(*p);
            self.point(x, y);
        }
        self
    }

    /// Draw a curve with gaps: each run of consecutive `Some` points is
    /// drawn as its own [`polyline`](Screen::polyline), and every `None`
    /// (a sample where the function was not finite) ends the current run.
    /// A run of a single point is plotted as one pixel. Points are logical
    /// screen coordinates.
    fn broken_polyline(&mut self, pts: &[Option<(f64, f64)>]) {
        let mut run: Vec<(f64, f64)> = Vec::new();
        for p in pts {
            match p {
                Some(q) => run.push(*q),
                None => {
                    if !run.is_empty() {
                        self.polyline(&run);
                        run.clear();
                    }
                }
            }
        }
        if !run.is_empty() {
            self.polyline(&run);
        }
    }
}

// ----------------------------------------------------------------------
// Curves
// ----------------------------------------------------------------------

/// `n + 1` points (`n` at least 2) of `f(t)` for `t` evenly spaced from
/// `t0` to `t1` inclusive.
fn sample(n: usize, t0: f64, t1: f64, f: impl Fn(f64) -> (f64, f64)) -> Vec<(f64, f64)> {
    let n = n.max(2);
    (0..=n).map(|i| f(t0 + (t1 - t0) * i as f64 / n as f64)).collect()
}

/// A Lissajous figure: `x = sin(a·t + δ)`, `y = sin(b·t)`.
///
/// The curve traced by a point vibrating at frequency `a` horizontally and
/// `b` vertically, as on an oscilloscope. For whole-number `a` and `b` with
/// no common factor (and a generic δ) it touches the left and right edges
/// `a` times each and the top and bottom edges `b` times each.
///
/// **Parameter interval.** If `a` and `b` are both whole numbers (within
/// 1e-9) and non-zero, `t` runs over `[0, 2π]`: exactly one period, so the
/// curve closes and the last point equals the first. Otherwise `t` runs
/// over `[0, 20π]` (10 turns). That closes simple ratios such as
/// `1.5 : 1` (period 4π, traced 5 times over) but leaves irrational ratios
/// open, drawing an ever-denser drifting figure. To trace one period
/// exactly, scale to whole numbers (`3 : 2` instead of `1.5 : 1`); this
/// matters with EOR plotting, where a section traced an even number of
/// times disappears.
///
/// Returns `n + 1` points (`n` at least 2), all within `[-1, 1]²`.
///
/// # Arguments
///
/// * `a` — horizontal frequency (cycles per period).
/// * `b` — vertical frequency.
/// * `delta` — phase δ of the horizontal motion, in **radians**. With
///   `a = b`, `0` gives the diagonal line `y = x`, `π/2` a circle and
///   anything between an ellipse. Varying δ slowly makes the figure seem to
///   turn in 3D.
/// * `n` — number of segments; about `100 · max(a, b)` or more is smooth.
///
/// # Examples
///
/// ```
/// use pixel_art::{maths::{self, Viewport}, Screen};
/// use std::f64::consts::FRAC_PI_2;
///
/// let pts = maths::lissajous(3.0, 2.0, FRAC_PI_2, 600);
/// assert_eq!(pts.len(), 601);
/// assert!(pts.iter().all(|&(x, y)| x.abs() <= 1.0 && y.abs() <= 1.0));
///
/// // a = b with δ = π/2 is a circle.
/// let circle = maths::lissajous(1.0, 1.0, FRAC_PI_2, 100);
/// assert!(circle.iter().all(|&(x, y)| (x.hypot(y) - 1.0).abs() < 1e-12));
///
/// let mut s = Screen::new(1);
/// let vp = Viewport::new((-1.1, 1.1), (-1.1, 1.1)).equal_aspect();
/// s.polyline(&vp.map_all(&pts));
/// ```
pub fn lissajous(a: f64, b: f64, delta: f64, n: usize) -> Vec<(f64, f64)> {
    sample(n, 0.0, TAU * lcm_turns(a, b), |t| ((a * t + delta).sin(), (b * t).sin()))
}

/// A rose (rhodonea) curve `r = cos(k·θ)` with `k = n / d`, as points
/// `(r·cos θ, r·sin θ)`.
///
/// For a whole-number `k` the rose has `k` petals if `k` is odd and `2k` if
/// `k` is even. A fractional `k` gives overlapping petals that take
/// several turns to close.
///
/// **How many turns are drawn.** If `n` and `d` are both whole numbers and
/// `d ≠ 0`, the fraction is reduced to lowest terms `n'/d'` and θ runs over
/// `[0, π·d']` when `n'` and `d'` are both odd, or `[0, 2π·d']` otherwise:
/// exactly one period, so the curve closes on its first point. If either
/// is not a whole number θ runs over `[0, 24π]` (12 turns), which may not
/// close. `d = 0` gives `NaN` points.
///
/// Returns `samples + 1` points (`samples` at least 2), starting at
/// `(1, 0)`. The curve lies in the unit disc, within `[-1, 1]²`.
///
/// # Arguments
///
/// * `n`, `d` — numerator and denominator of `k`. `rose(3.0, 1.0, …)` has
///   3 petals, `rose(4.0, 1.0, …)` 8; `rose(5.0, 7.0, …)` is a lacy figure
///   drawn over 3.5 turns.
/// * `samples` — number of segments. Scale it with the number of turns
///   and petals: about 500 per turn is smooth.
///
/// # Examples
///
/// ```
/// use pixel_art::maths;
/// let pts = maths::rose(4.0, 1.0, 400);              // 8 petals, θ ∈ [0, 2π]
/// assert_eq!(pts.len(), 401);
/// assert_eq!(pts[0], (1.0, 0.0));
/// let last = pts[400];
/// assert!((last.0 - 1.0).abs() < 1e-9 && last.1.abs() < 1e-9);   // closed
/// assert!(pts.iter().all(|&(x, y)| x.hypot(y) <= 1.0 + 1e-12));
/// ```
pub fn rose(n: f64, d: f64, samples: usize) -> Vec<(f64, f64)> {
    let k = n / d;
    // r = cos(kθ) with k = n/d in lowest terms closes after πd if n and d
    // are both odd, otherwise after 2πd.
    let turns = if is_int(n) && is_int(d) && d != 0.0 {
        let g = gcd(n.round().abs() as u64, d.round().abs() as u64).max(1);
        let (nn, dd) = (n.round().abs() as u64 / g, d.round().abs() as u64 / g);
        if nn % 2 == 1 && dd % 2 == 1 {
            dd as f64 / 2.0
        } else {
            dd as f64
        }
    } else {
        12.0
    };
    sample(samples, 0.0, TAU * turns, |t| {
        let r = (k * t).cos();
        (r * t.cos(), r * t.sin())
    })
}

/// A hypotrochoid: the Spirograph curve of a wheel rolling *inside* a
/// ring.
///
/// A wheel of radius `r` rolls round the inside of a fixed ring of radius
/// `R` (`big_r`), with the pen at distance `d` from the wheel's centre:
///
/// ```text
/// x = (R − r)·cos t + d·cos(((R − r)/r)·t)
/// y = (R − r)·sin t − d·sin(((R − r)/r)·t)
/// ```
///
/// **How many turns are drawn.** If `R` and `r` are whole numbers and
/// `abs(r) ≥ 1`, `t` runs over `[0, 2π·r/gcd(R, r)]`: exactly the number of
/// trips round the ring the wheel needs to get back to its start, so the
/// curve closes and the last point equals the first. Otherwise `t` runs
/// over `[0, 40π]` (20 turns).
///
/// The curve is centred on the origin, starts at `(R − r + d, 0)` and fits
/// in a disc of radius `abs(R − r) + abs(d)`: divide by that to bring it
/// into `[-1, 1]²`. For whole numbers it has `R / gcd(R, r)` lobes.
/// Returns `samples + 1` points (`samples` at least 2).
///
/// Special cases: `d = r` gives a hypocycloid with sharp cusps (`R = 3r` the
/// deltoid, `R = 4r` the astroid); `R = 2r` an ellipse; `d = 0` a circle of
/// radius `R − r`. `r = 0` is meaningless (division by zero).
///
/// # Arguments
///
/// * `big_r` — radius `R` of the fixed ring.
/// * `r` — radius of the rolling wheel. Whole numbers close the curve.
/// * `d` — distance of the pen from the wheel's centre: less than `r`
///   gives smooth lobes, equal to `r` sharp cusps, more than `r` loops.
/// * `samples` — number of segments: about 300 per turn of `t`.
///
/// # Examples
///
/// ```
/// use pixel_art::{maths::{self, Viewport}, Screen};
/// let pts = maths::hypotrochoid(5.0, 3.0, 5.0, 900);   // t ∈ [0, 6π], 5 lobes
/// assert_eq!(pts.len(), 901);
/// assert_eq!(pts[0], (7.0, 0.0));                      // R − r + d
/// let radius = 2.0 + 5.0;                              // abs(R − r) + abs(d)
/// assert!(pts.iter().all(|&(x, y)| x.hypot(y) <= radius + 1e-9));
///
/// let mut s = Screen::new(1);
/// let vp = Viewport::new((-radius, radius), (-radius, radius)).equal_aspect();
/// s.polyline(&vp.map_all(&pts));
/// ```
pub fn hypotrochoid(big_r: f64, r: f64, d: f64, samples: usize) -> Vec<(f64, f64)> {
    let turns = spiro_turns(big_r, r);
    sample(samples, 0.0, TAU * turns, |t| {
        let k = (big_r - r) / r;
        ((big_r - r) * t.cos() + d * (k * t).cos(), (big_r - r) * t.sin() - d * (k * t).sin())
    })
}

/// An epitrochoid: the Spirograph curve of a wheel rolling round the
/// *outside* of a ring.
///
/// A wheel of radius `r` rolls round the outside of a fixed ring of radius
/// `R` (`big_r`), with the pen at distance `d` from the wheel's centre:
///
/// ```text
/// x = (R + r)·cos t − d·cos(((R + r)/r)·t)
/// y = (R + r)·sin t − d·sin(((R + r)/r)·t)
/// ```
///
/// **How many turns are drawn.** As for [`hypotrochoid`]: if `R` and `r`
/// are whole numbers and `abs(r) ≥ 1`, `t` runs over `[0, 2π·r/gcd(R, r)]`
/// and the curve closes; otherwise over `[0, 40π]` (20 turns).
///
/// The curve is centred on the origin, starts at `(R + r − d, 0)` and fits
/// in a disc of radius `abs(R + r) + abs(d)`. For whole numbers it has
/// `R / gcd(R, r)` lobes. Returns `samples + 1` points (`samples` at least
/// 2).
///
/// Special cases: `d = r` gives an epicycloid with `R / gcd(R, r)` cusps
/// (`R = r` the cardioid, `R = 2r` the nephroid); `d = 0` a circle of
/// radius `R + r`. `r = 0` is meaningless (division by zero).
///
/// # Arguments
///
/// * `big_r` — radius `R` of the fixed ring.
/// * `r` — radius of the rolling wheel. Whole numbers close the curve.
/// * `d` — distance of the pen from the wheel's centre: less than `r`
///   gives smooth lobes, equal to `r` sharp cusps, more than `r` loops.
/// * `samples` — number of segments: about 300 per turn of `t`.
///
/// # Examples
///
/// ```
/// use pixel_art::maths;
/// let cardioid = maths::epitrochoid(1.0, 1.0, 1.0, 400);   // t ∈ [0, 2π]
/// assert_eq!(cardioid.len(), 401);
/// assert_eq!(cardioid[0], (1.0, 0.0));                     // R + r − d: the cusp
/// assert!(cardioid.iter().all(|&(x, y)| x.hypot(y) <= 3.0 + 1e-9));
/// ```
pub fn epitrochoid(big_r: f64, r: f64, d: f64, samples: usize) -> Vec<(f64, f64)> {
    let turns = spiro_turns(big_r, r);
    sample(samples, 0.0, TAU * turns, |t| {
        let k = (big_r + r) / r;
        ((big_r + r) * t.cos() - d * (k * t).cos(), (big_r + r) * t.sin() - d * (k * t).sin())
    })
}

/// A harmonograph: the decaying figure drawn by a pen driven by damped
/// pendulums, two moving it in x and two in y.
///
/// ```text
/// x = ½·e^(−damping·t)·(sin(f₀·t + p₀) + sin(f₁·t + p₁))
/// y = ½·e^(−damping·t)·(sin(f₂·t + p₂) + sin(f₃·t + p₃))
/// ```
///
/// with `f = freq` and `p = phase`, sampled at `samples + 1` evenly spaced
/// times over `t ∈ [0, t_max]` (`samples` at least 2). The figure starts at
/// full size and spirals in towards the origin as the swing dies away. It
/// always fits in `[-1, 1]²`.
///
/// # Arguments
///
/// * `freq` — angular frequencies `[x1, x2, y1, y2]`, in radians per unit
///   of `t`. Small whole-number ratios, slightly detuned, give the classic
///   look: `[2.0, 2.0, 3.01, 3.01]`, `[3.0, 3.0, 2.0, 2.005]`.
/// * `phase` — phase offsets `[x1, x2, y1, y2]` in **radians**. About
///   `π/2` (≈ 1.57) between x and y gives rounded figures, 0 gives flat
///   ones.
/// * `damping` — decay rate per unit of `t`; around 0.002–0.02. By the end
///   the swing has shrunk to `e^(−damping·t_max)` of its starting size.
/// * `t_max` — how long to run. `3.0 / damping` lets it die down to 5%.
/// * `samples` — number of segments; roughly `15 · max(freq) · t_max`
///   keeps the curve smooth.
///
/// # Examples
///
/// ```
/// use pixel_art::maths;
/// let pts = maths::harmonograph(
///     [2.0, 2.0, 3.01, 3.01], // frequencies: x1, x2, y1, y2
///     [0.0, 0.0, 1.57, 1.57], // phases
///     0.012,                  // damping
///     120.0,                  // t_max: ends at e^(-1.44) ≈ 24% of full size
///     6000,
/// );
/// assert_eq!(pts.len(), 6001);
/// assert!(pts.iter().all(|&(x, y)| x.abs() <= 1.0 && y.abs() <= 1.0));
/// ```
pub fn harmonograph(freq: [f64; 4], phase: [f64; 4], damping: f64, t_max: f64, samples: usize) -> Vec<(f64, f64)> {
    sample(samples, 0.0, t_max, |t| {
        let e = (-damping * t).exp();
        (
            0.5 * e * ((freq[0] * t + phase[0]).sin() + (freq[1] * t + phase[1]).sin()),
            0.5 * e * ((freq[2] * t + phase[2]).sin() + (freq[3] * t + phase[3]).sin()),
        )
    })
}

/// Gielis' superformula: one polar equation for polygons, stars, flowers
/// and starfish.
///
/// ```text
/// r(θ) = (abs(cos(m·θ/4))^n2 + abs(sin(m·θ/4))^n3)^(−1/n1)
/// ```
///
/// (the general form with `a = b = 1`), as points `(r·cos θ, r·sin θ)` at
/// `samples + 1` angles over one turn, `θ ∈ [0, 2π]` (`samples` at least
/// 2). Where `r` comes out non-finite the point is put at the origin.
///
/// The size is **not** normalised: `r` is 1 at θ = 0 but can be much larger
/// elsewhere (`superformula(6.0, 1.0, 7.0, 8.0, …)` reaches about 6.7).
/// Measure it with [`bounds`](crate::geom::bounds) and fit it with a
/// [`Viewport`], as below.
///
/// With `m = 4` and `n1 = n2 = n3 = p` the curve is the superellipse
/// `abs(x)^p + abs(y)^p = 1`: `p = 2` a circle, `p = 1` a diamond, large `p`
/// a rounded square, `p = 0.5` a four-pointed star with concave sides.
///
/// # Arguments
///
/// * `m` — rotational symmetry: the number of lobes or corners. Whole
///   numbers close the curve after one turn; other values leave a gap.
/// * `n1` — overall "inflation": small values pinch the shape into a
///   spiky star, large values round it towards a circle. Must not be 0.
/// * `n2`, `n3` — the shapes of the two halves of each lobe; equal values
///   give symmetric lobes.
/// * `samples` — number of segments: a few hundred, more for spiky shapes.
///
/// # Examples
///
/// ```
/// use pixel_art::{geom, maths::{self, Viewport}, Screen};
///
/// // m = 4 with every exponent 2 is the unit circle.
/// let circle = maths::superformula(4.0, 2.0, 2.0, 2.0, 200);
/// assert!(circle.iter().all(|&(x, y)| (x.hypot(y) - 1.0).abs() < 1e-9));
///
/// // Other shapes: measure them, then fit them to the screen.
/// let flower = maths::superformula(6.0, 1.0, 7.0, 8.0, 1500);
/// let (x0, y0, x1, y1) = geom::bounds(&flower).unwrap();
/// let vp = Viewport::new((x0, x1), (y0, y1)).on(100, 100, 1180, 924).equal_aspect();
/// let mut s = Screen::new(1);
/// s.polyline(&vp.map_all(&flower));
/// ```
pub fn superformula(m: f64, n1: f64, n2: f64, n3: f64, samples: usize) -> Vec<(f64, f64)> {
    sample(samples, 0.0, TAU, |t| {
        let a = ((m * t / 4.0).cos()).abs().powf(n2);
        let b = ((m * t / 4.0).sin()).abs().powf(n3);
        let r = (a + b).powf(-1.0 / n1);
        let r = if r.is_finite() { r } else { 0.0 };
        (r * t.cos(), r * t.sin())
    })
}

/// An Archimedean spiral of `turns` turns, growing from radius 0 to 1.
///
/// The points are `(u·cos(2π·turns·u), u·sin(2π·turns·u))` for
/// `samples + 1` evenly spaced `u ∈ [0, 1]` (`samples` at least 2). The
/// radius grows in proportion to the angle, so successive turns are evenly
/// spaced, `1 / turns` apart. The spiral starts at the origin, winds
/// anticlockwise (clockwise for negative `turns`) and ends at radius 1 at
/// angle `2π·turns`: at `(1, 0)` for a whole number of turns. It fits in the
/// unit disc.
///
/// `samples` should grow with `turns`: about 100 per turn is smooth.
///
/// # Examples
///
/// ```
/// use pixel_art::maths;
/// let pts = maths::spiral(3.0, 300);
/// assert_eq!(pts.len(), 301);
/// assert_eq!(pts[0], (0.0, 0.0));
/// assert!((pts[300].0 - 1.0).abs() < 1e-12 && pts[300].1.abs() < 1e-12);
/// assert!(pts.iter().all(|&(x, y)| x.hypot(y) <= 1.0 + 1e-12));
/// ```
pub fn spiral(turns: f64, samples: usize) -> Vec<(f64, f64)> {
    sample(samples, 0.0, 1.0, |u| {
        let a = u * turns * TAU;
        (u * a.cos(), u * a.sin())
    })
}

/// Sunflower-seed (phyllotaxis) points: `n` points spiralling out at the
/// golden angle, evenly filling the unit disc.
///
/// Point `i` (for `i = 0..n`) is at angle `i·γ` and radius `√((i + ½)/n)`,
/// where `γ = π(3 − √5) ≈ 2.39996` radians ≈ 137.508° is the golden angle
/// (Vogel's model). The square-root radius gives every point the same area,
/// so the disc fills evenly; the golden angle makes the familiar
/// interlocking spirals, whose counts are consecutive Fibonacci numbers.
///
/// Returns exactly `n` points (none for `n = 0`), in order from the centre
/// outwards, all inside the unit disc (the outermost at radius
/// `√(1 − ½/n)`). Draw a small disc at each, or plot them with
/// [`Screen::scatter`].
///
/// # Examples
///
/// ```
/// use pixel_art::{maths::{self, Viewport}, Screen};
/// let pts = maths::phyllotaxis(500);
/// assert_eq!(pts.len(), 500);
/// assert!(pts.iter().all(|&(x, y)| x.hypot(y) < 1.0));
///
/// let mut s = Screen::new(1);
/// let vp = Viewport::new((-1.1, 1.1), (-1.1, 1.1)).equal_aspect();
/// for &(x, y) in &pts {
///     let (sx, sy) = vp.map((x, y));
///     s.circle_fill(sx, sy, 8);
/// }
/// ```
pub fn phyllotaxis(n: usize) -> Vec<(f64, f64)> {
    let golden = PI * (3.0 - 5f64.sqrt());
    (0..n)
        .map(|i| {
            let r = ((i as f64 + 0.5) / n as f64).sqrt();
            let a = i as f64 * golden;
            (r * a.cos(), r * a.sin())
        })
        .collect()
}

/// The Hilbert curve of the given order: a path through every cell of a
/// `2^order × 2^order` grid, filling the unit square.
///
/// Returns `4^order` points: the cell centres
/// `((i + ½)/2^order, (j + ½)/2^order)` in curve order, so consecutive
/// points are neighbouring cells exactly `1 / 2^order` apart. The curve
/// starts in the bottom-left cell and ends in the bottom-right one, and
/// lies inside `(0, 1)²`. `order` is capped at 12 (16,777,216 points);
/// order 0 gives the single point `(0.5, 0.5)`. Join the points with
/// [`Screen::polyline`].
///
/// For the same curve as turtle commands see
/// [`LSystem::hilbert`](crate::turtle::LSystem::hilbert).
///
/// # Examples
///
/// ```
/// use pixel_art::{maths::{self, Viewport}, Screen};
/// let pts = maths::hilbert(2);
/// assert_eq!(pts.len(), 16);
/// assert_eq!(pts[0], (0.125, 0.125));     // bottom-left cell
/// assert_eq!(pts[15], (0.875, 0.125));    // bottom-right cell
///
/// let mut s = Screen::new(1);
/// let vp = Viewport::new((0.0, 1.0), (0.0, 1.0)).on(200, 100, 1080, 924).equal_aspect();
/// s.polyline(&vp.map_all(&maths::hilbert(5)));
/// ```
pub fn hilbert(order: u32) -> Vec<(f64, f64)> {
    let n = 1u32 << order.min(12);
    let count = n * n;
    (0..count)
        .map(|d| {
            let (mut x, mut y) = (0u32, 0u32);
            let mut t = d;
            let mut s = 1;
            while s < n {
                let rx = 1 & (t / 2);
                let ry = 1 & (t ^ rx);
                if ry == 0 {
                    if rx == 1 {
                        x = s - 1 - x;
                        y = s - 1 - y;
                    }
                    std::mem::swap(&mut x, &mut y);
                }
                x += s * rx;
                y += s * ry;
                t /= 4;
                s *= 2;
            }
            ((x as f64 + 0.5) / n as f64, (y as f64 + 0.5) / n as f64)
        })
        .collect()
}

/// Whether `v` is a whole number, to within 1e-9.
fn is_int(v: f64) -> bool {
    (v - v.round()).abs() < 1e-9
}

/// Greatest common divisor (Euclid). `gcd(a, 0) = a`.
fn gcd(a: u64, b: u64) -> u64 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

/// Turns of `t` (multiples of 2π) a Spirograph curve needs to close:
/// `r / gcd(R, r)` for whole numbers with `abs(r) ≥ 1`, otherwise 20.
fn spiro_turns(big_r: f64, r: f64) -> f64 {
    if is_int(big_r) && is_int(r) && r.abs() >= 1.0 {
        let (a, b) = (big_r.round().abs() as u64, r.round().abs() as u64);
        (b / gcd(a, b).max(1)) as f64
    } else {
        20.0
    }
}

/// Turns of `t` a Lissajous figure is drawn for: 1 (one full period) when
/// both frequencies are non-zero whole numbers, otherwise 10.
fn lcm_turns(a: f64, b: f64) -> f64 {
    if is_int(a) && is_int(b) && a != 0.0 && b != 0.0 {
        1.0
    } else {
        10.0
    }
}

// ----------------------------------------------------------------------
// Attractors and iterated function systems
// ----------------------------------------------------------------------

/// Points of a Clifford strange attractor (Clifford Pickover's map).
///
/// Iterates
///
/// ```text
/// x' = sin(a·y) + c·cos(a·x)
/// y' = sin(b·x) + d·cos(b·y)
/// ```
///
/// from `(0.1, 0.1)` and returns the `n` points that follow (the start
/// point itself is not included and nothing is discarded; the first few
/// points may lie off the attractor, which is invisible among hundreds of
/// thousands). The same parameters always give the same points.
///
/// **Range:** always `abs(x) ≤ 1 + abs(c)` and `abs(y) ≤ 1 + abs(d)`, since
/// each term is a sine or cosine. A viewport a little larger than that
/// shows the whole attractor.
///
/// # Arguments
///
/// * `a`, `b`, `c`, `d` — the map's parameters; interesting values lie
///   roughly in `[-2, 2]`. Try `(-1.4, 1.6, 1.0, 0.7)` (in
///   `[-1.5, 2] × [-1.4, 1.6]`, used in `examples/maths.rs`),
///   `(1.5, -1.8, 1.6, 0.9)`, `(1.7, 1.7, 0.06, 1.2)` or
///   `(-1.7, 1.3, -0.1, -1.2)`. Some parameter sets collapse to a few
///   points (a fixed point or short cycle) instead of a cloud.
/// * `n` — number of points: 10⁵–10⁶ for a [`Screen::density`] plot.
///
/// # Examples
///
/// ```
/// use pixel_art::{maths::{self, Viewport}, Screen};
/// let (a, b, c, d) = (-1.4, 1.6, 1.0, 0.7);
/// let pts = maths::clifford(a, b, c, d, 20_000);
/// assert_eq!(pts.len(), 20_000);
/// assert!(pts.iter().all(|&(x, y)| x.abs() <= 1.0 + c.abs() && y.abs() <= 1.0 + d.abs()));
///
/// let mut s = Screen::new(1);
/// let vp = Viewport::new((-2.1, 2.1), (-1.8, 1.8)).equal_aspect();
/// s.density(vp.map_all(&pts), &[1, 2, 3]);   // rarely hit → 1, often hit → 3
/// ```
pub fn clifford(a: f64, b: f64, c: f64, d: f64, n: usize) -> Vec<(f64, f64)> {
    let (mut x, mut y) = (0.1, 0.1);
    (0..n)
        .map(|_| {
            let nx = (a * y).sin() + c * (a * x).cos();
            let ny = (b * x).sin() + d * (b * y).cos();
            x = nx;
            y = ny;
            (x, y)
        })
        .collect()
}

/// Points of a Peter de Jong strange attractor.
///
/// Iterates
///
/// ```text
/// x' = sin(a·y) − cos(b·x)
/// y' = sin(c·x) − cos(d·y)
/// ```
///
/// from `(0.1, 0.1)` and returns the `n` points that follow (the start is
/// not included and nothing is discarded). The same parameters always give
/// the same points.
///
/// **Range:** always within `[-2, 2]²` (each coordinate is a sine minus a
/// cosine), so `Viewport::new((-2.0, 2.0), (-2.0, 2.0))` shows any de Jong
/// attractor.
///
/// # Arguments
///
/// * `a`, `b`, `c`, `d` — the map's parameters, interesting roughly in
///   `[-3, 3]`. Try `(1.4, -2.3, 2.4, -2.1)`, `(2.01, -2.53, 1.61, -0.33)`,
///   `(-2.7, -0.09, -0.86, -2.2)` or `(-2.0, -2.0, -1.2, 2.0)`.
/// * `n` — number of points: 10⁵–10⁶ for a [`Screen::density`] plot.
///
/// # Examples
///
/// ```
/// use pixel_art::{maths::{self, Viewport}, Screen};
/// let pts = maths::de_jong(1.4, -2.3, 2.4, -2.1, 20_000);
/// assert_eq!(pts.len(), 20_000);
/// assert!(pts.iter().all(|&(x, y)| x.abs() <= 2.0 && y.abs() <= 2.0));
///
/// let mut s = Screen::new(1);
/// let vp = Viewport::new((-2.0, 2.0), (-2.0, 2.0)).equal_aspect();
/// s.density(vp.map_all(&pts), &[1, 2, 3]);
/// ```
pub fn de_jong(a: f64, b: f64, c: f64, d: f64, n: usize) -> Vec<(f64, f64)> {
    let (mut x, mut y) = (0.1, 0.1);
    (0..n)
        .map(|_| {
            let nx = (a * y).sin() - (b * x).cos();
            let ny = (c * x).sin() - (d * y).cos();
            x = nx;
            y = ny;
            (x, y)
        })
        .collect()
}

/// The Lorenz attractor (the "butterfly"), integrated numerically, as 3D
/// points `(x, y, z)`.
///
/// Solves Lorenz's 1963 system with the classic parameters σ = 10, ρ = 28,
/// β = 8/3:
///
/// ```text
/// dx/dt = σ·(y − x)
/// dy/dt = x·(ρ − z) − y
/// dz/dt = x·y − β·z
/// ```
///
/// starting from `(0.1, 0, 0)`, with the midpoint (second-order
/// Runge–Kutta) method and a fixed time step `dt`. Returns the `n` points
/// after each step (the start is not included), covering `n·dt` units of
/// time. For about the first half unit of time (some 50 steps at
/// `dt = 0.01`) the orbit runs out from near the origin before it settles
/// onto the two wings.
///
/// **Range:** about `x ∈ [-20, 20]`, `y ∈ [-27, 27]`, `z ∈ [0, 50]`; the
/// wings circle the points `(±8.5, ±8.5, 27)`. The classic view puts x
/// across and z up. To draw it, convert to [`Vec3`](crate::three::Vec3)s
/// scaled to about `[-1, 1]` and use
/// [`Screen::polyline_3d`] or [`Screen::points_3d`], or drop one coordinate
/// and use a [`Viewport`].
///
/// # Arguments
///
/// * `n` — number of steps (and points): 5,000–50,000 is typical.
/// * `dt` — time step: 0.005–0.01 is accurate and smooth. Larger steps
///   lose accuracy: the curve turns jagged and can diverge.
///
/// # Examples
///
/// ```
/// use pixel_art::{maths, three::{Camera, Vec3}, Screen};
///
/// let pts = maths::lorenz(5_000, 0.01);
/// assert_eq!(pts.len(), 5_000);
/// assert!(pts.iter().all(|&(x, y, z)| x.abs() < 30.0 && y.abs() < 40.0 && z < 60.0));
///
/// // x across, z up, y towards the viewer; scaled into roughly [-1, 1]³.
/// let v: Vec<Vec3> = pts
///     .iter()
///     .map(|&(x, y, z)| Vec3::new(x / 25.0, (z - 25.0) / 25.0, y / 25.0))
///     .collect();
/// let mut s = Screen::new(1);
/// s.polyline_3d(&v, &Camera::default());
/// ```
pub fn lorenz(n: usize, dt: f64) -> Vec<(f64, f64, f64)> {
    let (s, r, b) = (10.0, 28.0, 8.0 / 3.0);
    let (mut x, mut y, mut z) = (0.1, 0.0, 0.0);
    (0..n)
        .map(|_| {
            // Midpoint (RK2) step.
            let d = |x: f64, y: f64, z: f64| (s * (y - x), x * (r - z) - y, x * y - b * z);
            let k1 = d(x, y, z);
            let k2 = d(x + k1.0 * dt / 2.0, y + k1.1 * dt / 2.0, z + k1.2 * dt / 2.0);
            x += k2.0 * dt;
            y += k2.1 * dt;
            z += k2.2 * dt;
            (x, y, z)
        })
        .collect()
}

/// Barnsley's fern, drawn by iterating four affine maps chosen at random.
///
/// Starting from `(0, 0)`, each step applies one of these maps, picked
/// with the probability shown:
///
/// | Chance | Map | Draws |
/// |---|---|---|
/// | 1% | `x' = 0`, `y' = 0.16·y` | the stem |
/// | 85% | `x' = 0.85·x + 0.04·y`, `y' = −0.04·x + 0.85·y + 1.6` | ever smaller copies |
/// | 7% | `x' = 0.2·x − 0.26·y`, `y' = 0.23·x + 0.22·y + 1.6` | largest left leaflet |
/// | 7% | `x' = −0.15·x + 0.28·y`, `y' = 0.26·x + 0.24·y + 0.44` | largest right leaflet |
///
/// and returns the `n` points visited (the start is not included; it is
/// already on the fern, so there is no stray transient).
///
/// **Range:** the fern stands upright with its stem at the origin, within
/// `x ∈ [-2.2, 2.7]`, `y ∈ [0, 10]`.
///
/// # Arguments
///
/// * `rng` — the random source: the same seed always gives the same
///   points (see [`Rng::new`]).
/// * `n` — number of points: 50,000–500,000 for a dense fern.
///
/// # Examples
///
/// ```
/// use pixel_art::{maths::{self, Viewport}, Rng, Screen};
/// let pts = maths::barnsley_fern(&mut Rng::new(1), 20_000);
/// assert_eq!(pts.len(), 20_000);
/// assert!(pts.iter().all(|&(x, y)| (-2.2..=2.7).contains(&x) && (0.0..=10.0).contains(&y)));
/// assert_eq!(pts, maths::barnsley_fern(&mut Rng::new(1), 20_000));   // reproducible
///
/// let mut s = Screen::new(1);
/// let vp = Viewport::new((-3.0, 3.0), (-0.5, 10.5)).equal_aspect();
/// s.gcol(0, 2).scatter(&vp, &pts);
/// ```
pub fn barnsley_fern(rng: &mut Rng, n: usize) -> Vec<(f64, f64)> {
    let (mut x, mut y) = (0.0, 0.0);
    (0..n)
        .map(|_| {
            let r = rng.f64();
            let (nx, ny) = if r < 0.01 {
                (0.0, 0.16 * y)
            } else if r < 0.86 {
                (0.85 * x + 0.04 * y, -0.04 * x + 0.85 * y + 1.6)
            } else if r < 0.93 {
                (0.2 * x - 0.26 * y, 0.23 * x + 0.22 * y + 1.6)
            } else {
                (-0.15 * x + 0.28 * y, 0.26 * x + 0.24 * y + 0.44)
            };
            x = nx;
            y = ny;
            (x, y)
        })
        .collect()
}

/// The chaos game: jump a fixed fraction of the way towards a randomly
/// chosen vertex, again and again.
///
/// Starting at `vertices[0]`, each step picks a vertex `v` uniformly at
/// random and moves `p ← p + ratio·(v − p)`. The first 20 points are thrown
/// away so the orbit has settled onto the attractor; the next `n` are
/// returned. With `ratio` in `[0, 1]` every point lies inside the convex
/// hull of the vertices, so their bounding box makes a good viewport.
///
/// | Vertices | `ratio` | Result |
/// |---|---|---|
/// | triangle | 0.5 | Sierpiński triangle |
/// | regular pentagon | 0.618 (`1/φ`) | Sierpiński pentagon |
/// | regular hexagon | 0.667 | Sierpiński hexagon, with a Koch snowflake inside |
/// | square | 0.5 | no fractal: the square fills evenly |
///
/// # Arguments
///
/// * `rng` — the random source: the same seed gives the same points.
/// * `vertices` — the points to jump towards (in any data units).
/// * `ratio` — how far to jump: 0.5 is halfway to the chosen vertex.
/// * `n` — number of points returned: 10,000–100,000 is typical.
///
/// # Panics
///
/// If `vertices` is empty.
///
/// # Examples
///
/// ```
/// use pixel_art::{maths::{self, Viewport}, Rng, Screen};
/// let tri = [(0.0, 0.0), (1.0, 0.0), (0.5, 0.866)];
/// let pts = maths::chaos_game(&mut Rng::new(7), &tri, 0.5, 10_000);
/// assert_eq!(pts.len(), 10_000);
/// assert!(pts.iter().all(|&(x, y)| x > -1e-9 && x < 1.0 + 1e-9 && y > -1e-9 && y < 0.867));
///
/// let mut s = Screen::new(1);
/// let vp = Viewport::new((-0.05, 1.05), (-0.05, 0.92)).equal_aspect();
/// s.scatter(&vp, &pts);
/// ```
pub fn chaos_game(rng: &mut Rng, vertices: &[(f64, f64)], ratio: f64, n: usize) -> Vec<(f64, f64)> {
    assert!(!vertices.is_empty(), "chaos game needs vertices");
    let mut p = vertices[0];
    (0..n + 20)
        .map(|_| {
            let v = *rng.pick(vertices);
            p = (p.0 + (v.0 - p.0) * ratio, p.1 + (v.1 - p.1) * ratio);
            p
        })
        .skip(20)
        .collect()
}

// ----------------------------------------------------------------------
// Escape-time fractals
// ----------------------------------------------------------------------

/// Which escape-time fractal to draw.
///
/// Each is an iteration on a complex number `z = x + iy`, run until
/// `abs(z) > 16` (it *escapes*) or the iteration limit is reached. `c` is
/// the complex point being coloured, except for Julia sets, where `c` is
/// fixed and the point is the starting value instead:
///
/// | Variant | Iteration | Start | In components |
/// |---|---|---|---|
/// | `Mandelbrot` | `z → z² + c` | `z₀ = 0` | `x' = x² − y² + cx`, `y' = 2xy + cy` |
/// | `Julia(a, b)` | `z → z² + c`, `c = a + ib` | `z₀` = the point | as Mandelbrot |
/// | `BurningShip` | `z → (abs(Re z) + i·abs(Im z))² + c` | `z₀ = 0` | `y' = 2·abs(xy) + cy` |
/// | `Tricorn` | `z → conj(z)² + c` | `z₀ = 0` | `y' = −2xy + cy` |
///
/// Use it through a [`FractalView`]: [`FractalView::mandelbrot`],
/// [`FractalView::julia`], [`FractalView::burning_ship`] and
/// [`FractalView::tricorn`] make good starting views.
#[derive(Copy, Clone, Debug, PartialEq)]
pub enum Fractal {
    /// The Mandelbrot set: `z → z² + c` with `z₀ = 0` and `c` the point
    /// being drawn.
    ///
    /// The set lies within `re ∈ [-2, 0.47]`, `im ∈ [-1.13, 1.13]`.
    Mandelbrot,
    /// A Julia set: `z → z² + c` for the fixed constant `c = re + i·im`
    /// (the two fields), starting from `z₀` = the point being drawn.
    ///
    /// The set is one connected piece when `c` lies inside the Mandelbrot
    /// set and scattered dust when it lies outside; the most intricate sets
    /// come from `c` just inside the Mandelbrot set's edge. For
    /// `abs(c) ≤ 2` it lies within `abs(z) ≤ 2`.
    Julia(f64, f64),
    /// The Burning Ship: `z → (abs(Re z) + i·abs(Im z))² + c`, `z₀ = 0`:
    /// the Mandelbrot iteration with both parts made positive before
    /// squaring.
    ///
    /// Most of it lies below the real axis. Drawn as here, with the
    /// imaginary axis pointing up, the ship (look near `-1.76 − 0.03i`)
    /// appears upside down compared with the usual pictures, which flip
    /// the axis.
    BurningShip,
    /// The Tricorn, or Mandelbar: `z → conj(z)² + c`, `z₀ = 0`.
    ///
    /// A three-armed set with three-fold rotational symmetry about the
    /// origin; on the real axis it matches the Mandelbrot set.
    Tricorn,
}

/// A view of an escape-time fractal: which fractal, which part of the
/// complex plane, how many iterations and how to colour it.
///
/// Draw it with [`Screen::fractal`], which fills the graphics window.
/// Start from [`mandelbrot`](FractalView::mandelbrot),
/// [`julia`](FractalView::julia) or
/// [`burning_ship`](FractalView::burning_ship) and adjust with the builder
/// methods:
///
/// ```
/// use pixel_art::maths::FractalView;
/// let view = FractalView::mandelbrot()
///     .at(-0.75, 0.1, 0.05)   // zoom into "seahorse valley", 0.05 wide
///     .iterations(300)        // deeper zooms need more iterations
///     .cycles(3.0)            // run through the colours 3 times, there and back
///     .inside(Some(0));       // the set itself in colour 0
/// assert_eq!(view.width, 0.05);
/// ```
///
/// # Colouring
///
/// For each pixel, [`escape`](FractalView::escape) gives a smooth escape
/// count `μ` (or `None` for points inside the set). It becomes a position
/// `t` along the colour ramp:
///
/// ```text
/// u = μ / max_iter                              (0 = escapes at once)
/// t = √u                                        if cycles = 0
/// t = tri(2·cycles·u), tri(x) = x mod 2, folded so 1→2 runs back to 0
///                                               if cycles > 0
/// ```
///
/// `t = 0` picks the first ramp colour and `t = 1` the last, dithered in
/// between. With `cycles = 0` the square root spreads out the many points
/// that escape quickly. With `cycles > 0` the ramp is run through forwards
/// and back `cycles` times over the whole escape range (ping-pong), giving
/// repeating contour bands with no hard seam.
#[derive(Clone, Debug, PartialEq)]
pub struct FractalView {
    /// Which fractal to iterate (see [`Fractal`]).
    pub kind: Fractal,
    /// The complex-plane point `(re, im)` drawn at the centre of the
    /// graphics window.
    pub centre: (f64, f64),
    /// Width of the view in the complex plane: the distance along the
    /// real axis from the left edge of the graphics window to the right.
    ///
    /// The height follows from the window's shape: the plane is scaled
    /// equally on both axes in logical units, so nothing is stretched, and
    /// on a full 1280×1024 BBC screen the view is `0.8·width` tall.
    /// Halve the width to zoom in 2×. Below about `1e-13` the limits of
    /// `f64` precision make the picture blocky. A negative width turns the
    /// view upside down (rotated 180°).
    pub width: f64,
    /// Iteration limit: points that have not escaped after this many
    /// iterations count as inside the set.
    ///
    /// Higher values reveal more detail near the boundary (zoomed-in views
    /// need hundreds or thousands) but cost proportionally more time.
    /// Default 64; [`iterations`](FractalView::iterations) keeps it at
    /// least 1.
    pub max_iter: u32,
    /// Logical colour for points that never escape (the set itself),
    /// plotted with the current `GCOL` action. `None` leaves those pixels
    /// untouched, for example to keep a background drawn earlier.
    /// Default `Some(0)`.
    pub inside: Option<u8>,
    /// How the escape counts are spread over the colour ramp (see
    /// *Colouring* above).
    ///
    /// `0` maps the whole escape range onto the ramp once, through a
    /// square root. A value `c > 0` runs through the ramp forwards and
    /// back `c` times (fractional values allowed). Default 0;
    /// [`cycles`](FractalView::cycles) keeps it at least 0.
    pub cycles: f64,
}

impl FractalView {
    /// The whole Mandelbrot set: centre `(-0.65, 0)`, width 3.4,
    /// 64 iterations, inside colour 0, `cycles` 0.
    ///
    /// These are also the defaults [`julia`](FractalView::julia) and
    /// [`burning_ship`](FractalView::burning_ship) start from. On a 5:4
    /// screen the view spans `re ∈ [-2.35, 1.05]`, `im ∈ [-1.36, 1.36]`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::{Fractal, FractalView};
    /// let v = FractalView::mandelbrot();
    /// assert_eq!(v.kind, Fractal::Mandelbrot);
    /// assert_eq!((v.centre, v.width, v.max_iter), ((-0.65, 0.0), 3.4, 64));
    /// assert_eq!((v.inside, v.cycles), (Some(0), 0.0));
    /// ```
    pub fn mandelbrot() -> FractalView {
        FractalView { kind: Fractal::Mandelbrot, centre: (-0.65, 0.0), width: 3.4, max_iter: 64, inside: Some(0), cycles: 0.0 }
    }

    /// A Julia set for the constant `c = re + i·im`, centred on 0 with
    /// width 3.2 (other settings as [`mandelbrot`](FractalView::mandelbrot)).
    ///
    /// Some well-known constants:
    ///
    /// | `c` | Set |
    /// |---|---|
    /// | `-1.0, 0.0` | the basilica |
    /// | `-0.123, 0.745` | Douady's rabbit |
    /// | `-0.75, 0.0` | San Marco |
    /// | `0.0, 1.0` | a dendrite (thin branches only) |
    /// | `-0.8, 0.156` | the Julia set in `examples/maths.rs` |
    /// | `0.285, 0.01` | spirals |
    ///
    /// A `c` well outside the Mandelbrot set (such as `0.5, 0.0`) gives
    /// dust: almost nothing is inside. The last two constants lie just
    /// outside it, so their sets are strictly dust too, but at moderate
    /// iteration counts they still look like whole, finely detailed shapes.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::{Fractal, FractalView};
    /// let v = FractalView::julia(-0.123, 0.745).iterations(120).cycles(1.5);
    /// assert_eq!(v.kind, Fractal::Julia(-0.123, 0.745));
    /// assert_eq!((v.centre, v.width), ((0.0, 0.0), 3.2));
    /// assert!(v.escape(0.0, 0.0).is_none());   // z₀ = 0 stays bounded: the rabbit is whole
    /// assert!(v.escape(1.5, 1.0).is_some());   // far out, it escapes
    /// ```
    pub fn julia(re: f64, im: f64) -> FractalView {
        FractalView { kind: Fractal::Julia(re, im), centre: (0.0, 0.0), width: 3.2, ..FractalView::mandelbrot() }
    }

    /// The whole Burning Ship: centre `(-0.45, -0.5)`, width 3.4 (other
    /// settings as [`mandelbrot`](FractalView::mandelbrot)).
    ///
    /// The imaginary axis points up, so the ship appears upside down
    /// compared with the usual pictures. The famous small "ship" is at
    /// about `.at(-1.76, -0.03, 0.12)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::{Fractal, FractalView};
    /// let v = FractalView::burning_ship();
    /// assert_eq!(v.kind, Fractal::BurningShip);
    /// assert_eq!((v.centre, v.width), ((-0.45, -0.5), 3.4));
    /// ```
    pub fn burning_ship() -> FractalView {
        FractalView { kind: Fractal::BurningShip, centre: (-0.45, -0.5), width: 3.4, ..FractalView::mandelbrot() }
    }

    /// The whole Tricorn (also called the Mandelbar set): centre
    /// `(-0.65, 0)`, width 3.4 (other settings as
    /// [`mandelbrot`](FractalView::mandelbrot)).
    ///
    /// The set lies within about `re ∈ [-2, 0.7]`, `im ∈ [-1.2, 1.2]` and
    /// has three-fold symmetry: three "horns" with smaller tricorns along
    /// them.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::{Fractal, FractalView};
    /// use pixel_art::Screen;
    ///
    /// let v = FractalView::tricorn().iterations(40);
    /// assert_eq!(v.kind, Fractal::Tricorn);
    /// let mut s = Screen::new(5);
    /// s.fractal(&v, &[1, 2, 3]);
    /// assert_eq!(s.pixel_at(640, 512), Some(0)); // the centre (-0.65, 0) is in the set
    /// ```
    pub fn tricorn() -> FractalView {
        FractalView { kind: Fractal::Tricorn, centre: (-0.65, 0.0), width: 3.4, ..FractalView::mandelbrot() }
    }

    /// Zoom: set the complex point at the centre of the graphics window
    /// and the width of the view.
    ///
    /// # Arguments
    ///
    /// * `re`, `im` — the complex point `re + i·im` to centre on.
    /// * `width` — the view's width in the complex plane, from the left
    ///   edge of the graphics window to the right (see
    ///   [`width`](FractalView::width)). Smaller is more zoomed in: 3–4
    ///   shows a whole set, 0.01 a detail. Deeper zooms also need more
    ///   [`iterations`](FractalView::iterations).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::FractalView;
    /// let v = FractalView::mandelbrot().at(-0.6, 0.0, 3.1);   // as in examples/maths.rs
    /// assert_eq!((v.centre, v.width), ((-0.6, 0.0), 3.1));
    /// ```
    pub fn at(mut self, re: f64, im: f64, width: f64) -> FractalView {
        self.centre = (re, im);
        self.width = width;
        self
    }

    /// Set the iteration limit, [`max_iter`](FractalView::max_iter) (at
    /// least 1).
    ///
    /// 50–100 suits a whole set in a BBC mode; zoomed-in views need
    /// hundreds or thousands. Drawing time grows in proportion.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::FractalView;
    /// assert_eq!(FractalView::mandelbrot().iterations(200).max_iter, 200);
    /// assert_eq!(FractalView::mandelbrot().iterations(0).max_iter, 1);
    /// ```
    pub fn iterations(mut self, n: u32) -> FractalView {
        self.max_iter = n.max(1);
        self
    }

    /// Set the colour for points inside the set, or `None` to leave them
    /// untouched (see [`inside`](FractalView::inside)).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::FractalView;
    /// // Draw only the outside, leaving whatever is behind the set.
    /// let v = FractalView::mandelbrot().inside(None);
    /// assert_eq!(v.inside, None);
    /// ```
    pub fn inside(mut self, c: Option<u8>) -> FractalView {
        self.inside = c;
        self
    }

    /// Set how many times the colour ramp is run through, there and back
    /// (see [`cycles`](FractalView::cycles)); negative values become 0.
    ///
    /// `0` (the default) spreads the ramp once over the whole escape range.
    /// `1.0`–`3.0` gives the classic banded look; combine with
    /// `Dither::None` (via [`Screen::set_dither`]) for crisp contours.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::FractalView;
    /// assert_eq!(FractalView::mandelbrot().cycles(2.5).cycles, 2.5);
    /// assert_eq!(FractalView::mandelbrot().cycles(-1.0).cycles, 0.0);
    /// ```
    pub fn cycles(mut self, cycles: f64) -> FractalView {
        self.cycles = cycles.max(0.0);
        self
    }

    /// The smooth (fractional) escape count at a complex point, or `None`
    /// if it does not escape within [`max_iter`](FractalView::max_iter)
    /// iterations.
    ///
    /// `(re, im)` is `c` for the Mandelbrot set, Burning Ship and Tricorn,
    /// and the starting value `z₀` for a Julia set. The iteration (see
    /// [`Fractal`]) runs until `abs(z)² > 256`, i.e. `abs(z) > 16`. If that
    /// happens when testing `z_n` (`z₀` is tested first, as `n = 0`), the
    /// result is
    ///
    /// ```text
    /// μ = n + 1 − log₂(log₂ abs(z_n))      (never below 0)
    /// ```
    ///
    /// The fractional part varies smoothly across the plane, so colour
    /// bands blend instead of stepping. Small values mean the point escaped
    /// quickly (far from the set); values approach `max_iter` near the
    /// boundary, and stay below it.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::maths::FractalView;
    /// let v = FractalView::mandelbrot();
    /// assert_eq!(v.escape(0.0, 0.0), None);                  // inside the set
    /// let mu = v.escape(2.0, 2.0).unwrap();                  // escapes at z₃
    /// assert!((mu - 1.259).abs() < 0.001);
    /// ```
    pub fn escape(&self, re: f64, im: f64) -> Option<f64> {
        let (mut zr, mut zi, cr, ci) = match self.kind {
            Fractal::Julia(a, b) => (re, im, a, b),
            _ => (0.0, 0.0, re, im),
        };
        for n in 0..self.max_iter {
            let (r2, i2) = (zr * zr, zi * zi);
            if r2 + i2 > 256.0 {
                let log_zn = (r2 + i2).ln() / 2.0;
                let nu = (log_zn / std::f64::consts::LN_2).ln() / std::f64::consts::LN_2;
                return Some((n as f64 + 1.0 - nu).max(0.0));
            }
            let (nr, ni) = match self.kind {
                Fractal::Mandelbrot | Fractal::Julia(..) => (r2 - i2 + cr, 2.0 * zr * zi + ci),
                Fractal::BurningShip => (r2 - i2 + cr, 2.0 * (zr * zi).abs() + ci),
                Fractal::Tricorn => (r2 - i2 + cr, -2.0 * zr * zi + ci),
            };
            zr = nr;
            zi = ni;
        }
        None
    }
}

impl Screen {
    /// Draw an escape-time fractal over the whole graphics window,
    /// colouring escaping points along `ramp` with the current dither.
    ///
    /// Every pixel of the graphics window is computed. Its centre becomes a
    /// complex number (the window's centre is `view.centre`, the window is
    /// `view.width` wide, and the imaginary axis points up), then
    /// [`FractalView::escape`] decides its colour:
    ///
    /// * never escapes → `view.inside`, or left untouched if that is `None`;
    /// * escapes → the colour at position `t` along `ramp` (see
    ///   [`FractalView`] for how `t` follows from the escape count and
    ///   `cycles`), dithered between neighbouring entries with the screen's
    ///   dither ([`Screen::set_dither`]; `Dither::None` gives hard contour
    ///   bands). With `cycles` 0, `ramp[0]` colours the points that escape
    ///   at once (far from the set) and the last entry those nearest it.
    ///
    /// Colours are logical colours, plotted with the current `GCOL` action
    /// (normally 0, set). An empty `ramp` leaves escaping pixels untouched.
    /// The graphics origin has no effect; to draw in part of the screen,
    /// set a [`graphics_window`](Screen::graphics_window) first.
    ///
    /// Cost: one escape test per pixel, each up to `max_iter` iterations.
    /// MODE 2 (40,960 pixels) at 64 iterations is instant; MODE 0 (163,840
    /// pixels) at 1000 iterations takes a moment.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::FractalView, ModeSpec, Screen};
    ///
    /// let mut s = Screen::new(ModeSpec::new(64, 48, 4));   // small and quick
    /// s.fractal(&FractalView::mandelbrot().iterations(32), &[1, 2, 3]);
    /// assert_eq!(s.get_px(32, 24), Some(0));   // the centre (-0.65, 0) is inside: colour 0
    /// assert_ne!(s.get_px(0, 0), Some(0));     // the top-left corner escapes: a ramp colour
    /// ```
    ///
    /// The Mandelbrot set from `examples/maths.rs`, in crisp 1980s bands:
    ///
    /// ```no_run
    /// use pixel_art::{maths::FractalView, prelude::*};
    /// let mut s = Screen::new(2);
    /// s.set_dither(Dither::None);
    /// let view = FractalView::mandelbrot().at(-0.6, 0.0, 3.1).iterations(60).cycles(2.5);
    /// s.fractal(&view, &[BLUE, CYAN, GREEN, YELLOW, RED, MAGENTA, BLUE]);
    /// s.save_png("mandelbrot.png").unwrap();
    /// ```
    pub fn fractal(&mut self, view: &FractalView, ramp: &[u8]) -> &mut Self {
        let w = self.gwin;
        let (ax0, _) = self.centre_abs(w.x0, w.y0);
        let (ax1, _) = self.centre_abs(w.x1, w.y0);
        let (_, ay_top) = self.centre_abs(w.x0, w.y0);
        let (_, ay_bot) = self.centre_abs(w.x0, w.y1);
        let (mx, my) = ((ax0 + ax1) / 2.0, (ay_top + ay_bot) / 2.0);
        let (xu, _) = self.units();
        let k = view.width / ((ax1 - ax0) + xu).max(1e-9);
        let v = view.clone();
        let inside = view.inside;
        let rampv = ramp.to_vec();
        let d = self.dither;
        for py in w.y0..=w.y1 {
            for px in w.x0..=w.x1 {
                let (ax, ay) = self.centre_abs(px, py);
                let (re, im) = (v.centre.0 + (ax - mx) * k, v.centre.1 + (ay - my) * k);
                match v.escape(re, im) {
                    None => {
                        if let Some(c) = inside {
                            self.put(px, py, Ink::Colour(c));
                        }
                    }
                    Some(mu) => {
                        if rampv.is_empty() {
                            continue;
                        }
                        let u = mu / v.max_iter as f64;
                        let t = if v.cycles > 0.0 {
                            let x = (u * v.cycles * 2.0).rem_euclid(2.0);
                            if x > 1.0 {
                                2.0 - x
                            } else {
                                x
                            }
                        } else {
                            u.sqrt()
                        };
                        let c = d.pick(&rampv, t, px, py);
                        self.put(px, py, Ink::Colour(c));
                    }
                }
            }
        }
        self
    }
}

// ----------------------------------------------------------------------
// Hidden-line surface plot
// ----------------------------------------------------------------------

/// Settings for [`Screen::surface`]: the classic "floating horizon"
/// hidden-line plot of `height = f(x, z)`, as drawn by countless BBC
/// Micros.
///
/// The surface is drawn as a stack of curved lines (cross-sections) with
/// the hidden parts removed, like the famous 1980s "sombrero". Only one
/// family of lines is drawn, not a criss-cross mesh. Start from
/// [`Surface::default()`] and change the fields you need with struct update
/// syntax (`Surface { x_range: (-3.0, 3.0), ..Surface::default() }`).
///
/// # Geometry
///
/// The x and z ranges are each normalised to `[-1, 1]` (`u` for x, `v` for
/// z), so the base is always drawn as a square, however long the ranges
/// are. The square is turned by `turn` about the vertical axis, tilted
/// towards the viewer by `tilt`, and placed on screen:
///
/// ```text
/// u' = u·cos(turn) − v·sin(turn)        v' = u·sin(turn) + v·cos(turn)
/// X  = centre.0 + u'·size
/// Y  = centre.1 + v'·size·sin(tilt) + f(x, z)·height·cos(tilt)
/// ```
///
/// Larger `v'` is further away and drawn higher up the screen. At
/// `turn = 0`, x runs left to right and z away from the viewer. The base's
/// horizontal half-extent is `size·(abs(cos turn) + abs(sin turn))`, up to
/// `1.41·size` at 45°: with the defaults (`size` 520, `turn` 30°) it spans
/// 640 ± 710, so its side corners just leave the 1280-wide screen.
///
/// # Algorithm
///
/// 1. `rows` lines are generated, each sampling `f` at `samples` points.
///    Lines run along whichever grid direction is closer to horizontal on
///    screen: along x when `abs(cos turn) ≥ abs(sin turn)`, otherwise
///    along z. Non-finite heights are drawn as 0.
/// 2. The lines are sorted by depth (average `v'`), nearest first.
/// 3. For every pixel column the plot remembers an upper and a lower
///    horizon: the highest and lowest points drawn so far. Each line is
///    rasterised pixel by pixel and a pixel is plotted only if it is above
///    the upper horizon or (with `underside`) below the lower one; anything
///    in between is hidden behind nearer lines.
/// 4. After each whole line the horizons are widened to include it (so a
///    line never hides itself).
///
/// # Examples
///
/// The sombrero from `examples/maths.rs`:
///
/// ```
/// use pixel_art::{maths::Surface, Screen};
/// let mut s = Screen::new(1);
/// let surf = Surface {
///     x_range: (-9.0, 9.0),
///     z_range: (-9.0, 9.0),
///     rows: 64,
///     samples: 240,
///     centre: (640.0, 330.0),
///     size: 560.0,
///     height: 360.0,
///     tilt: 32.0,
///     turn: 35.0,
///     row_colours: vec![3, 3, 2, 1],   // every fourth line in colour 1
///     ..Surface::default()
/// };
/// s.surface(&surf, |x, z| {
///     let r = (x * x + z * z).sqrt();
///     if r < 1e-9 { 1.0 } else { r.sin() / r }
/// });
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Surface {
    /// Range of x passed to `f`, spread across the base from `u = -1` to
    /// `u = 1`. Default `(-1, 1)`.
    ///
    /// Only the values change, not the drawing's size: the base is always
    /// a square of half-side [`size`](Surface::size).
    pub x_range: (f64, f64),
    /// Range of z (depth) passed to `f`, spread from `v = -1` (the front,
    /// at `turn = 0`) to `v = 1` (the back). Default `(-1, 1)`.
    pub z_range: (f64, f64),
    /// Number of lines (cross-sections) drawn, evenly spaced across the
    /// surface; at least 2 are used. Default 48.
    ///
    /// More lines give a denser, more solid look; 30–80 is typical.
    pub rows: usize,
    /// Number of points sampled along each line, joined by straight
    /// segments; at least 2 are used. Default 160.
    ///
    /// Use about as many as the line is pixels wide, or more.
    pub samples: usize,
    /// Logical screen position (relative to the graphics origin) of the
    /// centre of the base: where the middle of both ranges at height 0 is
    /// drawn. Default `(640, 400)`.
    pub centre: (f64, f64),
    /// Half the side of the base square on screen, in logical units,
    /// before it is turned: `u = ±1` lands `±size` from the centre.
    /// Default 520.
    pub size: f64,
    /// Logical units per unit of height, before foreshortening: a height
    /// `h` is drawn `h·height·cos(tilt)` above the base. Default 300.
    pub height: f64,
    /// Viewing elevation in degrees. Default 30.
    ///
    /// 0 is side-on (the base collapses to a line and heights show at full
    /// scale); 90 is straight down (heights vanish). 20–40 is typical.
    pub tilt: f64,
    /// Rotation of the base about the vertical axis, in degrees. Default
    /// 30.
    ///
    /// Positive values swing the +x end of the base away from the viewer
    /// (anticlockwise seen from above). Lines run along x for turns within
    /// 45° of 0° or 180°, along z otherwise.
    pub turn: f64,
    /// Also draw parts of lines that dip *below* everything drawn in front
    /// of them: the underside of the surface, where it shows. With `false`
    /// only the top side is drawn. Default `true`.
    pub underside: bool,
    /// Logical colours to cycle through line by line, instead of the
    /// graphics foreground paint. Default empty (use the foreground).
    ///
    /// Colours go in drawing order, nearest line first: line `i` gets
    /// `row_colours[i % len]`, plotted with the foreground `GCOL` action.
    /// `vec![3, 3, 2, 1]` repeats the colours 3, 3, 2, 1 from front to
    /// back, for a banded look.
    pub row_colours: Vec<u8>,
}

impl Default for Surface {
    /// The default settings: a unit square `x, z ∈ [-1, 1]`, 48 lines of
    /// 160 samples, base centred at `(640, 400)` with half-side 520,
    /// `height` 300, `tilt` 30°, `turn` 30°, underside drawn, in the
    /// foreground colour.
    fn default() -> Surface {
        Surface {
            x_range: (-1.0, 1.0),
            z_range: (-1.0, 1.0),
            rows: 48,
            samples: 160,
            centre: (640.0, 400.0),
            size: 520.0,
            height: 300.0,
            tilt: 30.0,
            turn: 30.0,
            underside: true,
            row_colours: Vec::new(),
        }
    }
}

impl Screen {
    /// Draw a hidden-line surface plot of `height = f(x, z)` with the
    /// settings in `cfg`.
    ///
    /// `f` receives x from `cfg.x_range` and z from `cfg.z_range` and
    /// returns the height in your own units, scaled on screen by
    /// `cfg.height`. It is called `rows × samples` times. See [`Surface`]
    /// for the projection and the floating-horizon algorithm that hides
    /// the lines behind nearer ones.
    ///
    /// Pixels are plotted in the graphics foreground paint (or
    /// `cfg.row_colours`) with the foreground `GCOL` action, clipped to the
    /// graphics window. Nothing is cleared first and the graphics cursor is
    /// not moved.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{maths::Surface, Screen};
    /// let mut s = Screen::new(1);
    /// let surf = Surface { x_range: (-3.0, 3.0), z_range: (-3.0, 3.0), ..Surface::default() };
    /// s.surface(&surf, |x, z| {
    ///     let r = (x * x + z * z).sqrt();
    ///     (r * 2.0).cos() * (-r / 2.0).exp()   // a ripple dying away from the centre
    /// });
    /// assert!(s.pixels().iter().any(|&c| c != 0));
    /// ```
    pub fn surface(&mut self, cfg: &Surface, f: impl Fn(f64, f64) -> f64) -> &mut Self {
        let (st, ct) = cfg.tilt.to_radians().sin_cos();
        let (sr, cr) = cfg.turn.to_radians().sin_cos();
        let project = |u: f64, v: f64, h: f64| -> (f64, f64, f64) {
            let ur = u * cr - v * sr;
            let vr = u * sr + v * cr;
            (cfg.centre.0 + ur * cfg.size, cfg.centre.1 + vr * cfg.size * st + h * cfg.height * ct, vr)
        };
        let lerp = |r: (f64, f64), t: f64| r.0 + (r.1 - r.0) * t;
        // Lines run along whichever grid direction is more horizontal on
        // screen.
        let along_x = cr.abs() >= sr.abs();
        let rows = cfg.rows.max(2);
        let samples = cfg.samples.max(2);
        let mut lines: Vec<(f64, Vec<(f64, f64)>)> = (0..rows)
            .map(|i| {
                let a = i as f64 / (rows - 1) as f64;
                let pts: Vec<(f64, f64, f64)> = (0..samples)
                    .map(|j| {
                        let b = j as f64 / (samples - 1) as f64;
                        let (tu, tv) = if along_x { (b, a) } else { (a, b) };
                        let (u, v) = (tu * 2.0 - 1.0, tv * 2.0 - 1.0);
                        let h = f(lerp(cfg.x_range, tu), lerp(cfg.z_range, tv));
                        project(u, v, if h.is_finite() { h } else { 0.0 })
                    })
                    .collect();
                let depth = pts.iter().map(|p| p.2).sum::<f64>() / pts.len() as f64;
                (depth, pts.iter().map(|p| (p.0, p.1)).collect())
            })
            .collect();
        lines.sort_by(|a, b| a.0.total_cmp(&b.0)); // nearest (smallest depth) first

        let wpx = self.spec.width as usize;
        let mut upper = vec![i32::MAX; wpx];
        let mut lower = vec![i32::MIN; wpx];
        for (i, (_, pts)) in lines.iter().enumerate() {
            let ink = if cfg.row_colours.is_empty() {
                Ink::Fg
            } else {
                Ink::Colour(cfg.row_colours[i % cfg.row_colours.len()])
            };
            let mut row_min = vec![i32::MAX; wpx];
            let mut row_max = vec![i32::MIN; wpx];
            let px_pts: Vec<(i32, i32)> = pts
                .iter()
                .map(|&(x, y)| {
                    let (ax, ay) = self.abs(x, y);
                    self.px_of(ax, ay)
                })
                .collect();
            let mut to_plot = Vec::new();
            for seg in px_pts.windows(2) {
                crate::raster::line(seg[0].0, seg[0].1, seg[1].0, seg[1].1, |x, y| {
                    if x < 0 || x as usize >= wpx {
                        return;
                    }
                    let c = x as usize;
                    let vis = y < upper[c] || (cfg.underside && y > lower[c]);
                    if vis {
                        to_plot.push((x, y));
                    }
                    row_min[c] = row_min[c].min(y);
                    row_max[c] = row_max[c].max(y);
                });
            }
            for (x, y) in to_plot {
                self.put(x, y, ink);
            }
            for c in 0..wpx {
                upper[c] = upper[c].min(row_min[c]);
                lower[c] = lower[c].max(row_max[c]);
            }
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn viewport_round_trips() {
        let vp = Viewport::new((-2.0, 2.0), (-1.0, 1.0));
        let p = vp.map((1.0, 0.5));
        assert_eq!(p, (960.0, 768.0));
        let q = vp.unmap(p);
        assert!((q.0 - 1.0).abs() < 1e-12 && (q.1 - 0.5).abs() < 1e-12);
    }

    #[test]
    fn mandelbrot_escapes() {
        let v = FractalView::mandelbrot();
        assert!(v.escape(0.0, 0.0).is_none());
        assert!(v.escape(2.0, 2.0).is_some());
    }

    #[test]
    fn hilbert_visits_every_cell() {
        let pts = hilbert(3);
        assert_eq!(pts.len(), 64);
        for w in pts.windows(2) {
            let d = (w[1].0 - w[0].0).abs() + (w[1].1 - w[0].1).abs();
            assert!((d - 0.125).abs() < 1e-9);
        }
    }
}
