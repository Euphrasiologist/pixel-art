//! Everyday drawing methods on [`Screen`]: lines, outlines, filled shapes,
//! curves and flood fills, built on the `PLOT` primitives.
//!
//! This module defines one type of its own, the [`Point`] trait. Everything
//! else here is a method on [`Screen`] (rustdoc lists them on its page).
//!
//! # Conventions shared by every method here
//!
//! * **Logical coordinates.** Every `x`, `y`, centre, radius, width and point
//!   is in *logical units*, relative to the graphics origin
//!   ([`Screen::origin`], `VDU 29`). In the BBC modes the screen is 1280×1024
//!   logical units with (0, 0) at the bottom-left and y increasing *upwards*,
//!   whatever the real resolution: MODE 1 has 4 units per pixel each way,
//!   MODE 2 has 8 across and 4 up. A point is drawn in the pixel that
//!   contains it (coordinates are rounded down to whole pixels), and shapes
//!   are tested at pixel centres. [`Screen::to_pixel`] shows which pixel a
//!   point lands in.
//! * **Any number type.** Parameters typed `impl Coord` take any integer or
//!   float ([`Coord`]); point lists take anything that
//!   implements [`Point`], such as `(x, y)` tuples or `[x, y]` arrays.
//! * **Paint and action.** Shapes are drawn with the graphics *foreground
//!   paint* (a logical colour, a [`Pattern`](crate::Pattern) or an ECF slot,
//!   set by [`gcol`](Screen::gcol) or [`fg`](Screen::fg)), combined with what
//!   is already on screen by the foreground *GCOL action*
//!   ([`Action`](crate::Action): set, OR, AND, EOR, invert, ...). Logical
//!   colours are wrapped to the mode's colour count.
//! * **Clipping.** Every method is clipped to the graphics window
//!   ([`Screen::graphics_window`], `VDU 24`). Pixels outside it never change.
//! * **Each pixel once.** Polylines, polygon outlines, thick lines, filled
//!   polygons, circles, ellipses, arcs and fills plot each pixel exactly once
//!   per call. With the EOR action (`gcol(3, c)`) a shape therefore shows
//!   clean, with no holes at its corners, and drawing it again erases it.
//! * **Chaining.** Every method returns `&mut Self`.
//!
//! # The graphics cursor and point history
//!
//! Like the BBC, the screen remembers the last three points visited (the
//! *current* point, the *previous* one and the one before). `PLOT` codes use
//! them: `PLOT 85` fills the triangle formed by the two remembered points and
//! the new one. [`Screen::cursor`] returns the current point. Each method
//! here pushes points onto the history as follows (the last one pushed
//! becomes the cursor):
//!
//! * [`move_to`](Screen::move_to), [`draw`](Screen::draw),
//!   [`move_by`](Screen::move_by), [`draw_by`](Screen::draw_by),
//!   [`point`](Screen::point), [`triangle_to`](Screen::triangle_to): the new
//!   point.
//! * [`line`](Screen::line), [`dotted_line`](Screen::dotted_line): the
//!   start, then the end.
//! * [`triangle_fill`](Screen::triangle_fill): the three corners in order.
//! * [`polyline`](Screen::polyline), [`thick_line`](Screen::thick_line),
//!   [`thick_polyline`](Screen::thick_polyline), [`bezier`](Screen::bezier),
//!   [`quad_bezier`](Screen::quad_bezier), [`spline`](Screen::spline),
//!   [`catenary`](Screen::catenary): the last point only.
//! * [`polygon`](Screen::polygon), [`triangle`](Screen::triangle), and
//!   outlined [`regular_polygon`](Screen::regular_polygon) and
//!   [`star`](Screen::star): the *first* vertex only (the outline ends where
//!   it began).
//! * [`polygon_fill`](Screen::polygon_fill),
//!   [`polygon_fill_rule`](Screen::polygon_fill_rule), and filled
//!   [`regular_polygon`](Screen::regular_polygon) and
//!   [`star`](Screen::star): the *last* vertex only.
//! * [`rect`](Screen::rect), [`rect_fill`](Screen::rect_fill): `(x, y)` as
//!   given.
//! * [`circle`](Screen::circle), [`circle_fill`](Screen::circle_fill),
//!   [`ellipse`](Screen::ellipse), [`ellipse_fill`](Screen::ellipse_fill),
//!   [`ellipse_rotated`](Screen::ellipse_rotated), [`arc`](Screen::arc),
//!   [`sector`](Screen::sector), [`segment`](Screen::segment): the centre.
//! * [`fill`](Screen::fill), [`fill_to`](Screen::fill_to): the seed point.
//!
//! An empty point list draws nothing and leaves the history alone.
//!
//! # Methods and their `PLOT` codes
//!
//! Where BBC BASIC (with the Graphics Extension ROM, GXR) has an equivalent,
//! the method draws exactly the same pixels as [`Screen::plot`] does for that
//! sequence; only the point history afterwards may differ.
//!
//! | Method | BBC BASIC |
//! |---|---|
//! | `move_to(x, y)` | `MOVE x, y` = `PLOT 4, x, y` = `VDU 25, 4, x; y;` |
//! | `draw(x, y)` | `DRAW x, y` = `PLOT 5, x, y` |
//! | `move_by(dx, dy)` | `PLOT 0, dx, dy` |
//! | `draw_by(dx, dy)` | `PLOT 1, dx, dy` |
//! | `point(x, y)` | `PLOT 69, x, y` |
//! | `triangle_to(x, y)` | `PLOT 85, x, y` |
//! | `line(x0, y0, x1, y1)` | `MOVE x0, y0 : DRAW x1, y1` |
//! | `dotted_line(x0, y0, x1, y1)` | `MOVE x0, y0 : PLOT 21, x1, y1` |
//! | `triangle_fill(...)` | `MOVE x0, y0 : MOVE x1, y1 : PLOT 85, x2, y2` |
//! | `rect_fill(x, y, w, h)` | `MOVE x, y : PLOT 101, x+w-1, y+h-1` (integers, `w, h > 0`) |
//! | `circle(cx, cy, r)` | `MOVE cx, cy : PLOT 149, cx+r, cy` |
//! | `circle_fill(cx, cy, r)` | `MOVE cx, cy : PLOT 157, cx+r, cy` |
//! | `ellipse(cx, cy, rx, ry)` | `MOVE cx, cy : MOVE cx+rx, cy : PLOT 197, cx, cy+ry` |
//! | `ellipse_fill(cx, cy, rx, ry)` | `MOVE cx, cy : MOVE cx+rx, cy : PLOT 205, cx, cy+ry` |
//! | `arc(cx, cy, r, a, b)` | `MOVE cx, cy : MOVE` (start point) `: PLOT 165,` (end point) |
//! | `segment(cx, cy, r, a, b)` | as `arc`, with `PLOT 173` |
//! | `sector(cx, cy, r, a, b)` | as `arc`, with `PLOT 181` |
//! | `fill(x, y)` | `PLOT 133, x, y` (when the seed pixel is the background colour) |
//! | `fill_to(x, y, c)` | `PLOT 141, x, y` (when `c` is the foreground colour) |
//!
//! Polylines, thick lines, general polygons, stars and curves have no single
//! `PLOT` code: on a BBC you would build them from `DRAW`s and `PLOT 85`
//! triangles (and with EOR their corners would be plotted twice).
//!
//! # Outline versus fill
//!
//! * **Filled** circles, ellipses, sectors and segments cover every pixel
//!   whose *centre* lies inside the shape.
//! * **Outlined** circles, ellipses and arcs are the pixels of the matching
//!   filled shape that have at least one of their four neighbours outside
//!   it. The outline therefore sits just inside the true curve and covers
//!   exactly the edge of the fill, so an outline and a fill of the same shape
//!   line up.
//! * A shape so small that no pixel centre falls inside it still plots one
//!   pixel, at its centre.
//! * **Polygon** outlines are Bresenham lines between the pixels containing
//!   the vertices. Non-zero polygon fills include those same edge pixels, so
//!   a fill and its outline line up too.
//!
//! # Thick lines
//!
//! [`thick_line`](Screen::thick_line) and
//! [`thick_polyline`](Screen::thick_polyline) plot every pixel whose centre
//! lies within `width / 2` logical units of a segment: a "capsule" per
//! segment, so ends and joins are round. Distances are measured in logical
//! units, so the line looks equally thick at every angle and in every mode
//! once displayed, even where pixels are not square.
//!
//! # Curves
//!
//! Curves are approximated by short straight segments and drawn with
//! [`polyline`](Screen::polyline), so each pixel is still plotted once.
//!
//! * [`bezier`](Screen::bezier): a cubic Bézier,
//!   `B(t) = (1−t)³·P0 + 3(1−t)²t·P1 + 3(1−t)t²·P2 + t³·P3` for `t` in
//!   `[0, 1]`. It starts at P0 heading towards P1 and ends at P3 arriving from
//!   the direction of P2; it does not usually pass through P1 or P2.
//! * [`quad_bezier`](Screen::quad_bezier): a quadratic Bézier,
//!   `B(t) = (1−t)²·P0 + 2(1−t)t·P1 + t²·P2`.
//! * [`spline`](Screen::spline): a Catmull–Rom spline that passes through
//!   every given point (see [`catmull_rom`](crate::geom::catmull_rom)).
//! * [`catenary`](Screen::catenary): the curve a hanging chain makes,
//!   `y = c + k·cosh((x − x0) / k)`. Its `slack` is how much longer the chain
//!   is than the straight distance between its ends (see
//!   [`catenary_points`](crate::geom::catenary_points)).
//!
//! **Step count.** Béziers choose their number of segments from the length
//! of their *control polygon* (P0→P1→P2→P3, or P0→P1→P2 for a quadratic),
//! measured in pixels: one segment per 3 pixels, rounded up, and at least 4
//! and at most 400. Splines use 12 segments between each pair of points and
//! catenaries 48 segments in all.
//!
//! # Example
//!
//! ```
//! use pixel_art::prelude::*;
//!
//! let mut s = Screen::new(2); // MODE 2: 160×256 pixels, 16 colours
//! s.gcol(0, BLUE).rect_fill(0, 0, 1280, 300)            // sea
//!  .gcol(0, YELLOW).circle_fill(640, 700, 120)           // sun
//!  .gcol(0, WHITE).thick_line(100, 900, 500, 800, 16)    // a thick white line
//!  .gcol(0, GREEN).triangle_fill(200, 300, 500, 600, 800, 300);
//!
//! assert_eq!(s.pixel_at(640, 100), Some(BLUE));
//! assert_eq!(s.pixel_at(640, 700), Some(YELLOW));
//! assert_eq!(s.pixel_at(500, 400), Some(GREEN));
//! assert_eq!(s.cursor(), (800.0, 300.0)); // the last triangle corner
//! ```

use crate::plot::ArcKind;
use crate::raster::{FillRule, PixelSet};
use crate::screen::{Coord, Ink, Screen};

/// Anything usable as a 2D point: a pair of coordinates in logical units.
///
/// Methods that take point lists, such as [`Screen::polyline`],
/// [`Screen::polygon_fill`] and [`Screen::bezier`], accept any `Point`. It is
/// implemented for:
///
/// * `(x, y)` tuples, where `x` and `y` may be *different* [`Coord`] types,
///   e.g. `(1, 2.5)`;
/// * `[x, y]` arrays of one [`Coord`] type, e.g. `[640, 512]`;
/// * references to any `Point`, so `&(x, y)` works and iterators over
///   borrowed points need no copying.
///
/// [`Coord`] covers every integer and float type. A slice such as
/// `&[(0, 0), (10, 20)]` needs all its points to share one type, as Rust
/// slices do; write `(0.0, 0.0)` or use `f64` throughout to mix values.
///
/// The coordinates are logical units relative to the graphics origin, as
/// everywhere else in the drawing API. Implement the trait for your own
/// vector type (it must be `Copy`) to pass it straight in.
///
/// # Examples
///
/// ```
/// use pixel_art::Point;
///
/// assert_eq!((3, 4.5).xy(), (3.0, 4.5));
/// assert_eq!([1u8, 2].xy(), (1.0, 2.0));
/// assert_eq!((&(7, 8)).xy(), (7.0, 8.0));
/// ```
///
/// A custom point type:
///
/// ```
/// use pixel_art::{Point, Screen};
///
/// #[derive(Clone, Copy)]
/// struct V { x: f32, y: f32 }
///
/// impl Point for V {
///     fn xy(self) -> (f64, f64) {
///         (self.x as f64, self.y as f64)
///     }
/// }
///
/// let mut s = Screen::new(1);
/// s.polyline(&[V { x: 0.0, y: 0.0 }, V { x: 100.0, y: 50.0 }]);
/// assert_eq!(s.cursor(), (100.0, 50.0));
/// ```
pub trait Point: Copy {
    /// The point as `(x, y)` in `f64`, logical units.
    fn xy(self) -> (f64, f64);
}

/// `(x, y)`: the two coordinates may be different number types.
impl<A: Coord, B: Coord> Point for (A, B) {
    fn xy(self) -> (f64, f64) {
        (self.0.f(), self.1.f())
    }
}

/// `[x, y]`.
impl<T: Coord> Point for [T; 2] {
    fn xy(self) -> (f64, f64) {
        (self[0].f(), self[1].f())
    }
}

/// A borrowed point: `&(x, y)`, `&[x, y]` and so on.
impl<P: Point> Point for &P {
    fn xy(self) -> (f64, f64) {
        (*self).xy()
    }
}

impl Screen {
    // ------------------------------------------------------------------
    // BBC BASIC keywords
    // ------------------------------------------------------------------

    /// Moves the graphics cursor to `(x, y)` without drawing (`MOVE x, y`).
    ///
    /// `(x, y)` is in logical units relative to the graphics origin and may
    /// be off screen. The point is pushed onto the point history, so it
    /// becomes the current point and the old current point becomes the
    /// previous one (see the [module docs](crate::draw)).
    ///
    /// # BBC BASIC
    ///
    /// `MOVE x, y`, which is `PLOT 4, x, y` or `VDU 25, 4, x; y;`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);
    /// s.move_to(100, 200);
    /// assert_eq!(s.cursor(), (100.0, 200.0));
    /// ```
    pub fn move_to(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.plot(4, x, y)
    }

    /// Draws a line from the graphics cursor to `(x, y)` and moves the cursor
    /// there (`DRAW x, y`).
    ///
    /// The line runs between the pixels containing the two points, both end
    /// pixels included (Bresenham), in the foreground paint and action,
    /// clipped to the graphics window. `(x, y)` becomes the current point.
    ///
    /// Because both ends are plotted, consecutive `draw`s plot each shared
    /// corner twice, so with EOR the corners vanish, exactly as on a BBC. Use
    /// [`polyline`](Screen::polyline) to plot each pixel once.
    ///
    /// # BBC BASIC
    ///
    /// `DRAW x, y`, which is `PLOT 5, x, y` or `VDU 25, 5, x; y;`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, RED).move_to(0, 0).draw(400, 0);
    /// assert_eq!(s.pixel_at(200, 0), Some(RED));
    /// assert_eq!(s.cursor(), (400.0, 0.0));
    /// ```
    pub fn draw(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.plot(5, x, y)
    }

    /// Moves the graphics cursor by `(dx, dy)` without drawing (`PLOT 0`).
    ///
    /// The new current point is the old one plus `(dx, dy)` logical units.
    ///
    /// # BBC BASIC
    ///
    /// `PLOT 0, dx, dy`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1);
    /// s.move_to(100, 100).move_by(50, -20);
    /// assert_eq!(s.cursor(), (150.0, 80.0));
    /// ```
    pub fn move_by(&mut self, dx: impl Coord, dy: impl Coord) -> &mut Self {
        self.plot(0, dx, dy)
    }

    /// Draws a line from the graphics cursor to a point `(dx, dy)` away from
    /// it (`PLOT 1`).
    ///
    /// Identical to [`draw`](Screen::draw) to the cursor plus `(dx, dy)`
    /// logical units: both ends included, and the end becomes the current
    /// point.
    ///
    /// # BBC BASIC
    ///
    /// `PLOT 1, dx, dy`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, CYAN).move_to(100, 100).draw_by(0, 200); // up 200 units
    /// assert_eq!(s.pixel_at(100, 200), Some(CYAN));
    /// assert_eq!(s.cursor(), (100.0, 300.0));
    /// ```
    pub fn draw_by(&mut self, dx: impl Coord, dy: impl Coord) -> &mut Self {
        self.plot(1, dx, dy)
    }

    /// Plots the single pixel containing `(x, y)` and moves the cursor there
    /// (`PLOT 69`).
    ///
    /// Uses the foreground paint and action and is clipped to the graphics
    /// window. In MODE 2 one pixel covers 8×4 logical units, so all points in
    /// that block light the same pixel.
    ///
    /// # BBC BASIC
    ///
    /// `PLOT 69, x, y`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, WHITE).point(10, 10);
    /// assert_eq!(s.pixel_at(10, 10), Some(WHITE));
    /// assert_eq!(s.pixel_at(15, 11), Some(WHITE)); // same 8×4 pixel
    /// assert_eq!(s.to_pixel(10, 10), (1, 253));     // pixel column 1, row 253
    /// ```
    pub fn point(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.plot(69, x, y)
    }

    /// Fills the triangle formed by the last two points visited and `(x, y)`,
    /// then moves the cursor to `(x, y)` (`PLOT 85`).
    ///
    /// The corners are the *previous* point, the *current* point and the new
    /// one. The fill includes every pixel the three edges pass through, so it
    /// meets lines drawn along the same edges without gaps. Calling this
    /// repeatedly draws a *triangle strip*: each new point makes a triangle
    /// with the two before it. (Neighbouring triangles in a strip share an
    /// edge, which each of them plots.)
    ///
    /// # BBC BASIC
    ///
    /// `PLOT 85, x, y`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, GREEN)
    ///     .move_to(0, 0)
    ///     .move_to(400, 0)
    ///     .triangle_to(0, 400)    // triangle (0,0) (400,0) (0,400)
    ///     .triangle_to(400, 400); // triangle (400,0) (0,400) (400,400)
    /// assert_eq!(s.pixel_at(100, 100), Some(GREEN));
    /// assert_eq!(s.pixel_at(300, 300), Some(GREEN));
    /// ```
    pub fn triangle_to(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.plot(85, x, y)
    }

    // ------------------------------------------------------------------
    // Lines and outlines
    // ------------------------------------------------------------------

    /// Draws a straight line from `(x0, y0)` to `(x1, y1)`, both ends
    /// included.
    ///
    /// The same as [`move_to`](Screen::move_to)`(x0, y0)` then
    /// [`draw`](Screen::draw)`(x1, y1)`: a Bresenham line between the pixels
    /// containing the two points, in the foreground paint and action, clipped
    /// to the graphics window. Both points are pushed onto the point history,
    /// leaving the cursor at `(x1, y1)`.
    ///
    /// # BBC BASIC
    ///
    /// `MOVE x0, y0 : DRAW x1, y1`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, YELLOW).line(0, 0, 1279, 1023); // corner to corner
    /// assert_eq!(s.pixel_at(0, 0), Some(YELLOW));
    /// assert_eq!(s.pixel_at(1279, 1023), Some(YELLOW));
    /// assert_eq!(s.cursor(), (1279.0, 1023.0));
    /// ```
    pub fn line(&mut self, x0: impl Coord, y0: impl Coord, x1: impl Coord, y1: impl Coord) -> &mut Self {
        self.move_to(x0, y0).draw(x1, y1)
    }

    /// Draws a dotted line from `(x0, y0)` to `(x1, y1)` using the dot
    /// pattern.
    ///
    /// The line visits the same pixels as [`line`](Screen::line), but each
    /// pixel along it uses the next bit of the dot pattern, most significant
    /// bit first, and is plotted only where that bit is 1. The pattern starts
    /// afresh at the beginning of every dotted line. The default pattern is
    /// `0b1010_1010` with length 8, so alternate pixels are plotted, starting
    /// with the first. Change it with [`set_dot_pattern`](Screen::set_dot_pattern)
    /// (`VDU 23, 6, ...`) and [`set_dot_length`](Screen::set_dot_length).
    ///
    /// Both points are pushed onto the point history; the cursor ends at
    /// `(x1, y1)`.
    ///
    /// # BBC BASIC
    ///
    /// `MOVE x0, y0 : PLOT 21, x1, y1`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1); // MODE 1: one pixel is 4×4 logical units
    /// s.gcol(0, 1).dotted_line(0, 0, 36, 0);
    /// assert_eq!(s.pixel_at(0, 0), Some(1)); // pixel 0: on
    /// assert_eq!(s.pixel_at(4, 0), Some(0)); // pixel 1: off
    /// assert_eq!(s.pixel_at(8, 0), Some(1)); // pixel 2: on
    /// ```
    pub fn dotted_line(
        &mut self,
        x0: impl Coord,
        y0: impl Coord,
        x1: impl Coord,
        y1: impl Coord,
    ) -> &mut Self {
        self.move_to(x0, y0).plot(21, x1, y1)
    }

    /// Draws connected line segments through `pts` in order, plotting each
    /// pixel once.
    ///
    /// Each segment is a Bresenham line between the pixels containing its
    /// end points. A pixel is skipped if it was already plotted within the
    /// last couple of dozen pixels of the path, so shared corners, cusps and
    /// short retraces are plotted once and EOR paths stay clean; a later part
    /// of the path that genuinely crosses an earlier part is plotted again
    /// (and so toggles under EOR). Segments longer than four times the
    /// screen's width plus height in pixels are first clipped to just beyond
    /// the graphics window, then go through the same check.
    ///
    /// * No points: nothing is drawn and the point history is unchanged.
    /// * One point: the pixel containing it is plotted.
    ///
    /// The path is not closed (see [`polygon`](Screen::polygon)). Only the
    /// last point is pushed onto the point history, so the cursor ends there.
    /// Foreground paint and action; clipped to the graphics window.
    ///
    /// # BBC BASIC
    ///
    /// Like `MOVE p0 : DRAW p1 : DRAW p2 ...`, except that `DRAW` plots every
    /// shared corner twice.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let pts = [(0, 0), (400, 0), (400, 400)];
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(3, WHITE).polyline(&pts); // EOR
    /// assert_eq!(s.pixel_at(400, 0), Some(WHITE)); // the corner is plotted once
    /// assert_eq!(s.cursor(), (400.0, 400.0));
    ///
    /// // With MOVE/DRAW the corner is plotted twice and EORs back to black.
    /// let mut b = Screen::new(2);
    /// b.gcol(3, WHITE).move_to(0, 0).draw(400, 0).draw(400, 400);
    /// assert_eq!(b.pixel_at(400, 0), Some(BLACK));
    /// ```
    pub fn polyline<P: Point>(&mut self, pts: &[P]) -> &mut Self {
        self.path(pts, false)
    }

    /// Draws a closed polygon outline through `pts`, plotting each pixel
    /// once.
    ///
    /// Like [`polyline`](Screen::polyline) with an extra segment from the
    /// last point back to the first (do not repeat the first point yourself).
    /// The starting pixel is plotted only once, so EOR outlines close
    /// cleanly. Two points give a single line; one point a single pixel; none
    /// draws nothing.
    ///
    /// The outline ends where it began, so only the *first* point is pushed
    /// onto the point history and the cursor ends there. Foreground paint
    /// and action; clipped to the graphics window.
    ///
    /// # BBC BASIC
    ///
    /// Like `MOVE p0 : DRAW p1 : ... : DRAW p0`, without plotting corners
    /// twice.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, RED).polygon(&[(100, 100), (500, 100), (300, 400)]);
    /// assert_eq!(s.pixel_at(300, 100), Some(RED));   // on the bottom edge
    /// assert_eq!(s.pixel_at(300, 200), Some(BLACK)); // inside stays empty
    /// assert_eq!(s.cursor(), (100.0, 100.0));        // back at the start
    /// ```
    pub fn polygon<P: Point>(&mut self, pts: &[P]) -> &mut Self {
        self.path(pts, true)
    }

    /// Shared body of [`polyline`](Screen::polyline) (`closed = false`) and
    /// [`polygon`](Screen::polygon) (`closed = true`). Points are
    /// origin-relative; pushes the last point (open) or first point (closed).
    fn path<P: Point>(&mut self, pts: &[P], closed: bool) -> &mut Self {
        let abs: Vec<(f64, f64)> = pts
            .iter()
            .map(|p| {
                let (x, y) = p.xy();
                self.abs(x, y)
            })
            .collect();
        match abs.len() {
            0 => return self,
            1 => {
                let (px, py) = self.px_of(abs[0].0, abs[0].1);
                self.put(px, py, Ink::Fg);
            }
            n => {
                // Walk the whole path pixel by pixel, skipping any pixel
                // plotted in the last few steps. Each pixel is then plotted
                // once even where short segments retrace each other (at
                // cusps and sharp turns), so EOR paths stay clean, while
                // genuine crossings later in the path still toggle.
                let segs = if closed { n } else { n - 1 };
                let mut recent = [(i32::MIN, i32::MIN); 24];
                let mut k = 0usize;
                let mut pixels = Vec::new();
                let size = (self.spec.width + self.spec.height) as i64;
                for i in 0..segs {
                    let (mut x0, mut y0) = self.px_of(abs[i].0, abs[i].1);
                    let b = abs[(i + 1) % n];
                    let (mut x1, mut y1) = self.px_of(b.0, b.1);
                    // A very long segment is clipped to just beyond the
                    // graphics window first, so it doesn't walk millions of
                    // off-screen pixels. Endpoints inside the window are
                    // unchanged, so joins with neighbouring segments still
                    // go through the same once-only check.
                    if crate::raster::line_len(x0, y0, x1, y1) > 4 * size {
                        let r = self.gwin.grow(2);
                        let p0 = (x0 as f64, y0 as f64);
                        let p1 = (x1 as f64, y1 as f64);
                        let Some((p, q)) = crate::raster::clip_segment(p0, p1, &r) else {
                            continue;
                        };
                        (x0, y0) = (p.0.round() as i32, p.1.round() as i32);
                        (x1, y1) = (q.0.round() as i32, q.1.round() as i32);
                    }
                    crate::raster::line(x0, y0, x1, y1, |x, y| {
                        if !recent.contains(&(x, y)) {
                            recent[k % recent.len()] = (x, y);
                            k += 1;
                            pixels.push((x, y));
                        }
                    });
                }
                if closed {
                    // The start pixel was plotted first; don't plot it again.
                    let start = self.px_of(abs[0].0, abs[0].1);
                    if pixels.len() > 1 && pixels.last() == Some(&start) {
                        pixels.pop();
                    }
                }
                for (x, y) in pixels {
                    self.put(x, y, Ink::Fg);
                }
            }
        }
        let end = if closed { abs[0] } else { *abs.last().unwrap() };
        self.push_point(end.0, end.1);
        self
    }

    /// Draws a line `width` logical units thick from `(x0, y0)` to
    /// `(x1, y1)`, with rounded ends.
    ///
    /// Plots every pixel whose centre lies within `width / 2` of the segment
    /// (a capsule shape), each pixel once, in the foreground paint and
    /// action, clipped to the graphics window. Width is measured in logical
    /// units in every direction, so the line looks equally thick at any angle
    /// and in any mode once displayed. If the line is too thin to cover any
    /// pixel centre, the pixel containing `(x0, y0)` is plotted.
    ///
    /// The cursor ends at `(x1, y1)` (only the end point is pushed onto the
    /// point history).
    ///
    /// # Arguments
    ///
    /// * `x0`, `y0`, `x1`, `y1`: the centres of the two rounded ends, in
    ///   logical units relative to the graphics origin.
    /// * `width`: the full thickness in logical units (the ends are
    ///   semicircles of radius `width / 2`). Its sign is ignored.
    ///
    /// # BBC BASIC
    ///
    /// No equivalent: BBC lines are one pixel wide.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1); // MODE 1: one pixel is 4×4 logical units
    /// s.gcol(0, 2).thick_line(400, 512, 800, 512, 40); // reaches 20 units each side
    /// assert_eq!(s.pixel_at(600, 530), Some(2)); // pixel centre 18 units above
    /// assert_eq!(s.pixel_at(600, 540), Some(0)); // pixel centre 30 units above
    /// assert_eq!(s.pixel_at(815, 512), Some(2)); // the rounded end cap
    /// assert_eq!(s.cursor(), (800.0, 512.0));
    /// ```
    pub fn thick_line(
        &mut self,
        x0: impl Coord,
        y0: impl Coord,
        x1: impl Coord,
        y1: impl Coord,
        width: impl Coord,
    ) -> &mut Self {
        self.thick_polyline(&[(x0.f(), y0.f()), (x1.f(), y1.f())], width)
    }

    /// Draws connected thick segments through `pts` with rounded ends and
    /// joins, plotting each pixel once.
    ///
    /// The union of one [`thick_line`](Screen::thick_line) capsule per pair
    /// of consecutive points: every pixel whose centre lies within
    /// `width / 2` logical units of any segment. Overlaps at the joins are
    /// plotted once, so EOR thick lines are clean. One point gives a filled
    /// disc of diameter `width`; no points draws nothing and leaves the
    /// point history alone. The path is not closed.
    ///
    /// The cursor ends at the last point (only it is pushed onto the point
    /// history). Foreground paint and action; clipped to the graphics window.
    ///
    /// # Arguments
    ///
    /// * `pts`: the centre line, in logical units relative to the origin.
    /// * `width`: the full thickness in logical units; its sign is ignored.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(3, WHITE).thick_polyline(&[(100, 100), (600, 100), (600, 600)], 40);
    /// // The join at (600, 100) is plotted once, so EOR leaves it lit.
    /// assert_eq!(s.pixel_at(600, 100), Some(WHITE));
    /// assert_eq!(s.cursor(), (600.0, 600.0));
    /// ```
    pub fn thick_polyline<P: Point>(&mut self, pts: &[P], width: impl Coord) -> &mut Self {
        let r = width.f().abs() / 2.0;
        let abs: Vec<(f64, f64)> = pts
            .iter()
            .map(|p| {
                let (x, y) = p.xy();
                self.abs(x, y)
            })
            .collect();
        if abs.is_empty() {
            return self;
        }
        let mut set = PixelSet::new(self.gwin);
        let segs: Vec<((f64, f64), (f64, f64))> = if abs.len() == 1 {
            vec![(abs[0], abs[0])]
        } else {
            abs.windows(2).map(|w| (w[0], w[1])).collect()
        };
        for (a, b) in segs {
            let inside = move |x: f64, y: f64| dist_to_segment((x, y), a, b) <= r + 1e-9;
            let bbox = (a.0.min(b.0) - r, a.1.min(b.1) - r, a.0.max(b.0) + r, a.1.max(b.1) + r);
            let mut px = self.region_pixels(bbox, &inside, false);
            if px.is_empty() {
                px.push(self.px_of(a.0, a.1));
            }
            for (x, y) in px {
                set.insert(x, y);
            }
        }
        self.put_set(&set, Ink::Fg);
        let end = *abs.last().unwrap();
        self.push_point(end.0, end.1);
        self
    }

    // ------------------------------------------------------------------
    // Filled shapes
    // ------------------------------------------------------------------

    /// Fills the triangle with corners `(x0, y0)`, `(x1, y1)` and `(x2, y2)`.
    ///
    /// The fill includes every pixel the three edges pass through, so it
    /// meets lines drawn along the same edges without gaps. Corners may be in
    /// any order. Foreground paint and action; clipped to the graphics
    /// window.
    ///
    /// All three corners are pushed onto the point history in order, so
    /// afterwards the cursor is `(x2, y2)`, the previous point `(x1, y1)` and
    /// the one before `(x0, y0)`. A following
    /// [`triangle_to`](Screen::triangle_to) continues a triangle strip from
    /// the last two corners.
    ///
    /// # BBC BASIC
    ///
    /// `MOVE x0, y0 : MOVE x1, y1 : PLOT 85, x2, y2` (the same pixels).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, MAGENTA).triangle_fill(100, 100, 1100, 200, 600, 900);
    /// assert_eq!(s.pixel_at(600, 400), Some(MAGENTA));
    /// assert_eq!(s.pixel_at(100, 900), Some(BLACK));
    /// assert_eq!(s.cursor(), (600.0, 900.0));
    /// ```
    pub fn triangle_fill(
        &mut self,
        x0: impl Coord,
        y0: impl Coord,
        x1: impl Coord,
        y1: impl Coord,
        x2: impl Coord,
        y2: impl Coord,
    ) -> &mut Self {
        self.move_to(x0, y0).move_to(x1, y1).plot(85, x2, y2)
    }

    /// Draws the outline of the triangle with corners `(x0, y0)`, `(x1, y1)`
    /// and `(x2, y2)`.
    ///
    /// A three-point [`polygon`](Screen::polygon): each pixel plotted once,
    /// so it is EOR-safe. Only the first corner is pushed onto the point
    /// history, so the cursor ends at `(x0, y0)`.
    ///
    /// # BBC BASIC
    ///
    /// `MOVE x0, y0 : DRAW x1, y1 : DRAW x2, y2 : DRAW x0, y0`, without
    /// plotting corners twice.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, CYAN).triangle(100, 100, 1100, 100, 600, 900);
    /// assert_eq!(s.pixel_at(600, 100), Some(CYAN));
    /// assert_eq!(s.pixel_at(600, 400), Some(BLACK));
    /// assert_eq!(s.cursor(), (100.0, 100.0));
    /// ```
    pub fn triangle(
        &mut self,
        x0: impl Coord,
        y0: impl Coord,
        x1: impl Coord,
        y1: impl Coord,
        x2: impl Coord,
        y2: impl Coord,
    ) -> &mut Self {
        self.polygon(&[(x0.f(), y0.f()), (x1.f(), y1.f()), (x2.f(), y2.f())])
    }

    /// Pixel bounds covering logical `[x, x+w) × [y, y+h)`.
    ///
    /// Takes origin-relative coordinates and returns `(left, top, right,
    /// bottom)` inclusive pixel columns/rows (y down), or `None` if `w` or
    /// `h` is zero. Negative sizes are normalised. Every pixel whose cell
    /// overlaps the half-open rectangle is included, so it is at least one
    /// pixel in each direction.
    fn rect_px(&self, x: f64, y: f64, w: f64, h: f64) -> Option<(i32, i32, i32, i32)> {
        let (x, w) = if w < 0.0 { (x + w, -w) } else { (x, w) };
        let (y, h) = if h < 0.0 { (y + h, -h) } else { (y, h) };
        if w == 0.0 || h == 0.0 {
            return None;
        }
        let (ax, ay) = self.abs(x, y);
        let (xu, yu) = self.units();
        let c0 = (ax / xu).floor();
        let c1 = ((ax + w) / xu).ceil() - 1.0;
        let r0 = (ay / yu).floor();
        let r1 = ((ay + h) / yu).ceil() - 1.0;
        let c1 = c1.max(c0);
        let r1 = r1.max(r0);
        let hgt = self.spec.height as f64;
        let cl = |v: f64| v.clamp(-1e6, 1e6) as i32;
        Some((cl(c0), cl(hgt - 1.0 - r1), cl(c1), cl(hgt - 1.0 - r0)))
    }

    /// Fills the rectangle covering `[x, x+w) × [y, y+h)`, with `(x, y)` its
    /// bottom-left corner.
    ///
    /// Every pixel whose area overlaps that half-open rectangle is filled:
    /// the left and bottom edges are included and the right and top edges
    /// (`x + w`, `y + h`) excluded. Unlike `PLOT 101`, which includes both
    /// corners, rectangles that share an edge on a pixel boundary therefore
    /// tile without overlapping, and `rect_fill(0, 0, 1280, 1024)` fills
    /// exactly the BBC screen. A rectangle thinner than a pixel still fills
    /// one row or column.
    ///
    /// Foreground paint and action; clipped to the graphics window. The
    /// point `(x, y)` (as given) is pushed onto the point history.
    ///
    /// # Arguments
    ///
    /// * `x`, `y`: a corner, in logical units relative to the origin. With
    ///   positive `w` and `h` it is the bottom-left corner.
    /// * `w`, `h`: width and height in logical units. A negative value
    ///   extends the rectangle left (or down) from `(x, y)` instead, covering
    ///   `[x + w, x)`. If either is zero nothing is drawn (the point history
    ///   is still updated).
    ///
    /// # BBC BASIC
    ///
    /// `MOVE x, y : PLOT 101, x + w - 1, y + h - 1` draws the same pixels for
    /// integer coordinates and positive `w` and `h`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1); // MODE 1: one pixel is 4×4 logical units
    /// s.gcol(0, 2).rect_fill(0, 0, 40, 20); // 10 × 5 pixels
    /// assert_eq!(s.pixels().iter().filter(|&&c| c == 2).count(), 50);
    /// assert_eq!(s.pixel_at(36, 16), Some(2)); // last pixel inside
    /// assert_eq!(s.pixel_at(40, 0), Some(0));  // x + w is excluded
    /// assert_eq!(s.pixel_at(0, 20), Some(0));  // y + h is excluded
    /// ```
    pub fn rect_fill(&mut self, x: impl Coord, y: impl Coord, w: impl Coord, h: impl Coord) -> &mut Self {
        if let Some((x0, y0, x1, y1)) = self.rect_px(x.f(), y.f(), w.f(), h.f()) {
            self.px_rect_fill(x0, y0, x1, y1, Ink::Fg);
        }
        let (ax, ay) = self.abs(x.f(), y.f());
        self.push_point(ax, ay);
        self
    }

    /// Draws a one-pixel outline around the block of pixels
    /// [`rect_fill`](Screen::rect_fill) would fill.
    ///
    /// The outline is the outermost rows and columns of that block, so it
    /// lies *inside* `[x, x+w) × [y, y+h)`; each pixel is plotted once
    /// (EOR-safe). Arguments are as for [`rect_fill`](Screen::rect_fill).
    /// When the rectangle is partly outside the graphics window, only its own
    /// edges are drawn, not the window's edge. The point `(x, y)` is pushed
    /// onto the point history.
    ///
    /// # BBC BASIC
    ///
    /// `MOVE x, y : DRAW x+w-1, y : DRAW x+w-1, y+h-1 : DRAW x, y+h-1 :
    /// DRAW x, y` (which plots the corners twice).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1); // MODE 1: one pixel is 4×4 logical units
    /// s.gcol(0, 3).rect(0, 0, 40, 40); // a 10 × 10 pixel square
    /// assert_eq!(s.pixels().iter().filter(|&&c| c == 3).count(), 36);
    /// assert_eq!(s.pixel_at(36, 36), Some(3)); // top-right corner pixel
    /// assert_eq!(s.pixel_at(20, 20), Some(0)); // hollow
    /// ```
    pub fn rect(&mut self, x: impl Coord, y: impl Coord, w: impl Coord, h: impl Coord) -> &mut Self {
        if let Some((x0, y0, x1, y1)) = self.rect_px(x.f(), y.f(), w.f(), h.f()) {
            let mut set = PixelSet::new(self.gwin);
            for xx in x0..=x1 {
                set.insert(xx, y0);
                set.insert(xx, y1);
            }
            for yy in y0..=y1 {
                set.insert(x0, yy);
                set.insert(x1, yy);
            }
            self.put_set(&set, Ink::Fg);
        }
        let (ax, ay) = self.abs(x.f(), y.f());
        self.push_point(ax, ay);
        self
    }

    /// Fills the polygon with vertices `pts`, using the non-zero winding rule
    /// so self-intersecting outlines are filled solid.
    ///
    /// The polygon is closed automatically (do not repeat the first point).
    /// Vertices snap to the pixels that contain them; the fill covers every
    /// pixel whose centre is inside, *plus* the pixels of the outline edges,
    /// so it matches [`polygon`](Screen::polygon) drawn on the same points.
    /// Each pixel is plotted once (EOR-safe). One or two points give a pixel
    /// or a line; none draws nothing and leaves the point history alone.
    ///
    /// The last vertex is pushed onto the point history. Foreground paint and
    /// action; clipped to the graphics window. For the even-odd rule use
    /// [`polygon_fill_rule`](Screen::polygon_fill_rule).
    ///
    /// # BBC BASIC
    ///
    /// No single `PLOT` code; a convex polygon can be built from `PLOT 85`
    /// triangles.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// // A pentagram: its centre is wound around twice, and non-zero fills it.
    /// let star: Vec<(f64, f64)> = (0..5)
    ///     .map(|i| {
    ///         let a = (90.0 + 144.0 * i as f64).to_radians();
    ///         (640.0 + 400.0 * a.cos(), 512.0 + 400.0 * a.sin())
    ///     })
    ///     .collect();
    /// let mut s = Screen::new(2);
    /// s.gcol(0, YELLOW).polygon_fill(&star);
    /// assert_eq!(s.pixel_at(640, 512), Some(YELLOW));
    /// ```
    pub fn polygon_fill<P: Point>(&mut self, pts: &[P]) -> &mut Self {
        self.polygon_fill_rule(pts, FillRule::NonZero)
    }

    /// Fills the polygon with vertices `pts`, using the given [`FillRule`]
    /// for self-intersecting outlines.
    ///
    /// * [`FillRule::NonZero`]: fills everything the outline winds around,
    ///   and includes the outline edge pixels; exactly
    ///   [`polygon_fill`](Screen::polygon_fill).
    /// * [`FillRule::EvenOdd`]: inside and outside alternate at each
    ///   crossing, so a pentagram gets a pentagon-shaped hole. Only pixels
    ///   whose centres are inside are filled; the outline edges are not added
    ///   (so the fill can be a pixel short of a [`polygon`](Screen::polygon)
    ///   outline on some edges).
    ///
    /// Vertices snap to the pixels containing them. The polygon closes
    /// automatically; each pixel is plotted once. The last vertex is pushed
    /// onto the point history (nothing happens for an empty list).
    /// Foreground paint and action; clipped to the graphics window.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let star: Vec<(f64, f64)> = (0..5)
    ///     .map(|i| {
    ///         let a = (90.0 + 144.0 * i as f64).to_radians();
    ///         (640.0 + 400.0 * a.cos(), 512.0 + 400.0 * a.sin())
    ///     })
    ///     .collect();
    /// let mut s = Screen::new(2);
    /// s.gcol(0, YELLOW).polygon_fill_rule(&star, FillRule::EvenOdd);
    /// assert_eq!(s.pixel_at(640, 512), Some(BLACK)); // the centre is a hole
    /// ```
    pub fn polygon_fill_rule<P: Point>(&mut self, pts: &[P], rule: FillRule) -> &mut Self {
        let abs: Vec<(f64, f64)> = pts
            .iter()
            .map(|p| {
                let (x, y) = p.xy();
                self.abs(x, y)
            })
            .collect();
        self.polygon_abs(&abs, Ink::Fg, rule, rule == FillRule::NonZero);
        if let Some(&(x, y)) = abs.last() {
            self.push_point(x, y);
        }
        self
    }

    /// Draws a circle outline of radius `r` around `(cx, cy)`.
    ///
    /// The centre snaps to the centre of the pixel containing it. The outline
    /// is the set of pixels of the matching [`circle_fill`](Screen::circle_fill)
    /// that have a neighbour (left, right, above or below) outside it, so it
    /// lies just inside radius `r` and each pixel is plotted once. The radius
    /// is in logical units, so circles are round on the displayed picture
    /// even where pixels are not square (MODE 0, 2 and 5). A circle too small
    /// to contain any pixel centre plots the centre pixel.
    ///
    /// The centre is pushed onto the point history. Foreground paint and
    /// action; clipped to the graphics window.
    ///
    /// # Arguments
    ///
    /// * `cx`, `cy`: centre, logical units relative to the origin.
    /// * `r`: radius in logical units; its sign is ignored.
    ///
    /// # BBC BASIC
    ///
    /// Graphics Extension ROM: `MOVE cx, cy : PLOT 149, cx + r, cy` (the same
    /// pixels).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, WHITE).circle(640, 512, 200);
    /// assert_eq!(s.pixel_at(640, 512), Some(BLACK)); // hollow
    /// assert_eq!(s.pixel_at(640, 712), Some(WHITE)); // the top of the rim
    /// assert_eq!(s.cursor(), (640.0, 512.0));
    /// ```
    pub fn circle(&mut self, cx: impl Coord, cy: impl Coord, r: impl Coord) -> &mut Self {
        self.ellipse_rotated(cx, cy, r, r, 0.0, false)
    }

    /// Fills a circle of radius `r` around `(cx, cy)`.
    ///
    /// Covers every pixel whose centre lies within `r` logical units of the
    /// centre, which itself snaps to the centre of the pixel containing
    /// `(cx, cy)`. Round on the displayed picture in every mode. Each pixel
    /// is plotted once; a circle too small to contain any pixel centre plots
    /// the centre pixel. The centre is pushed onto the point history.
    /// Foreground paint and action; clipped to the graphics window.
    ///
    /// # Arguments
    ///
    /// * `cx`, `cy`: centre, logical units relative to the origin.
    /// * `r`: radius in logical units; its sign is ignored.
    ///
    /// # BBC BASIC
    ///
    /// Graphics Extension ROM: `MOVE cx, cy : PLOT 157, cx + r, cy` (the same
    /// pixels).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, YELLOW).circle_fill(640, 512, 100);
    /// assert_eq!(s.pixel_at(640, 512), Some(YELLOW));
    /// assert_eq!(s.pixel_at(700, 560), Some(YELLOW)); // about 77 units out
    /// assert_eq!(s.pixel_at(760, 512), Some(BLACK));  // beyond the radius
    /// ```
    pub fn circle_fill(&mut self, cx: impl Coord, cy: impl Coord, r: impl Coord) -> &mut Self {
        self.ellipse_rotated(cx, cy, r, r, 0.0, true)
    }

    /// Draws an axis-aligned ellipse outline centred on `(cx, cy)`.
    ///
    /// `rx` is the horizontal semi-axis (half the width) and `ry` the
    /// vertical one, in logical units; signs are ignored. The outline is the
    /// edge of [`ellipse_fill`](Screen::ellipse_fill), as for
    /// [`circle`](Screen::circle). The centre snaps to a pixel centre and is
    /// pushed onto the point history.
    ///
    /// # BBC BASIC
    ///
    /// Graphics Extension ROM:
    /// `MOVE cx, cy : MOVE cx + rx, cy : PLOT 197, cx, cy + ry` (the same
    /// pixels).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, GREEN).ellipse(640, 512, 400, 100);
    /// assert_eq!(s.pixel_at(640, 512), Some(BLACK)); // hollow
    /// ```
    pub fn ellipse(&mut self, cx: impl Coord, cy: impl Coord, rx: impl Coord, ry: impl Coord) -> &mut Self {
        self.ellipse_rotated(cx, cy, rx, ry, 0.0, false)
    }

    /// Fills an axis-aligned ellipse centred on `(cx, cy)`.
    ///
    /// Covers every pixel whose centre satisfies
    /// `((x − cx) / rx)² + ((y − cy) / ry)² ≤ 1`, with the centre snapped to
    /// a pixel centre. `rx` is the horizontal semi-axis and `ry` the vertical
    /// one, in logical units; signs are ignored. The centre is pushed onto
    /// the point history.
    ///
    /// # BBC BASIC
    ///
    /// Graphics Extension ROM:
    /// `MOVE cx, cy : MOVE cx + rx, cy : PLOT 205, cx, cy + ry` (the same
    /// pixels).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, GREEN).ellipse_fill(640, 512, 400, 100);
    /// assert_eq!(s.pixel_at(950, 512), Some(GREEN)); // inside: wide...
    /// assert_eq!(s.pixel_at(640, 650), Some(BLACK)); // ...but not tall
    /// ```
    pub fn ellipse_fill(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        rx: impl Coord,
        ry: impl Coord,
    ) -> &mut Self {
        self.ellipse_rotated(cx, cy, rx, ry, 0.0, true)
    }

    /// Draws an ellipse rotated `angle` degrees anticlockwise, outlined or
    /// filled.
    ///
    /// Before rotation the `rx` semi-axis is horizontal and `ry` vertical;
    /// the rotation turns the `rx` axis to point at `angle` degrees
    /// anticlockwise from east (0 = horizontal, 90 = vertical). Fill and
    /// outline rules are those of [`ellipse_fill`](Screen::ellipse_fill) and
    /// [`ellipse`](Screen::ellipse). The centre snaps to a pixel centre and
    /// is pushed onto the point history. Foreground paint and action; clipped
    /// to the graphics window.
    ///
    /// # Arguments
    ///
    /// * `cx`, `cy`: centre, logical units relative to the origin.
    /// * `rx`, `ry`: semi-axes in logical units (signs ignored).
    /// * `angle`: rotation in degrees, anticlockwise (y is up); any value,
    ///   including negative.
    /// * `fill`: `true` to fill, `false` for the outline.
    ///
    /// # BBC BASIC
    ///
    /// No exact equivalent: the Graphics Extension ROM's ellipses
    /// (`PLOT 197`/`205`) can be sheared sideways but not rotated.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, RED).ellipse_rotated(640, 512, 300, 30, 45, true); // tilted up to the right
    /// assert_eq!(s.pixel_at(800, 672), Some(RED));
    /// assert_eq!(s.pixel_at(800, 352), Some(BLACK));
    /// ```
    pub fn ellipse_rotated(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        rx: impl Coord,
        ry: impl Coord,
        angle: impl Coord,
        fill: bool,
    ) -> &mut Self {
        let c = self.abs(cx.f(), cy.f());
        self.ellipse_abs(c, rx.f(), ry.f(), angle.f().to_radians(), Ink::Fg, fill);
        self.push_point(c.0, c.1);
        self
    }

    /// Draws an arc of the circle of radius `r` around `(cx, cy)`, from
    /// `start` to `end` degrees, anticlockwise from east.
    ///
    /// Angles are measured as on a maths graph: 0° points right (east), 90°
    /// up, 180° left, 270° down. The arc runs *anticlockwise* from `start`
    /// to `end`, so `arc(.., 300, 60)` is the 120° arc through east, not the
    /// 240° one. Equal angles (modulo 360) draw the whole circle. Angles may
    /// be negative or above 360.
    ///
    /// The pixels are those of the [`circle`](Screen::circle) outline whose
    /// centres lie within the angle range. The centre snaps to a pixel centre
    /// and is pushed onto the point history. Foreground paint and action;
    /// clipped to the graphics window.
    ///
    /// # Arguments
    ///
    /// * `cx`, `cy`: centre, logical units relative to the origin.
    /// * `r`: radius in logical units; its sign is ignored.
    /// * `start`, `end`: angles in degrees, anticlockwise from east.
    ///
    /// # BBC BASIC
    ///
    /// Graphics Extension ROM: `MOVE cx, cy : MOVE sx, sy : PLOT 165, ex, ey`,
    /// where `(sx, sy)` is the start point on the circle (it sets the radius
    /// too) and `(ex, ey)` any point in the direction of the end angle.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, WHITE).arc(640, 512, 200, 0, 180); // the top half
    /// assert_eq!(s.pixel_at(640, 712), Some(WHITE)); // top of the circle
    /// assert_eq!(s.pixel_at(640, 312), Some(BLACK)); // bottom half not drawn
    /// ```
    pub fn arc(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        r: impl Coord,
        start: impl Coord,
        end: impl Coord,
    ) -> &mut Self {
        self.arc_kind(cx, cy, r, start, end, ArcKind::Arc)
    }

    /// Fills a pie slice (sector) of the circle of radius `r` around
    /// `(cx, cy)`, from `start` to `end` degrees.
    ///
    /// Covers every pixel whose centre is inside the circle and within the
    /// angle range, which runs *anticlockwise* from `start` to `end`, with 0°
    /// pointing east and 90° north. Equal angles fill the whole disc. If no
    /// pixel centre qualifies, the centre pixel is plotted. The centre snaps
    /// to a pixel centre and is pushed onto the point history. Foreground
    /// paint and action; clipped to the graphics window.
    ///
    /// Arguments are as for [`arc`](Screen::arc).
    ///
    /// # BBC BASIC
    ///
    /// Graphics Extension ROM: `MOVE cx, cy : MOVE sx, sy : PLOT 181, ex, ey`
    /// (see [`arc`](Screen::arc)).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, RED).sector(640, 512, 200, 0, 90); // the top-right quarter
    /// assert_eq!(s.pixel_at(700, 600), Some(RED));
    /// assert_eq!(s.pixel_at(580, 420), Some(BLACK));
    /// ```
    pub fn sector(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        r: impl Coord,
        start: impl Coord,
        end: impl Coord,
    ) -> &mut Self {
        self.arc_kind(cx, cy, r, start, end, ArcKind::Sector)
    }

    /// Fills the region between an arc and its chord (a circular segment).
    ///
    /// The arc runs anticlockwise from `start` to `end` degrees (0° east, 90°
    /// north). The chord joins the arc's two ends; the filled region is the
    /// part of the disc on the same side of the chord as the arc, so arcs
    /// over 180° give more than half the disc. Equal angles fill the whole
    /// disc. If no pixel centre qualifies, the pixel at the middle of the arc
    /// is plotted. The centre snaps to a pixel centre and is pushed onto the
    /// point history. Foreground paint and action; clipped to the graphics
    /// window.
    ///
    /// Arguments are as for [`arc`](Screen::arc).
    ///
    /// # BBC BASIC
    ///
    /// Graphics Extension ROM: `MOVE cx, cy : MOVE sx, sy : PLOT 173, ex, ey`
    /// (see [`arc`](Screen::arc)).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, BLUE).segment(640, 512, 200, 0, 180); // the top half-disc
    /// assert_eq!(s.pixel_at(640, 600), Some(BLUE));
    /// assert_eq!(s.pixel_at(640, 400), Some(BLACK));
    /// ```
    pub fn segment(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        r: impl Coord,
        start: impl Coord,
        end: impl Coord,
    ) -> &mut Self {
        self.arc_kind(cx, cy, r, start, end, ArcKind::Segment)
    }

    /// Shared body of [`arc`](Screen::arc), [`sector`](Screen::sector) and
    /// [`segment`](Screen::segment): converts degrees to radians, draws, and
    /// pushes the centre.
    fn arc_kind(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        r: impl Coord,
        start: impl Coord,
        end: impl Coord,
        kind: ArcKind,
    ) -> &mut Self {
        let c = self.abs(cx.f(), cy.f());
        self.arc_abs(c, r.f(), start.f().to_radians(), end.f().to_radians(), kind, Ink::Fg);
        self.push_point(c.0, c.1);
        self
    }

    /// Draws a regular polygon with `n` sides, outlined or filled.
    ///
    /// The vertices lie on a circle of radius `r` around `(cx, cy)`, at
    /// angles `rotation + i × 360° / n` measured anticlockwise from east. So
    /// with `rotation = 0` a vertex points due east: a square looks like a
    /// diamond (use 45 for an upright square) and a triangle points right
    /// (use 90 for one pointing up). Outlines are drawn with
    /// [`polygon`](Screen::polygon) and fills with
    /// [`polygon_fill`](Screen::polygon_fill), so each pixel is plotted once.
    ///
    /// The point history gets the first vertex (outline) or the last vertex
    /// (fill), as those methods push.
    ///
    /// # Arguments
    ///
    /// * `cx`, `cy`: centre, logical units relative to the origin.
    /// * `r`: distance from the centre to each vertex, in logical units.
    /// * `n`: number of sides; values below 3 are treated as 3.
    /// * `rotation`: angle of the first vertex in degrees, anticlockwise from
    ///   east.
    /// * `fill`: `true` to fill, `false` for the outline.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, CYAN).regular_polygon(640, 512, 300, 6, 0, true); // a hexagon
    /// assert_eq!(s.pixel_at(920, 512), Some(CYAN)); // near the east vertex
    /// assert_eq!(s.pixel_at(640, 800), Some(BLACK)); // the top is a flat edge
    /// ```
    pub fn regular_polygon(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        r: impl Coord,
        n: u32,
        rotation: impl Coord,
        fill: bool,
    ) -> &mut Self {
        let (cx, cy, r, rot) = (cx.f(), cy.f(), r.f(), rotation.f().to_radians());
        let n = n.max(3);
        let pts: Vec<(f64, f64)> = (0..n)
            .map(|i| {
                let a = rot + i as f64 * std::f64::consts::TAU / n as f64;
                (cx + r * a.cos(), cy + r * a.sin())
            })
            .collect();
        if fill {
            self.polygon_fill(&pts)
        } else {
            self.polygon(&pts)
        }
    }

    /// Draws a star with `points` tips, outlined or filled.
    ///
    /// The outline alternates between tips at radius `outer` and notches at
    /// radius `inner`, `2 × points` vertices in all, going anticlockwise.
    /// The first tip is at `rotation + 90` degrees, so `rotation = 0` points
    /// a tip straight up. Outlines use [`polygon`](Screen::polygon) and fills
    /// [`polygon_fill`](Screen::polygon_fill), so each pixel is plotted once.
    ///
    /// The point history gets the first tip (outline) or the last vertex, a
    /// notch (fill).
    ///
    /// # Arguments
    ///
    /// * `cx`, `cy`: centre, logical units relative to the origin.
    /// * `outer`: distance from the centre to each tip, in logical units.
    /// * `inner`: distance from the centre to each notch between tips. Equal
    ///   to `outer` gives a regular polygon with `2 × points` sides.
    /// * `points`: number of tips; values below 2 are treated as 2.
    /// * `rotation`: degrees anticlockwise; 0 puts a tip at the top.
    /// * `fill`: `true` to fill, `false` for the outline.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, YELLOW).star(640, 512, 300, 100, 5, 0, true);
    /// assert_eq!(s.pixel_at(640, 790), Some(YELLOW)); // the top tip
    /// assert_eq!(s.pixel_at(640, 250), Some(BLACK));  // a notch at the bottom
    /// ```
    #[allow(clippy::too_many_arguments)]
    pub fn star(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        outer: impl Coord,
        inner: impl Coord,
        points: u32,
        rotation: impl Coord,
        fill: bool,
    ) -> &mut Self {
        let (cx, cy, ro, ri) = (cx.f(), cy.f(), outer.f(), inner.f());
        let n = points.max(2) * 2;
        let rot = rotation.f().to_radians() + std::f64::consts::FRAC_PI_2;
        let pts: Vec<(f64, f64)> = (0..n)
            .map(|i| {
                let a = rot + i as f64 * std::f64::consts::TAU / n as f64;
                let r = if i % 2 == 0 { ro } else { ri };
                (cx + r * a.cos(), cy + r * a.sin())
            })
            .collect();
        if fill {
            self.polygon_fill(&pts)
        } else {
            self.polygon(&pts)
        }
    }

    // ------------------------------------------------------------------
    // Curves
    // ------------------------------------------------------------------

    /// Draws a cubic Bézier curve from `p0` to `p3` with control points `p1`
    /// and `p2`.
    ///
    /// The curve is `B(t) = (1−t)³·p0 + 3(1−t)²t·p1 + 3(1−t)t²·p2 + t³·p3`
    /// for `t` from 0 to 1. It starts at `p0` heading towards `p1` and ends
    /// at `p3` arriving from the direction of `p2`, but does not usually pass
    /// through `p1` or `p2`.
    ///
    /// It is drawn as a [`polyline`](Screen::polyline) of evenly spaced `t`
    /// values (from [`bezier_points`](crate::geom::bezier_points)), so each
    /// pixel is plotted once. The number of segments is the length of the
    /// control polygon `p0→p1→p2→p3` in pixels divided by 3, rounded up, and
    /// kept between 4 and 400. The cursor ends at `p3`.
    ///
    /// All four points are logical units relative to the origin and must be
    /// the same [`Point`] type.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, WHITE).bezier((100, 100), (100, 900), (1100, 900), (1100, 100));
    /// assert_eq!(s.pixel_at(100, 100), Some(WHITE));  // starts at p0
    /// assert_eq!(s.pixel_at(600, 696), Some(WHITE));  // near B(0.5) = (600, 700)
    /// assert_eq!(s.pixel_at(100, 900), Some(BLACK));  // control points are not on it
    /// assert_eq!(s.cursor(), (1100.0, 100.0));
    /// ```
    pub fn bezier<P: Point>(&mut self, p0: P, p1: P, p2: P, p3: P) -> &mut Self {
        let pts = crate::geom::bezier_points(p0.xy(), p1.xy(), p2.xy(), p3.xy(), self.curve_steps(&[p0.xy(), p1.xy(), p2.xy(), p3.xy()]));
        self.polyline(&pts)
    }

    /// Draws a quadratic Bézier curve from `p0` to `p2` with control point
    /// `p1`.
    ///
    /// The curve is `B(t) = (1−t)²·p0 + 2(1−t)t·p1 + t²·p2` for `t` from 0
    /// to 1: it leaves `p0` heading towards `p1` and arrives at `p2` from the
    /// direction of `p1`. Drawn as a [`polyline`](Screen::polyline) of evenly
    /// spaced `t` values; the segment count is the length of `p0→p1→p2` in
    /// pixels divided by 3, rounded up, between 4 and 400. The cursor ends at
    /// `p2`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, GREEN).quad_bezier((100, 100), (640, 900), (1180, 100));
    /// // B(0.5) = (640, 500): halfway between the control point and the chord.
    /// assert_eq!(s.pixel_at(640, 496), Some(GREEN));
    /// assert_eq!(s.cursor(), (1180.0, 100.0));
    /// ```
    pub fn quad_bezier<P: Point>(&mut self, p0: P, p1: P, p2: P) -> &mut Self {
        let (a, b, c) = (p0.xy(), p1.xy(), p2.xy());
        let n = self.curve_steps(&[a, b, c]);
        let pts: Vec<(f64, f64)> = (0..=n)
            .map(|i| {
                let t = i as f64 / n as f64;
                let u = 1.0 - t;
                (u * u * a.0 + 2.0 * u * t * b.0 + t * t * c.0, u * u * a.1 + 2.0 * u * t * b.1 + t * t * c.1)
            })
            .collect();
        self.polyline(&pts)
    }

    /// Draws a smooth Catmull–Rom spline that passes through every point in
    /// `pts`.
    ///
    /// Between each pair of neighbouring points the curve is a cubic whose
    /// direction at each point is parallel to the line joining that point's
    /// neighbours, so it flows smoothly through all of them (the end points
    /// use themselves as their missing neighbour). Each span is drawn as 12
    /// straight segments, via [`catmull_rom`](crate::geom::catmull_rom) and
    /// [`polyline`](Screen::polyline), so each pixel is plotted once. With
    /// fewer than 3 points the points are joined with straight lines.
    ///
    /// The cursor ends at the last point; an empty list draws nothing.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let pts = [(0, 500), (300, 700), (600, 300), (1279, 500)];
    /// let mut s = Screen::new(2);
    /// s.gcol(0, MAGENTA).spline(&pts);
    /// for (x, y) in pts {
    ///     assert_eq!(s.pixel_at(x, y), Some(MAGENTA)); // passes through every point
    /// }
    /// assert_eq!(s.cursor(), (1279.0, 500.0));
    /// ```
    pub fn spline<P: Point>(&mut self, pts: &[P]) -> &mut Self {
        let p: Vec<(f64, f64)> = pts.iter().map(|q| q.xy()).collect();
        let steps = 12;
        let out = crate::geom::catmull_rom(&p, steps);
        self.polyline(&out)
    }

    /// Draws a chain or cable hanging between `a` and `b`, `slack` logical
    /// units longer than the straight distance between them.
    ///
    /// The curve is a true catenary, `y = c + k·cosh((x − x0) / k)`, the shape
    /// of a uniform chain under gravity (y is up, so it sags downwards). Its
    /// ends are pinned exactly at `a` and `b`, which may be at different
    /// heights; the lowest point may then lie beyond the lower end, so the
    /// chain hangs without a dip. It is drawn as a
    /// [`polyline`](Screen::polyline) of 48 segments (see
    /// [`catenary_points`](crate::geom::catenary_points)). Great for telegraph
    /// wires and suspension bridges.
    ///
    /// The cursor ends at `b`.
    ///
    /// # Arguments
    ///
    /// * `a`, `b`: the two ends, in logical units relative to the origin.
    /// * `slack`: extra length in logical units. The chain's length is
    ///   `|ab| + slack`; for a level span of width `w` the sag is roughly
    ///   `√(3·w·slack / 8)` when `slack` is small. A `slack` of 0 or less, or
    ///   ends directly above one another, give a straight line.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, WHITE).catenary((100, 800), (1100, 800), 300);
    /// assert_eq!(s.pixel_at(100, 800), Some(WHITE));  // pinned at the ends
    /// assert_eq!(s.pixel_at(600, 800), Some(BLACK));  // sags well below them
    /// assert_eq!(s.cursor(), (1100.0, 800.0));
    /// ```
    pub fn catenary<P: Point>(&mut self, a: P, b: P, slack: impl Coord) -> &mut Self {
        let pts = crate::geom::catenary_points(a.xy(), b.xy(), slack.f(), 48);
        self.polyline(&pts)
    }

    /// Segment count for a Bézier with control polygon `ctrl`: its length in
    /// pixels divided by 3, rounded up, clamped to `4..=400`.
    fn curve_steps(&self, ctrl: &[(f64, f64)]) -> usize {
        let (xu, yu) = self.units();
        let len: f64 = ctrl.windows(2).map(|w| ((w[1].0 - w[0].0) / xu).hypot((w[1].1 - w[0].1) / yu)).sum();
        (len / 3.0).ceil().clamp(4.0, 400.0) as usize
    }

    // ------------------------------------------------------------------
    // Fills
    // ------------------------------------------------------------------

    /// Bucket fill: repaints the area of the same colour as the pixel at
    /// `(x, y)`.
    ///
    /// Starting from the pixel containing `(x, y)`, fills every pixel of the
    /// same logical colour that can be reached by steps left, right, up or
    /// down (4-connected, so a diagonal one-pixel line is a wall), without
    /// leaving the graphics window. The area is found before anything is
    /// painted, so patterned paints and EOR fills work, and filling with the
    /// colour already there is harmless. Nothing is drawn if the seed is off
    /// screen or outside the graphics window. The seed point is pushed onto
    /// the point history.
    ///
    /// # BBC BASIC
    ///
    /// Graphics Extension ROM `PLOT 133, x, y` floods an area of the
    /// *background* colour; `fill` floods whatever colour the seed pixel has,
    /// so the two match when that is the graphics background colour.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, WHITE).circle(640, 512, 200)
    ///     .gcol(0, RED).fill(640, 512);   // fill the inside of the ring
    /// assert_eq!(s.pixel_at(640, 512), Some(RED));
    /// assert_eq!(s.pixel_at(100, 100), Some(BLACK)); // outside the ring untouched
    /// ```
    pub fn fill(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        let (ax, ay) = self.abs(x.f(), y.f());
        let (px, py) = self.px_of(ax, ay);
        if let Some(c) = self.get_px(px, py) {
            self.flood(px, py, |v| v == c, Ink::Fg);
        }
        self.push_point(ax, ay);
        self
    }

    /// Flood fills outwards from `(x, y)` until reaching pixels of colour
    /// `boundary`.
    ///
    /// Fills every pixel that is *not* `boundary` and can be reached from the
    /// pixel containing `(x, y)` by steps left, right, up or down, without
    /// leaving the graphics window. Unlike [`fill`](Screen::fill), it fills
    /// over areas of several different colours. `boundary` is wrapped to the
    /// mode's colour count. Nothing is drawn if the seed pixel is itself
    /// `boundary` or outside the graphics window. The area is found before
    /// painting, so patterns and EOR work. The seed point is pushed onto the
    /// point history.
    ///
    /// # BBC BASIC
    ///
    /// Graphics Extension ROM `PLOT 141, x, y` floods up to the current
    /// *foreground* colour; `fill_to(x, y, c)` is the same when `c` is that
    /// colour.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, WHITE).circle(640, 512, 200)
    ///     .gcol(0, GREEN).rect_fill(600, 480, 80, 80)   // a green island inside
    ///     .gcol(0, BLUE).fill_to(640, 400, WHITE);      // floods over the island too
    /// assert_eq!(s.pixel_at(640, 512), Some(BLUE));
    /// assert_eq!(s.pixel_at(100, 100), Some(BLACK));
    /// ```
    pub fn fill_to(&mut self, x: impl Coord, y: impl Coord, boundary: u8) -> &mut Self {
        let (ax, ay) = self.abs(x.f(), y.f());
        let (px, py) = self.px_of(ax, ay);
        let b = self.spec.wrap_colour(boundary as u32);
        self.flood(px, py, |v| v != b, Ink::Fg);
        self.push_point(ax, ay);
        self
    }
}

/// Distance from point `p` to the segment `a`–`b` (to `a` if they coincide).
pub(crate) fn dist_to_segment(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let l2 = dx * dx + dy * dy;
    let t = if l2 == 0.0 { 0.0 } else { (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / l2).clamp(0.0, 1.0) };
    let (qx, qy) = (a.0 + t * dx, a.1 + t * dy);
    (p.0 - qx).hypot(p.1 - qy)
}

#[cfg(test)]
mod tests {
    use crate::prelude::*;

    #[test]
    fn eor_path_plots_joins_once_even_with_long_segments() {
        let mut s = Screen::new(1);
        s.gcol(3, 1).polyline(&[(100, 100), (200, 100), (100_000, 100)]);
        assert_eq!(s.pixel_at(150, 100), Some(1));
        assert_eq!(s.pixel_at(200, 100), Some(1), "join pixel toggled twice");
        assert_eq!(s.pixel_at(1200, 100), Some(1));
    }

    #[test]
    fn eor_closed_path_keeps_its_start_pixel() {
        let mut s = Screen::new(1);
        s.gcol(3, 1).polygon(&[(100, 100), (900, 100), (900, 700), (100, 700)]);
        assert_eq!(s.pixel_at(100, 100), Some(1));
        assert_eq!(s.pixel_at(900, 700), Some(1));
        assert_eq!(s.pixel_at(500, 400), Some(0));
    }
}
