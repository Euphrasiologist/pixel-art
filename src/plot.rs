//! BBC BASIC's `PLOT k,x,y` and the primitives behind it.
//!
//! On the BBC Micro almost all graphics go through one statement,
//! `PLOT k,x,y` (sent to the VDU driver as `VDU 25,k,x;y;`). The number
//! `k` (0–255) says *what* to draw and *how*, and (`x`, `y`) is a point.
//! Even `MOVE x,y` and `DRAW x,y` are just `PLOT 4,x,y` and `PLOT 5,x,y`.
//! [`Screen::plot`] implements codes 0–207 as a BBC Micro with the Graphics
//! Extension ROM (GXR) fitted does them, which is what BBC Micro Bot runs.
//! The convenience methods in [`draw`](crate::draw) are built on the same
//! primitives.
//!
//! # The point history
//!
//! The screen remembers the last points visited, in absolute logical
//! coordinates (so a later change of origin does not move them). Shapes
//! are defined by these points and the new one, which this documentation
//! calls:
//!
//! * `new`: the point given to this PLOT;
//! * `cur`: the graphics cursor, the point visited last
//!   ([`Screen::cursor`]);
//! * `prev`: the point visited before `cur`.
//!
//! After a PLOT, whatever it drew (even nothing), `new` joins the history:
//! the old `cur` becomes `prev` and `new` becomes `cur`. The one exception
//! is a horizontal line fill that fills something (see below). Other
//! methods that move the graphics cursor add to the same history.
//!
//! # The code `k`
//!
//! `k` is made of three fields:
//!
//! | Field       | Meaning                                                      |
//! |-------------|--------------------------------------------------------------|
//! | `k AND 3`   | colour: 0 move only, 1 foreground, 2 inverse, 3 background   |
//! | `k AND 4`   | 0: `x`, `y` relative to the cursor; 4: absolute              |
//! | `k AND &F8` | the shape group: 0, 8, 16, …, 248 (see the table below)      |
//!
//! **Colour, `k AND 3`:**
//!
//! * 0, *move*: nothing is drawn, whatever the group, but the point still
//!   joins the history. This is how you set up `cur` and `prev` before a
//!   triangle, arc, ellipse and so on.
//! * 1, *foreground*: plot with the graphics foreground colour or pattern
//!   and its GCOL action (set by `GCOL a,c` with `c` below 128; see
//!   [`Screen::gcol`]).
//! * 2, *logical inverse*: invert each pixel's colour number, ignoring the
//!   colours and actions: when the number of colours is a power of two `c`
//!   becomes `c XOR (colours − 1)`, otherwise `colours − 1 − c`.
//! * 3, *background*: plot with the graphics background colour or pattern
//!   and its GCOL action (set by `GCOL a,c` with `c` of 128 or more).
//!
//! **Relative or absolute, `k AND 4`:**
//!
//! * 0, *relative*: `new` = `cur` + (`x`, `y`); the origin doesn't matter.
//! * 4, *absolute*: `new` = (`x`, `y`) measured from the graphics origin
//!   ([`Screen::origin`], `VDU 29`).
//!
//! So within each group of eight codes: +0 move relative, +1 foreground
//! relative, +2 inverse relative, +3 background relative, +4 move absolute,
//! +5 foreground absolute, +6 inverse absolute, +7 background absolute. The
//! most common codes are 4 (`MOVE`) and the "+5" ones: 5 (`DRAW`), 69
//! (point), 85 (triangle), 101 (rectangle), 157 (filled circle) and so on.
//!
//! # Shape groups
//!
//! | `k`     | Shape                                         | Points used                     |
//! |---------|-----------------------------------------------|---------------------------------|
//! | 0–7     | solid line                                    | `cur` to `new`                  |
//! | 8–15    | solid line, last point omitted                | `cur` to `new`                  |
//! | 16–23   | dotted line, pattern restarted                | `cur` to `new`                  |
//! | 24–31   | dotted line, last point omitted, restarted    | `cur` to `new`                  |
//! | 32–39   | solid line, first point omitted               | `cur` to `new`                  |
//! | 40–47   | solid line, both end points omitted           | `cur` to `new`                  |
//! | 48–55   | dotted line, first point omitted, continued   | `cur` to `new`                  |
//! | 56–63   | dotted line, both ends omitted, continued     | `cur` to `new`                  |
//! | 64–71   | single point                                  | `new`                           |
//! | 72–79   | line fill left and right over background      | starts at `new`                 |
//! | 80–87   | filled triangle                               | `prev`, `cur`, `new`            |
//! | 88–95   | line fill right up to background              | starts at `new`                 |
//! | 96–103  | filled rectangle                              | corners `cur`, `new`            |
//! | 104–111 | line fill left and right up to foreground     | starts at `new`                 |
//! | 112–119 | filled parallelogram                          | `prev`, `cur`, `new` (+ 4th)    |
//! | 120–127 | line fill right over foreground               | starts at `new`                 |
//! | 128–135 | flood fill over background                    | starts at `new`                 |
//! | 136–143 | flood fill up to foreground                   | starts at `new`                 |
//! | 144–151 | circle outline                                | centre `cur`, through `new`     |
//! | 152–159 | filled circle                                 | centre `cur`, through `new`     |
//! | 160–167 | arc, anticlockwise                            | centre `prev`, `cur` to `new`   |
//! | 168–175 | filled segment (arc and chord)                | centre `prev`, `cur` to `new`   |
//! | 176–183 | filled sector (pie slice)                     | centre `prev`, `cur` to `new`   |
//! | 184–191 | block move (`k AND 3` = 1) or copy (2 or 3)   | source `prev`–`cur`, to `new`   |
//! | 192–199 | ellipse outline                               | centre `prev`, `cur`, top `new` |
//! | 200–207 | filled ellipse                                | centre `prev`, `cur`, top `new` |
//! | 208–255 | not implemented: nothing drawn                | `new`                           |
//!
//! Groups 96 and up came from the Acorn Graphics Extension ROM (GXR) and
//! the Master's built-in graphics; BBC Micro Bot runs with the GXR fitted.
//!
//! ## Lines (0–63)
//!
//! A straight line from the pixel containing `cur` to the pixel containing
//! `new`, each pixel plotted once. The groups differ in two ways:
//!
//! * *Omitted ends*: the first pixel (at `cur`), the last pixel (at `new`)
//!   or both are not plotted. Drawing a polyline with "last point omitted"
//!   plots each shared corner once, which matters when plotting with EOR.
//! * *Dotted*: only pixels where the dot pattern has a 1 bit are plotted
//!   (set with [`Screen::set_dot_pattern`] or `VDU 23,6`; the default &AA
//!   plots every other pixel; see also [`Screen::set_dot_length`]). Every
//!   pixel along the line, plotted or not and omitted ends included, uses
//!   one step of the pattern. Groups 16 and 24 restart the pattern at the
//!   start of the line; groups 48 and 56 carry on from where the previous
//!   dotted line stopped, so a dotted polyline keeps an even rhythm.
//!
//! Very long lines (more than 4 × (width + height) pixels) are clipped to
//! the graphics window before they are drawn.
//!
//! ## Points (64–71)
//!
//! The single pixel containing `new`.
//!
//! ## Horizontal line fills (72–79, 88–95, 104–111, 120–127)
//!
//! Starting at the pixel containing `new`, fill along that row while the
//! pixels pass a colour test, stopping at the edge of the graphics window.
//! "Background" and "foreground" mean the colour numbers of the graphics
//! background and foreground (for a pattern, its first cell). If the
//! starting pixel fails the test, or is outside the graphics window,
//! nothing is drawn.
//!
//! | `k`     | Direction      | Fills pixels that are      | BBC name                       |
//! |---------|----------------|----------------------------|--------------------------------|
//! | 72–79   | left and right | the background colour      | to non-background              |
//! | 88–95   | right only     | not the background colour  | right to background            |
//! | 104–111 | left and right | not the foreground colour  | to foreground                  |
//! | 120–127 | right only     | the foreground colour      | right to non-foreground        |
//!
//! When a run is filled, the history gets the centre of its left end pixel
//! and then of its right end pixel instead of `new`, so afterwards `prev`
//! is the left end and `cur` the right end. If nothing is filled, `new`
//! joins the history as usual.
//!
//! ## Triangles (80–87)
//!
//! The filled triangle with corners `prev`, `cur` and `new`, including every
//! pixel its edges pass through, so it meets lines drawn along the same
//! edges, and neighbouring triangles, without gaps. Each pixel is plotted
//! once. Repeating PLOT 85 draws a strip of triangles, each sharing an edge
//! with the one before: two make a rectangle.
//!
//! ## Rectangles (96–103)
//!
//! The filled, axis-aligned rectangle with opposite corners at `cur` and
//! `new`, including both corner pixels.
//!
//! ## Parallelograms (112–119)
//!
//! The filled parallelogram with corners `prev`, `cur`, `new` and a fourth
//! corner at `prev + new − cur` (the corner opposite `cur`), edges included.
//!
//! ## Flood fills (128–143)
//!
//! Fill the region of pixels joined to the pixel containing `new` (through
//! their edges, not their corners), within the graphics window:
//!
//! * 128–135: the region of pixels in the graphics background colour (BBC:
//!   "flood fill to non-background").
//! * 136–143: the region of pixels *not* in the graphics foreground colour,
//!   so it stops at a foreground-coloured boundary (BBC: "flood fill to
//!   foreground").
//!
//! If the starting pixel is not part of such a region, nothing happens. The
//! whole region is found before any pixel is painted, so filling with a
//! pattern, EOR or the inverse works.
//!
//! ## Circles (144–159)
//!
//! A circle centred on `cur` and passing through `new`: its radius is the
//! distance from `cur` to `new` in logical units. With a relative code
//! `new` = `cur` + (`x`, `y`), so `PLOT 145,r,0` (outline) or `PLOT 153,r,0`
//! (filled) gives radius `r` around the cursor. 144–151 draw the outline,
//! 152–159 the filled disc. The circle is round in logical units, so it
//! looks round even where pixels are not square.
//!
//! ## Arcs, segments and sectors (160–183)
//!
//! Part of a circle centred on `prev`. Its radius is the distance from
//! `prev` to `cur`, and it runs anticlockwise from the direction of `cur`
//! to the direction of `new`, as seen from `prev`; `new` need not be on the
//! circle. If the two directions are the same you get the whole circle.
//!
//! * 160–167, *arc*: just the curve.
//! * 168–175, *segment*: the filled region between the arc and the straight
//!   chord joining its ends.
//! * 176–183, *sector*: the filled "pie slice" between the arc and the two
//!   radii to its ends.
//!
//! ## Block move and copy (184–191)
//!
//! Copy a rectangle of pixels. The source is the rectangle with opposite
//! corners at `prev` and `cur` (corner pixels included), and its bottom-left
//! pixel goes to the pixel containing `new`. Here `k AND 3` chooses the
//! operation instead of a colour: 0 does nothing, 1 *moves* (the source is
//! first filled with the graphics background colour), and 2 and 3 *copy*.
//! Colour numbers are copied unchanged, ignoring GCOL actions. Writes are
//! clipped to the graphics window; the source may be anywhere on screen,
//! and may overlap the destination.
//!
//! ## Ellipses (192–207)
//!
//! An ellipse centred on `prev`:
//!
//! * `cur` sets the horizontal semi-axis `a` = |`cur.x` − `prev.x`| (its y
//!   is ignored): the ellipse crosses the horizontal line through its centre
//!   at `prev.x − a` and `prev.x + a`.
//! * `new` is the top of the ellipse: the vertical semi-axis is
//!   `b` = |`new.y` − `prev.y`|, and if `new` is not straight above the
//!   centre the ellipse is sheared sideways by `s` = `new.x` − `prev.x`.
//!
//! The curve is x = `prev.x` + a cos t + s sin t, y = `prev.y` + b sin t,
//! which gives a tilted ellipse when `s` is not 0. 192–199 draw the outline,
//! 200–207 the filled ellipse.
//!
//! ## Codes 208–255
//!
//! Not implemented: nothing is drawn, but `new` still joins the history, so
//! they act as moves.
//!
//! # Pixels and clipping
//!
//! * A point belongs to the pixel that contains it, and lines, rectangles,
//!   triangles and fills start from those pixels.
//! * Everything is clipped to the graphics window
//!   ([`Screen::graphics_window`], `VDU 24`).
//! * Each pixel of a shape is plotted exactly once, so EOR and inverse
//!   plotting give clean results.
//! * Circles, ellipses, arcs, segments and sectors are centred on the centre
//!   of the pixel containing their centre point. A pixel belongs to a filled
//!   shape if its centre is inside; an outline is made of the pixels of the
//!   filled shape that have a neighbour (left, right, above or below)
//!   outside it. A circle, ellipse, segment or sector too small to cover any
//!   pixel centre still plots one pixel.
//!
//! # Examples
//!
//! A sector and an ellipse, set up with moves:
//!
//! ```
//! use pixel_art::Screen;
//! let mut s = Screen::new(1);
//! s.gcol(0, 1);
//! s.plot(4, 640, 512);     // MOVE to the centre (becomes `prev`)
//! s.plot(4, 940, 512);     // MOVE to the start: radius 300, angle 0° (`cur`)
//! s.plot(181, 640, 900);   // PLOT 181: filled sector, anticlockwise to 90°
//! assert_eq!(s.pixel_at(740, 612), Some(1));   // at 45°: inside
//! assert_eq!(s.pixel_at(540, 612), Some(0));   // at 135°: outside the slice
//!
//! let mut s = Screen::new(1);
//! s.gcol(0, 2);
//! s.plot(4, 640, 512);     // centre
//! s.plot(4, 940, 512);     // horizontal semi-axis 300
//! s.plot(205, 640, 700);   // PLOT 205: filled ellipse with its top at (640, 700)
//! assert_eq!(s.pixel_at(900, 512), Some(2));
//! assert_eq!(s.pixel_at(640, 750), Some(0));   // above the top
//! ```
//!
//! Flood fill inside a circle, then copy a block:
//!
//! ```
//! use pixel_art::Screen;
//! let mut s = Screen::new(1);
//! s.gcol(0, 1).circle(640, 512, 200);           // a boundary
//! s.gcol(0, 2).plot(133, 640, 512);             // PLOT 133: flood fill the background inside
//! assert_eq!(s.pixel_at(640, 512), Some(2));
//! assert_eq!(s.pixel_at(100, 100), Some(0));    // outside the circle: untouched
//!
//! let mut s = Screen::new(1);
//! s.gcol(0, 3).plot(69, 100, 100);              // PLOT 69: a single point
//! s.plot(4, 0, 0).plot(4, 199, 199);            // source rectangle (0,0)–(199,199)
//! s.plot(190, 600, 600);                        // PLOT 190: copy it, bottom-left to (600,600)
//! assert_eq!(s.pixel_at(700, 700), Some(3));    // the copied point
//! assert_eq!(s.pixel_at(100, 100), Some(3));    // the original is still there
//! ```
use crate::raster::{self, PixelSet, PxRect, Span};
use crate::screen::{Coord, Ink, Screen};
use std::f64::consts::TAU;

/// How a line is drawn: which end pixels to skip and whether it is dotted
/// (the variations of PLOT groups 0–63). `Default` is a solid line with
/// both ends.
#[derive(Copy, Clone, Default)]
pub(crate) struct LineStyle {
    /// Don't plot the first pixel (the one containing the start point).
    pub omit_first: bool,
    /// Don't plot the last pixel (the one containing the end point).
    pub omit_last: bool,
    /// Plot only where the screen's dot pattern has a 1 bit; every pixel
    /// along the line, plotted or not, advances the pattern one step.
    pub dotted: bool,
    /// For dotted lines, carry on from the pattern position the previous
    /// dotted line stopped at instead of restarting the pattern.
    pub continue_dots: bool,
}

/// Which way a horizontal line fill (PLOT 72–127) scans, and which pixels
/// it fills. "Background" and "foreground" are the graphics colour numbers.
#[derive(Copy, Clone)]
enum LineFill {
    /// 72–79: left and right while the pixel is the background colour.
    LrOverBg,
    /// 88–95: right while the pixel is not the background colour.
    RightToBg,
    /// 104–111: left and right while the pixel is not the foreground colour.
    LrToFg,
    /// 120–127: right while the pixel is the foreground colour.
    RightOverFg,
}

impl Screen {
    /// BBC BASIC's `PLOT k, x, y`: draw shape `k` using the point (`x`, `y`)
    /// and the last points visited. See the [module docs](crate::plot) for
    /// the full rules of every shape.
    ///
    /// # Arguments
    ///
    /// * `k`: the PLOT code, 0–255. `k AND 3` picks the colour, `k AND 4`
    ///   whether `x`, `y` are relative or absolute, and `k AND &F8` the
    ///   shape (tables below).
    /// * `x`, `y`: logical coordinates, of any number type. With an absolute
    ///   code they are measured from the graphics origin; with a relative
    ///   code they are an offset from the graphics cursor.
    ///
    /// The point they give is called `new` below; `cur` is the graphics
    /// cursor (the point visited last, see [`cursor`](Screen::cursor)) and
    /// `prev` the point visited before that. After the PLOT, whatever it
    /// drew, `new` becomes the cursor and the old cursor becomes `prev`
    /// (line fills are the one exception). Everything is clipped to the
    /// graphics window, and each pixel of a shape is plotted once.
    ///
    /// | `k AND 3` | Colour                                                   |
    /// |-----------|----------------------------------------------------------|
    /// | 0         | none: just move (whatever the shape group)               |
    /// | 1         | graphics foreground colour or pattern, with its action   |
    /// | 2         | logical inverse of each pixel's colour                   |
    /// | 3         | graphics background colour or pattern, with its action   |
    ///
    /// | `k AND 4` | `x`, `y` are                                             |
    /// |-----------|----------------------------------------------------------|
    /// | 0         | relative: `new` = `cur` + (`x`, `y`)                     |
    /// | 4         | absolute: measured from the graphics origin              |
    ///
    /// | `k`     | Shape                                       | Points used                 |
    /// |---------|---------------------------------------------|-----------------------------|
    /// | 0–7     | solid line                                  | `cur` to `new`              |
    /// | 8–15    | solid line, last point omitted              | `cur` to `new`              |
    /// | 16–23   | dotted line, pattern restarted              | `cur` to `new`              |
    /// | 24–31   | dotted line, last point omitted, restarted  | `cur` to `new`              |
    /// | 32–39   | solid line, first point omitted             | `cur` to `new`              |
    /// | 40–47   | solid line, both end points omitted         | `cur` to `new`              |
    /// | 48–55   | dotted line, first point omitted, continued | `cur` to `new`              |
    /// | 56–63   | dotted line, both ends omitted, continued   | `cur` to `new`              |
    /// | 64–71   | single point                                | `new`                       |
    /// | 72–79   | line fill left and right over background    | starts at `new`             |
    /// | 80–87   | filled triangle                             | `prev`, `cur`, `new`        |
    /// | 88–95   | line fill right up to background            | starts at `new`             |
    /// | 96–103  | filled rectangle                            | corners `cur`, `new`        |
    /// | 104–111 | line fill left and right up to foreground   | starts at `new`             |
    /// | 112–119 | filled parallelogram                        | `prev`, `cur`, `new` (+4th) |
    /// | 120–127 | line fill right over foreground             | starts at `new`             |
    /// | 128–135 | flood fill over background                  | starts at `new`             |
    /// | 136–143 | flood fill up to foreground                 | starts at `new`             |
    /// | 144–151 | circle outline                              | centre `cur`, through `new` |
    /// | 152–159 | filled circle                               | centre `cur`, through `new` |
    /// | 160–167 | arc, anticlockwise                          | centre `prev`, `cur`→`new`  |
    /// | 168–175 | filled segment (arc and chord)              | centre `prev`, `cur`→`new`  |
    /// | 176–183 | filled sector (pie slice)                   | centre `prev`, `cur`→`new`  |
    /// | 184–191 | block move (`k AND 3` = 1) or copy (2, 3)   | `prev`–`cur` to `new`       |
    /// | 192–199 | ellipse outline                             | centre `prev`, `cur`, `new` |
    /// | 200–207 | filled ellipse                              | centre `prev`, `cur`, `new` |
    /// | 208–255 | nothing drawn (not implemented)             | `new`                       |
    ///
    /// In brief:
    ///
    /// * **Lines** run from the pixel containing `cur` to the one containing
    ///   `new`. Dotted lines use the dot pattern
    ///   ([`set_dot_pattern`](Screen::set_dot_pattern), `VDU 23,6`).
    /// * **Line fills** scan along the row from `new` while the pixels are
    ///   (or are not) the background or foreground colour, and leave `prev`
    ///   and `cur` at the left and right ends of the filled run.
    /// * **Rectangles** include both corner pixels. A **parallelogram**'s
    ///   fourth corner is `prev + new − cur`.
    /// * **Flood fills** spread through edge-joined pixels that are the
    ///   background colour (128–135) or are not the foreground colour
    ///   (136–143).
    /// * **Circles**: radius = distance from `cur` to `new`, so the relative
    ///   `PLOT 145,r,0` draws radius `r` around the cursor.
    /// * **Arcs, segments, sectors**: centre `prev`, radius |`cur` − `prev`|,
    ///   anticlockwise from the direction of `cur` to the direction of `new`.
    /// * **Block move/copy**: the source rectangle has corners `prev` and
    ///   `cur`; its bottom-left pixel goes to `new`. Colours are copied
    ///   unchanged; a move fills the source with the background colour first.
    /// * **Ellipses**: centre `prev`; horizontal semi-axis |`cur.x` −
    ///   `prev.x`|; `new` is the top point, offset sideways to shear it.
    ///
    /// # BBC BASIC
    ///
    /// `PLOT k,x,y`, which BASIC sends as `VDU 25,k,x;y;`. `MOVE x,y` is
    /// `PLOT 4,x,y` ([`move_to`](Screen::move_to)) and `DRAW x,y` is
    /// `PLOT 5,x,y` ([`draw`](Screen::draw)).
    ///
    /// # Examples
    ///
    /// `MOVE` and `DRAW`, absolute and relative:
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);          // MODE 1: 320×256 pixels, 4 colours
    /// s.gcol(0, 1);                        // GCOL 0,1: draw in colour 1
    /// s.plot(4, 100, 500);                 // PLOT 4 = MOVE 100,500
    /// s.plot(5, 1100, 500);                // PLOT 5 = DRAW 1100,500
    /// assert_eq!(s.pixel_at(640, 500), Some(1));
    /// s.plot(1, 0, 200);                   // PLOT 1: draw relative, 200 units up
    /// assert_eq!(s.cursor(), (1100.0, 700.0));
    /// assert_eq!(s.pixel_at(1100, 600), Some(1));
    /// ```
    ///
    /// Two PLOT 85 triangles sharing an edge make a rectangle with no gap:
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 2);
    /// s.plot(4, 200, 200).plot(4, 600, 200); // MOVE 200,200: MOVE 600,200
    /// s.plot(85, 200, 600);                  // triangle (200,200) (600,200) (200,600)
    /// s.plot(85, 600, 600);                  // triangle (600,200) (200,600) (600,600)
    /// assert_eq!(s.pixel_at(250, 500), Some(2)); // in the first triangle
    /// assert_eq!(s.pixel_at(550, 550), Some(2)); // in the second
    /// assert_eq!(s.pixel_at(400, 400), Some(2)); // on the shared diagonal
    /// assert_eq!(s.pixel_at(650, 400), Some(0)); // outside
    /// ```
    ///
    /// A GXR circle: move to the centre, then give a point on the circle.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(2);
    /// s.gcol(0, 3);
    /// s.plot(4, 640, 512);                 // MOVE to the centre
    /// s.plot(153, 200, 0);                 // PLOT 153 (152 + 1): filled circle, relative,
    ///                                      // so the radius is 200
    /// assert_eq!(s.pixel_at(640, 650), Some(3)); // 138 units from the centre: inside
    /// assert_eq!(s.pixel_at(640, 750), Some(0)); // 238 units away: outside
    /// assert_eq!(s.cursor(), (840.0, 512.0));    // the point on the circle
    /// ```
    pub fn plot(&mut self, k: u8, x: impl Coord, y: impl Coord) -> &mut Self {
        let (x, y) = (x.f(), y.f());
        let new = if k & 4 != 0 {
            self.abs(x, y)
        } else {
            (self.pts[0].0 + x, self.pts[0].1 + y)
        };
        let cur = self.pts[0];
        let prev = self.pts[1];
        let group = k & 0xF8;

        if group == 184 {
            match k & 3 {
                1 => self.block_copy(prev, cur, new, true),
                2 | 3 => self.block_copy(prev, cur, new, false),
                _ => {}
            }
            self.push_point(new.0, new.1);
            return self;
        }

        let ink = match k & 3 {
            0 => None,
            1 => Some(Ink::Fg),
            2 => Some(Ink::Invert),
            _ => Some(Ink::Bg),
        };
        let Some(ink) = ink else {
            self.push_point(new.0, new.1);
            return self;
        };

        let st = |omit_first, omit_last, dotted, continue_dots| LineStyle {
            omit_first,
            omit_last,
            dotted,
            continue_dots,
        };
        match group {
            0 => self.line_abs(cur, new, ink, st(false, false, false, false)),
            8 => self.line_abs(cur, new, ink, st(false, true, false, false)),
            16 => self.line_abs(cur, new, ink, st(false, false, true, false)),
            24 => self.line_abs(cur, new, ink, st(false, true, true, false)),
            32 => self.line_abs(cur, new, ink, st(true, false, false, false)),
            40 => self.line_abs(cur, new, ink, st(true, true, false, false)),
            48 => self.line_abs(cur, new, ink, st(true, false, true, true)),
            56 => self.line_abs(cur, new, ink, st(true, true, true, true)),
            64 => {
                let (px, py) = self.px_of(new.0, new.1);
                self.put(px, py, ink);
            }
            72 | 88 | 104 | 120 => {
                let kind = match group {
                    72 => LineFill::LrOverBg,
                    88 => LineFill::RightToBg,
                    104 => LineFill::LrToFg,
                    _ => LineFill::RightOverFg,
                };
                let (px, py) = self.px_of(new.0, new.1);
                if let Some((l, r)) = self.line_fill(px, py, kind, ink) {
                    // The OS leaves the previous point and cursor at the
                    // two ends of the filled line.
                    let left = self.centre_abs(l, py);
                    let right = self.centre_abs(r, py);
                    self.push_point(left.0, left.1);
                    self.push_point(right.0, right.1);
                    return self;
                }
            }
            80 => self.triangle_abs(prev, cur, new, ink),
            96 => self.rect_abs(cur, new, ink),
            112 => {
                let d = (prev.0 + new.0 - cur.0, prev.1 + new.1 - cur.1);
                self.polygon_abs(&[prev, cur, new, d], ink, raster::FillRule::NonZero, true);
            }
            128 => {
                let bgc = self.bg_colour();
                let (px, py) = self.px_of(new.0, new.1);
                self.flood(px, py, |c| c == bgc, ink);
            }
            136 => {
                let fgc = self.fg_colour();
                let (px, py) = self.px_of(new.0, new.1);
                self.flood(px, py, |c| c != fgc, ink);
            }
            144 | 152 => {
                let r = (new.0 - cur.0).hypot(new.1 - cur.1);
                self.ellipse_abs(cur, r, r, 0.0, ink, group == 152);
            }
            160 | 168 | 176 => {
                let kind = match group {
                    160 => ArcKind::Arc,
                    168 => ArcKind::Segment,
                    _ => ArcKind::Sector,
                };
                let r = (cur.0 - prev.0).hypot(cur.1 - prev.1);
                let a0 = (cur.1 - prev.1).atan2(cur.0 - prev.0);
                let a1 = (new.1 - prev.1).atan2(new.0 - prev.0);
                self.arc_abs(prev, r, a0, a1, kind, ink);
            }
            192 | 200 => {
                // GXR ellipse: centre, a point level with it giving the
                // horizontal semi-axis, and the top point (which may be
                // offset sideways to shear the ellipse).
                let a = (cur.0 - prev.0).abs();
                let b = new.1 - prev.1;
                let shear = new.0 - prev.0;
                self.sheared_ellipse_abs(prev, a, b, shear, ink, group == 200);
            }
            _ => {}
        }
        self.push_point(new.0, new.1);
        self
    }

    // ------------------------------------------------------------------
    // Primitives in absolute logical coordinates
    // ------------------------------------------------------------------

    /// Draw a line between absolute logical points `a` and `b` (from the
    /// pixel containing `a` to the one containing `b`) with `ink`, skipping
    /// ends and dotting as `style` says. Lines over 4 × (width + height)
    /// pixels long are clipped to the graphics window first.
    pub(crate) fn line_abs(&mut self, a: (f64, f64), b: (f64, f64), ink: Ink, style: LineStyle) {
        let (mut x0, mut y0) = self.px_of(a.0, a.1);
        let (mut x1, mut y1) = self.px_of(b.0, b.1);
        if style.dotted && !style.continue_dots {
            self.dot_pos = 0;
        }
        let mut omit_first = style.omit_first;
        let mut omit_last = style.omit_last;
        let size = (self.spec.width + self.spec.height) as i64;
        if raster::line_len(x0, y0, x1, y1) > 4 * size {
            let r = self.gwin.grow(2);
            let Some((p, q)) = raster::clip_segment(
                (x0 as f64, y0 as f64),
                (x1 as f64, y1 as f64),
                &r,
            ) else {
                return;
            };
            let (nx0, ny0) = (p.0.round() as i32, p.1.round() as i32);
            let (nx1, ny1) = (q.0.round() as i32, q.1.round() as i32);
            omit_first &= (nx0, ny0) == (x0, y0);
            omit_last &= (nx1, ny1) == (x1, y1);
            (x0, y0, x1, y1) = (nx0, ny0, nx1, ny1);
        }
        let mut first = true;
        raster::line(x0, y0, x1, y1, |x, y| {
            let is_first = std::mem::take(&mut first);
            let is_last = x == x1 && y == y1;
            let skip = (is_first && omit_first) || (is_last && omit_last);
            let on = if style.dotted {
                let on = self.dot_on(self.dot_pos);
                self.dot_pos = self.dot_pos.wrapping_add(1);
                on
            } else {
                true
            };
            if on && !skip {
                self.put(x, y, ink);
            }
        });
    }

    /// Fill the triangle with corners at absolute logical points `a`, `b`,
    /// `c`, including every pixel its edges touch (PLOT 80–87). Corners far
    /// off screen go through [`polygon_abs`](Screen::polygon_abs) instead.
    pub(crate) fn triangle_abs(&mut self, a: (f64, f64), b: (f64, f64), c: (f64, f64), ink: Ink) {
        let p = [self.px_of(a.0, a.1), self.px_of(b.0, b.1), self.px_of(c.0, c.1)];
        let lim = 4 * (self.spec.width + self.spec.height) as i32;
        if p.iter().any(|q| q.0.abs() > lim || q.1.abs() > lim) {
            self.polygon_abs(&[a, b, c], ink, raster::FillRule::NonZero, true);
            return;
        }
        for s in raster::triangle_spans(p) {
            self.put_span(s, ink);
        }
    }

    /// Inclusive rectangle between two corner points (PLOT 96 semantics).
    /// The corners are absolute logical points in either order; both corner
    /// pixels are filled. Clipped to the graphics window.
    pub(crate) fn rect_abs(&mut self, a: (f64, f64), b: (f64, f64), ink: Ink) {
        let (ax, ay) = self.px_of(a.0, a.1);
        let (bx, by) = self.px_of(b.0, b.1);
        self.px_rect_fill(ax.min(bx), ay.min(by), ax.max(bx), ay.max(by), ink);
    }

    /// Fill the inclusive pixel rectangle `(x0, y0)`–`(x1, y1)` (pixel
    /// coordinates, y down, `x0 <= x1`, `y0 <= y1`) with `ink`, clipped to
    /// the graphics window.
    pub(crate) fn px_rect_fill(&mut self, x0: i32, y0: i32, x1: i32, y1: i32, ink: Ink) {
        let Some(r) = (PxRect { x0, y0, x1, y1 }).intersect(&self.gwin) else {
            return;
        };
        for y in r.y0..=r.y1 {
            self.put_span(Span { y, x0: r.x0, x1: r.x1 }, ink);
        }
    }

    /// Fill (and optionally outline) a polygon given in absolute logical
    /// coordinates. Vertices snap to pixel centres; each pixel is plotted
    /// once.
    ///
    /// `rule` decides the inside of self-crossing outlines; `with_edges`
    /// also plots the edges as lines (always done for fewer than 3 points).
    pub(crate) fn polygon_abs(
        &mut self,
        pts: &[(f64, f64)],
        ink: Ink,
        rule: raster::FillRule,
        with_edges: bool,
    ) {
        if pts.is_empty() {
            return;
        }
        let set = self.polygon_set(pts, rule, with_edges);
        self.put_set(&set, ink);
    }

    /// The pixels a polygon covers, clipped to the graphics window.
    /// Arguments as for [`polygon_abs`](Screen::polygon_abs).
    pub(crate) fn polygon_set(&self, pts: &[(f64, f64)], rule: raster::FillRule, with_edges: bool) -> PixelSet {
        let clip = self.gwin;
        let mut set = PixelSet::new(clip);
        if pts.is_empty() {
            return set;
        }
        let snapped: Vec<(f64, f64)> = pts
            .iter()
            .map(|&(x, y)| {
                let (px, py) = self.px_of(x, y);
                (px as f64, py as f64)
            })
            .collect();
        for s in raster::polygon_spans(&snapped, rule, &clip) {
            set.insert_span(s);
        }
        if with_edges || snapped.len() < 3 {
            let n = snapped.len();
            for i in 0..n {
                self.edge_into(&mut set, snapped[i], snapped[(i + 1) % n]);
            }
        }
        set
    }

    /// Rasterise a pixel-space segment into a set, clipping long ones.
    /// The ends are in pixel units (rounded to the nearest pixel).
    pub(crate) fn edge_into(&self, set: &mut PixelSet, a: (f64, f64), b: (f64, f64)) {
        let r = self.gwin.grow(2);
        if let Some((p, q)) = raster::clip_segment(a, b, &r) {
            raster::line(
                p.0.round() as i32,
                p.1.round() as i32,
                q.0.round() as i32,
                q.1.round() as i32,
                |x, y| set.insert(x, y),
            );
        }
    }

    /// Pixels whose centres satisfy `inside`, within a logical bounding box.
    ///
    /// `bbox` is `(x0, y0, x1, y1)` in absolute logical coordinates (grown
    /// by one pixel and clipped to the graphics window); `inside` tests an
    /// absolute logical point. With `outline`, only pixels with at least one
    /// edge neighbour outside the shape are returned.
    pub(crate) fn region_pixels(
        &self,
        bbox: (f64, f64, f64, f64),
        inside: &dyn Fn(f64, f64) -> bool,
        outline: bool,
    ) -> Vec<(i32, i32)> {
        let (xa, ya) = self.px_of(bbox.0, bbox.1);
        let (xb, yb) = self.px_of(bbox.2, bbox.3);
        let r = PxRect { x0: xa.min(xb), y0: ya.min(yb), x1: xa.max(xb), y1: ya.max(yb) }.grow(1);
        let Some(r) = r.intersect(&self.gwin) else {
            return Vec::new();
        };
        let mut out = Vec::new();
        let test = |px: i32, py: i32| {
            let (x, y) = self.centre_abs(px, py);
            inside(x, y)
        };
        for py in r.y0..=r.y1 {
            for px in r.x0..=r.x1 {
                if !test(px, py) {
                    continue;
                }
                if outline
                    && test(px - 1, py)
                    && test(px + 1, py)
                    && test(px, py - 1)
                    && test(px, py + 1)
                {
                    continue;
                }
                out.push((px, py));
            }
        }
        out
    }

    /// Plot a region; if it covers no pixel centre at all, plot the pixel
    /// containing `fallback` so tiny shapes still show.
    pub(crate) fn plot_region(
        &mut self,
        bbox: (f64, f64, f64, f64),
        inside: &dyn Fn(f64, f64) -> bool,
        outline: bool,
        fallback: (f64, f64),
        ink: Ink,
    ) {
        let px = self.region_pixels(bbox, inside, outline);
        if px.is_empty() {
            let (x, y) = self.px_of(fallback.0, fallback.1);
            self.put(x, y, ink);
        }
        for (x, y) in px {
            self.put(x, y, ink);
        }
    }

    /// Axis-aligned or rotated ellipse (`angle` radians anticlockwise),
    /// centred on a snapped pixel.
    ///
    /// `c` is the centre (absolute logical), `rx`, `ry` the semi-axes in
    /// logical units before rotation. `fill` false draws the outline.
    pub(crate) fn ellipse_abs(
        &mut self,
        c: (f64, f64),
        rx: f64,
        ry: f64,
        angle: f64,
        ink: Ink,
        fill: bool,
    ) {
        let c = self.snap_abs(c.0, c.1);
        let (rx, ry) = (rx.abs().max(1e-9), ry.abs().max(1e-9));
        let (sn, cs) = angle.sin_cos();
        let inside = move |x: f64, y: f64| {
            let (dx, dy) = (x - c.0, y - c.1);
            let u = (dx * cs + dy * sn) / rx;
            let v = (-dx * sn + dy * cs) / ry;
            u * u + v * v <= 1.0 + 1e-9
        };
        let m = rx.max(ry);
        self.plot_region((c.0 - m, c.1 - m, c.0 + m, c.1 + m), &inside, !fill, c, ink);
    }

    /// The GXR's sheared ellipse: `x = a cos t + shear sin t`, `y = b sin t`.
    ///
    /// Centred on `c` (snapped to a pixel centre): `a` is the half-width
    /// along the centre line, `b` the half-height, and the top point is at
    /// `c + (shear, b)`. Used by PLOT 192–207. `fill` false draws the
    /// outline.
    pub(crate) fn sheared_ellipse_abs(
        &mut self,
        c: (f64, f64),
        a: f64,
        b: f64,
        shear: f64,
        ink: Ink,
        fill: bool,
    ) {
        let c = self.snap_abs(c.0, c.1);
        let (a, b) = (a.abs().max(1e-9), b.abs().max(1e-9));
        let inside = move |x: f64, y: f64| {
            let (dx, dy) = (x - c.0, y - c.1);
            let v = dy / b;
            let u = (dx - shear * v) / a;
            u * u + v * v <= 1.0 + 1e-9
        };
        let mx = a + shear.abs();
        self.plot_region((c.0 - mx, c.1 - b, c.0 + mx, c.1 + b), &inside, !fill, c, ink);
    }

    /// Arc, segment or sector of a circle, from angle `a0` anticlockwise to
    /// `a1` (radians). Equal angles mean the whole circle.
    ///
    /// `c` is the centre (absolute logical, snapped to a pixel centre) and
    /// `r` the radius in logical units. Used by PLOT 160–183.
    pub(crate) fn arc_abs(&mut self, c: (f64, f64), r: f64, a0: f64, a1: f64, kind: ArcKind, ink: Ink) {
        let c = self.snap_abs(c.0, c.1);
        let r = r.abs().max(1e-9);
        let mut span = (a1 - a0).rem_euclid(TAU);
        if span < 1e-12 {
            span = TAU;
        }
        let in_angle = move |x: f64, y: f64| {
            let t = (y - c.1).atan2(x - c.0);
            (t - a0).rem_euclid(TAU) <= span + 1e-9
        };
        let in_disc = move |x: f64, y: f64| (x - c.0).powi(2) + (y - c.1).powi(2) <= r * r * (1.0 + 1e-9);
        let bbox = (c.0 - r, c.1 - r, c.0 + r, c.1 + r);
        match kind {
            ArcKind::Arc => {
                // Outline of the disc, restricted to the angle range.
                let edge = self.region_pixels(bbox, &in_disc, true);
                for (px, py) in edge {
                    let (x, y) = self.centre_abs(px, py);
                    if in_angle(x, y) {
                        self.put(px, py, ink);
                    }
                }
            }
            ArcKind::Sector => {
                let inside = move |x: f64, y: f64| in_disc(x, y) && in_angle(x, y);
                self.plot_region(bbox, &inside, false, c, ink);
            }
            ArcKind::Segment => {
                let s = (c.0 + r * a0.cos(), c.1 + r * a0.sin());
                let e = (c.0 + r * (a0 + span).cos(), c.1 + r * (a0 + span).sin());
                let mid = a0 + span / 2.0;
                let m = (c.0 + r * mid.cos(), c.1 + r * mid.sin());
                let side = move |x: f64, y: f64| (e.0 - s.0) * (y - s.1) - (e.1 - s.1) * (x - s.0);
                let want = side(m.0, m.1).signum();
                let full = span >= TAU - 1e-9;
                let inside = move |x: f64, y: f64| {
                    in_disc(x, y) && (full || side(x, y) * want >= -1e-9 * r * r)
                };
                self.plot_region(bbox, &inside, false, m, ink);
            }
        }
    }

    /// Horizontal line fill (PLOT 72–127) from pixel `(px, py)`: scan as
    /// `kind` says within the graphics window, fill the run with `ink`, and
    /// return its left and right end columns. `None` (and nothing drawn) if
    /// the start pixel is outside the window or fails the colour test.
    fn line_fill(&mut self, px: i32, py: i32, kind: LineFill, ink: Ink) -> Option<(i32, i32)> {
        if !self.gwin.contains(px, py) {
            return None;
        }
        let bgc = self.bg_colour();
        let fgc = self.fg_colour();
        let ok = |c: u8| match kind {
            LineFill::LrOverBg => c == bgc,
            LineFill::RightToBg => c != bgc,
            LineFill::LrToFg => c != fgc,
            LineFill::RightOverFg => c == fgc,
        };
        if !ok(self.raw(px, py)) {
            return None;
        }
        let both = matches!(kind, LineFill::LrOverBg | LineFill::LrToFg);
        let mut l = px;
        if both {
            while l > self.gwin.x0 && ok(self.raw(l - 1, py)) {
                l -= 1;
            }
        }
        let mut r = px;
        while r < self.gwin.x1 && ok(self.raw(r + 1, py)) {
            r += 1;
        }
        self.put_span(Span { y: py, x0: l, x1: r }, ink);
        Some((l, r))
    }

    /// Scanline flood fill of the 4-connected region whose pixels satisfy
    /// `target`, inside the graphics window. The region is found before any
    /// pixel is painted, so patterns and EOR behave.
    pub(crate) fn flood(&mut self, px: i32, py: i32, target: impl Fn(u8) -> bool, ink: Ink) {
        let w = self.gwin;
        if !w.contains(px, py) || !target(self.raw(px, py)) {
            return;
        }
        let sw = self.spec.width as usize;
        let mut seen = vec![false; sw * self.spec.height as usize];
        let at = |x: i32, y: i32| y as usize * sw + x as usize;
        let mut spans = Vec::new();
        let mut stack = vec![(px, py)];
        while let Some((x, y)) = stack.pop() {
            if seen[at(x, y)] || !target(self.raw(x, y)) {
                continue;
            }
            let mut l = x;
            while l > w.x0 && !seen[at(l - 1, y)] && target(self.raw(l - 1, y)) {
                l -= 1;
            }
            let mut r = x;
            while r < w.x1 && !seen[at(r + 1, y)] && target(self.raw(r + 1, y)) {
                r += 1;
            }
            for i in l..=r {
                seen[at(i, y)] = true;
            }
            spans.push(Span { y, x0: l, x1: r });
            for ny in [y - 1, y + 1] {
                if ny < w.y0 || ny > w.y1 {
                    continue;
                }
                let mut in_run = false;
                for i in l..=r {
                    let ok = !seen[at(i, ny)] && target(self.raw(i, ny));
                    if ok && !in_run {
                        stack.push((i, ny));
                    }
                    in_run = ok;
                }
            }
        }
        for s in spans {
            self.put_span(s, ink);
        }
    }

    /// PLOT 184–191: copy the pixel rectangle with corners at logical points
    /// `a` and `b` so that its bottom-left pixel lands on `dest`. Colour
    /// numbers are copied raw; writes are clipped to the graphics window.
    /// With `mv`, the source is first filled with the background colour.
    fn block_copy(&mut self, a: (f64, f64), b: (f64, f64), dest: (f64, f64), mv: bool) {
        let (ax, ay) = self.px_of(a.0, a.1);
        let (bx, by) = self.px_of(b.0, b.1);
        let (x0, x1) = (ax.min(bx), ax.max(bx));
        let (y0, y1) = (ay.min(by), ay.max(by));
        let (dx, dy) = self.px_of(dest.0, dest.1);
        // Destination's bottom-left corresponds to the source's bottom-left.
        let (ox, oy) = (dx - x0, dy - y1);
        let mut buf = Vec::new();
        for y in y0..=y1 {
            for x in x0..=x1 {
                buf.push(((x, y), self.get_px(x, y)));
            }
        }
        if mv {
            let c = self.bg_colour();
            self.px_rect_fill(x0, y0, x1, y1, Ink::Raw(c));
        }
        for ((x, y), v) in buf {
            if let Some(v) = v {
                self.put(x + ox, y + oy, Ink::Raw(v));
            }
        }
    }
}

/// Which part of a circle [`arc_abs`](Screen::arc_abs) draws.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) enum ArcKind {
    /// Just the curve (PLOT 160–167).
    Arc,
    /// The region between the arc and its chord (PLOT 168–175).
    Segment,
    /// The pie slice between the arc and two radii (PLOT 176–183).
    Sector,
}
