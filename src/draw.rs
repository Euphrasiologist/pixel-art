//! Convenient drawing methods built on the PLOT primitives.
//!
//! All coordinates are logical and relative to the graphics origin; all
//! methods draw with the current foreground paint and action, and return
//! `&mut Self` for chaining.

use crate::plot::{ArcKind, LineStyle};
use crate::raster::{FillRule, PixelSet};
use crate::screen::{Coord, Ink, Screen};

/// Anything usable as a 2D point: `(x, y)` tuples or `[x, y]` arrays of
/// any numeric type.
pub trait Point: Copy {
    /// The point as `f64`s.
    fn xy(self) -> (f64, f64);
}

impl<A: Coord, B: Coord> Point for (A, B) {
    fn xy(self) -> (f64, f64) {
        (self.0.f(), self.1.f())
    }
}

impl<T: Coord> Point for [T; 2] {
    fn xy(self) -> (f64, f64) {
        (self[0].f(), self[1].f())
    }
}

impl<P: Point> Point for &P {
    fn xy(self) -> (f64, f64) {
        (*self).xy()
    }
}

impl Screen {
    // ------------------------------------------------------------------
    // BBC BASIC keywords
    // ------------------------------------------------------------------

    /// `MOVE x, y`: move the graphics cursor without drawing.
    pub fn move_to(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.plot(4, x, y)
    }

    /// `DRAW x, y`: draw a line from the graphics cursor.
    pub fn draw(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.plot(5, x, y)
    }

    /// `PLOT 0, dx, dy`: move relative to the cursor.
    pub fn move_by(&mut self, dx: impl Coord, dy: impl Coord) -> &mut Self {
        self.plot(0, dx, dy)
    }

    /// `PLOT 1, dx, dy`: draw relative to the cursor.
    pub fn draw_by(&mut self, dx: impl Coord, dy: impl Coord) -> &mut Self {
        self.plot(1, dx, dy)
    }

    /// `PLOT 69, x, y`: plot a single point.
    pub fn point(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.plot(69, x, y)
    }

    /// `PLOT 85, x, y`: fill the triangle formed by the last two points
    /// visited and this one.
    pub fn triangle_to(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.plot(85, x, y)
    }

    // ------------------------------------------------------------------
    // Lines and outlines
    // ------------------------------------------------------------------

    /// A line between two points.
    pub fn line(&mut self, x0: impl Coord, y0: impl Coord, x1: impl Coord, y1: impl Coord) -> &mut Self {
        self.move_to(x0, y0).draw(x1, y1)
    }

    /// A dotted line using the dot pattern (see
    /// [`set_dot_pattern`](Screen::set_dot_pattern)).
    pub fn dotted_line(
        &mut self,
        x0: impl Coord,
        y0: impl Coord,
        x1: impl Coord,
        y1: impl Coord,
    ) -> &mut Self {
        self.move_to(x0, y0).plot(21, x1, y1)
    }

    /// Connected line segments. Shared corners are plotted once, so this
    /// works with EOR plotting.
    pub fn polyline<P: Point>(&mut self, pts: &[P]) -> &mut Self {
        self.path(pts, false)
    }

    /// A closed polygon outline.
    pub fn polygon<P: Point>(&mut self, pts: &[P]) -> &mut Self {
        self.path(pts, true)
    }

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
                for i in 0..segs {
                    let (x0, y0) = self.px_of(abs[i].0, abs[i].1);
                    let b = abs[(i + 1) % n];
                    let (x1, y1) = self.px_of(b.0, b.1);
                    if crate::raster::line_len(x0, y0, x1, y1) > 4 * (self.spec.width + self.spec.height) as i64 {
                        self.line_abs(abs[i], b, Ink::Fg, LineStyle { omit_last: true, ..Default::default() });
                        continue;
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

    /// A line `width` logical units thick with rounded ends.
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

    /// Connected thick segments with rounded joins. Each pixel is plotted
    /// once.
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

    /// A filled triangle.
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

    /// A triangle outline.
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

    /// A filled rectangle covering `[x, x+w) × [y, y+h)`, with `(x, y)` its
    /// bottom-left corner. (Unlike `PLOT 101`, the far edges are excluded,
    /// so rectangles tile without overlapping.)
    pub fn rect_fill(&mut self, x: impl Coord, y: impl Coord, w: impl Coord, h: impl Coord) -> &mut Self {
        if let Some((x0, y0, x1, y1)) = self.rect_px(x.f(), y.f(), w.f(), h.f()) {
            self.px_rect_fill(x0, y0, x1, y1, Ink::Fg);
        }
        let (ax, ay) = self.abs(x.f(), y.f());
        self.push_point(ax, ay);
        self
    }

    /// The outline of the rectangle [`rect_fill`](Screen::rect_fill) would
    /// fill.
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

    /// A filled polygon (non-zero winding: self-intersecting outlines are
    /// filled solid).
    pub fn polygon_fill<P: Point>(&mut self, pts: &[P]) -> &mut Self {
        self.polygon_fill_rule(pts, FillRule::NonZero)
    }

    /// A filled polygon with a chosen fill rule.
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

    /// A circle outline. Circles are round on the displayed picture even
    /// where pixels are not square (e.g. MODE 2).
    pub fn circle(&mut self, cx: impl Coord, cy: impl Coord, r: impl Coord) -> &mut Self {
        self.ellipse_rotated(cx, cy, r, r, 0.0, false)
    }

    /// A filled circle.
    pub fn circle_fill(&mut self, cx: impl Coord, cy: impl Coord, r: impl Coord) -> &mut Self {
        self.ellipse_rotated(cx, cy, r, r, 0.0, true)
    }

    /// An axis-aligned ellipse outline with semi-axes `rx`, `ry`.
    pub fn ellipse(&mut self, cx: impl Coord, cy: impl Coord, rx: impl Coord, ry: impl Coord) -> &mut Self {
        self.ellipse_rotated(cx, cy, rx, ry, 0.0, false)
    }

    /// A filled axis-aligned ellipse.
    pub fn ellipse_fill(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        rx: impl Coord,
        ry: impl Coord,
    ) -> &mut Self {
        self.ellipse_rotated(cx, cy, rx, ry, 0.0, true)
    }

    /// An ellipse rotated `angle` degrees anticlockwise, outlined or filled.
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

    /// An arc from `start` to `end` degrees, anticlockwise from east.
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

    /// A filled pie slice from `start` to `end` degrees.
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

    /// The filled region between an arc and its chord.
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

    /// A regular polygon with `n` sides, outlined or filled. `rotation` in
    /// degrees; 0 puts a vertex due east.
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

    /// A star with `points` tips, outlined or filled. `rotation` 0 points a
    /// tip straight up.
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

    /// A cubic Bézier curve from `p0` to `p3` with control points `p1`, `p2`.
    pub fn bezier<P: Point>(&mut self, p0: P, p1: P, p2: P, p3: P) -> &mut Self {
        let pts = crate::geom::bezier_points(p0.xy(), p1.xy(), p2.xy(), p3.xy(), self.curve_steps(&[p0.xy(), p1.xy(), p2.xy(), p3.xy()]));
        self.polyline(&pts)
    }

    /// A quadratic Bézier curve from `p0` to `p2` with control point `p1`.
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

    /// A smooth Catmull–Rom spline passing through every point.
    pub fn spline<P: Point>(&mut self, pts: &[P]) -> &mut Self {
        let p: Vec<(f64, f64)> = pts.iter().map(|q| q.xy()).collect();
        let steps = 12;
        let out = crate::geom::catmull_rom(&p, steps);
        self.polyline(&out)
    }

    /// A hanging chain or cable between two points, `slack` logical units
    /// longer than the straight distance. Great for telegraph wires and
    /// suspension bridges.
    pub fn catenary<P: Point>(&mut self, a: P, b: P, slack: impl Coord) -> &mut Self {
        let pts = crate::geom::catenary_points(a.xy(), b.xy(), slack.f(), 48);
        self.polyline(&pts)
    }

    fn curve_steps(&self, ctrl: &[(f64, f64)]) -> usize {
        let (xu, yu) = self.units();
        let len: f64 = ctrl.windows(2).map(|w| ((w[1].0 - w[0].0) / xu).hypot((w[1].1 - w[0].1) / yu)).sum();
        (len / 3.0).ceil().clamp(4.0, 400.0) as usize
    }

    // ------------------------------------------------------------------
    // Fills
    // ------------------------------------------------------------------

    /// Bucket fill: repaint the 4-connected area that has the same colour
    /// as the point `(x, y)`, within the graphics window.
    pub fn fill(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        let (ax, ay) = self.abs(x.f(), y.f());
        let (px, py) = self.px_of(ax, ay);
        if let Some(c) = self.get_px(px, py) {
            self.flood(px, py, |v| v == c, Ink::Fg);
        }
        self.push_point(ax, ay);
        self
    }

    /// Flood fill outwards from `(x, y)` until reaching pixels of colour
    /// `boundary`.
    pub fn fill_to(&mut self, x: impl Coord, y: impl Coord, boundary: u8) -> &mut Self {
        let (ax, ay) = self.abs(x.f(), y.f());
        let (px, py) = self.px_of(ax, ay);
        let b = self.spec.wrap_colour(boundary as u32);
        self.flood(px, py, |v| v != b, Ink::Fg);
        self.push_point(ax, ay);
        self
    }
}

pub(crate) fn dist_to_segment(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let l2 = dx * dx + dy * dy;
    let t = if l2 == 0.0 { 0.0 } else { (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / l2).clamp(0.0, 1.0) };
    let (qx, qy) = (a.0 + t * dx, a.1 + t * dy);
    (p.0 - qx).hypot(p.1 - qy)
}
