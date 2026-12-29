//! BBC BASIC's `PLOT k,x,y` and the primitives behind it.
//!
//! The PLOT code `k` encodes both *what* to draw and *how*:
//!
//! * `k & 3` — 0 move only, 1 foreground, 2 logical inverse, 3 background.
//! * `k & 4` — 0 relative to the graphics cursor, 4 absolute.
//! * `k & !7` — the shape group:
//!
//! | Group | Shape |
//! |-------|-------|
//! | 0     | solid line |
//! | 8     | solid line, last point omitted |
//! | 16    | dotted line |
//! | 24    | dotted line, last point omitted |
//! | 32    | solid line, first point omitted |
//! | 40    | solid line, both ends omitted |
//! | 48    | dotted line, first point omitted, pattern continued |
//! | 56    | dotted line, both ends omitted, pattern continued |
//! | 64    | single point |
//! | 72    | horizontal line fill left and right over background |
//! | 80    | triangle fill (last two points and this one) |
//! | 88    | horizontal line fill right up to background |
//! | 96    | rectangle fill (last point and this one are corners) |
//! | 104   | horizontal line fill left and right up to foreground |
//! | 112   | parallelogram fill (last two points and this one) |
//! | 120   | horizontal line fill right over foreground |
//! | 128   | flood fill a background-coloured region |
//! | 136   | flood fill up to a foreground-coloured boundary |
//! | 144   | circle outline (centre = last point, through this one) |
//! | 152   | circle fill |
//! | 160   | arc (centre, start, end: anticlockwise) |
//! | 168   | segment fill |
//! | 176   | sector fill |
//! | 184   | block move (`k&3`=1) or copy (`k&3`=2,3) of a rectangle |
//! | 192   | ellipse outline (centre, horizontal extent, top point) |
//! | 200   | ellipse fill |
//!
//! Groups 96 and up came from the Acorn Graphics Extension ROM (GXR) and
//! the Master's built-in graphics; BBC Micro Bot runs with the GXR fitted.

use crate::raster::{self, PixelSet, PxRect, Span};
use crate::screen::{Coord, Ink, Screen};
use std::f64::consts::TAU;

#[derive(Copy, Clone, Default)]
pub(crate) struct LineStyle {
    pub omit_first: bool,
    pub omit_last: bool,
    pub dotted: bool,
    pub continue_dots: bool,
}

/// Which side a horizontal line fill scans.
#[derive(Copy, Clone)]
enum LineFill {
    /// 72: left and right while the pixel is the background colour.
    LrOverBg,
    /// 88: right while the pixel is not the background colour.
    RightToBg,
    /// 104: left and right while the pixel is not the foreground colour.
    LrToFg,
    /// 120: right while the pixel is the foreground colour.
    RightOverFg,
}

impl Screen {
    /// BBC BASIC's `PLOT k, x, y`. See the [module docs](crate::plot) for
    /// the full table of codes.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.plot(4, 100, 100);   // MOVE 100,100
    /// s.plot(4, 1100, 100);  // MOVE 1100,100
    /// s.plot(85, 640, 900);  // triangle fill to 640,900
    /// s.plot(157, 50, 0);    // circle fill, radius 50, centred on 640,900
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
    pub(crate) fn rect_abs(&mut self, a: (f64, f64), b: (f64, f64), ink: Ink) {
        let (ax, ay) = self.px_of(a.0, a.1);
        let (bx, by) = self.px_of(b.0, b.1);
        self.px_rect_fill(ax.min(bx), ay.min(by), ax.max(bx), ay.max(by), ink);
    }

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

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) enum ArcKind {
    Arc,
    Segment,
    Sector,
}
