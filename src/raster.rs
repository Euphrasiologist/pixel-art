//! Pixel-space rasterisation helpers. Everything here works in integer
//! screen pixels (x right, y down) and knows nothing about palettes.
//!
//! Callers such as [`plot`](crate::plot) convert logical points to pixels first.
//! The pieces:
//!
//! * [`Span`] and [`PxRect`]: inclusive runs and rectangles of pixels.
//! * [`line`](fn@line): Bresenham lines, visiting each pixel once; [`clip_segment`]
//!   clips very long ones first.
//! * [`triangle_spans`] and [`polygon_spans`]: scan conversion into spans.
//!   Triangles include every pixel their edges touch; polygons sample pixel
//!   centres with a half-open rule, choosing the inside by [`FillRule`].
//! * [`PixelSet`]: collects the pixels of a compound shape so each is
//!   plotted exactly once (needed for EOR and inverse plotting).
//!
//! Only [`FillRule`] is public (re-exported as `pixel_art::FillRule`).

/// A horizontal run of pixels `x0..=x1` on row `y`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) struct Span {
    /// The row (pixel y, 0 at the top).
    pub y: i32,
    /// First column of the run (inclusive).
    pub x0: i32,
    /// Last column of the run (inclusive).
    pub x1: i32,
}

/// An inclusive pixel rectangle.
///
/// Covers columns `x0..=x1` and rows `y0..=y1` (y down); valid when
/// `x0 <= x1` and `y0 <= y1`. The screen's graphics window is one.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) struct PxRect {
    /// Left column (inclusive).
    pub x0: i32,
    /// Top row (inclusive).
    pub y0: i32,
    /// Right column (inclusive).
    pub x1: i32,
    /// Bottom row (inclusive).
    pub y1: i32,
}

impl PxRect {
    /// Whether pixel `(x, y)` is inside the rectangle (edges included).
    pub fn contains(&self, x: i32, y: i32) -> bool {
        x >= self.x0 && x <= self.x1 && y >= self.y0 && y <= self.y1
    }

    /// The overlap of two rectangles, or `None` if they don't overlap.
    pub fn intersect(&self, o: &PxRect) -> Option<PxRect> {
        let r = PxRect {
            x0: self.x0.max(o.x0),
            y0: self.y0.max(o.y0),
            x1: self.x1.min(o.x1),
            y1: self.y1.min(o.y1),
        };
        (r.x0 <= r.x1 && r.y0 <= r.y1).then_some(r)
    }

    /// The rectangle enlarged by `n` pixels on every side.
    pub fn grow(&self, n: i32) -> PxRect {
        PxRect { x0: self.x0 - n, y0: self.y0 - n, x1: self.x1 + n, y1: self.y1 + n }
    }
}

/// Visit every pixel of a Bresenham line from `(x0, y0)` to `(x1, y1)`
/// inclusive, in order from start to end.
pub(crate) fn line(x0: i32, y0: i32, x1: i32, y1: i32, mut f: impl FnMut(i32, i32)) {
    let dx = (x1 as i64 - x0 as i64).abs();
    let dy = -(y1 as i64 - y0 as i64).abs();
    let sx = if x0 < x1 { 1 } else { -1 };
    let sy = if y0 < y1 { 1 } else { -1 };
    let (mut x, mut y) = (x0, y0);
    let mut err = dx + dy;
    loop {
        f(x, y);
        if x == x1 && y == y1 {
            break;
        }
        let e2 = 2 * err;
        if e2 >= dy {
            err += dy;
            x += sx;
        }
        if e2 <= dx {
            err += dx;
            y += sy;
        }
    }
}

/// Number of pixels `line` visits: the larger of the x and y distances,
/// plus one.
pub(crate) fn line_len(x0: i32, y0: i32, x1: i32, y1: i32) -> i64 {
    (x1 as i64 - x0 as i64).abs().max((y1 as i64 - y0 as i64).abs()) + 1
}

/// Liang–Barsky clip of a segment in continuous pixel space against a
/// rectangle. Returns the clipped endpoints.
///
/// The rectangle's edges are taken as the lines through its edge pixels'
/// coordinates. Returns `None` if no part of the segment is inside.
pub(crate) fn clip_segment(
    (x0, y0): (f64, f64),
    (x1, y1): (f64, f64),
    r: &PxRect,
) -> Option<((f64, f64), (f64, f64))> {
    let (dx, dy) = (x1 - x0, y1 - y0);
    let mut t0: f64 = 0.0;
    let mut t1: f64 = 1.0;
    let checks = [
        (-dx, x0 - r.x0 as f64),
        (dx, r.x1 as f64 - x0),
        (-dy, y0 - r.y0 as f64),
        (dy, r.y1 as f64 - y0),
    ];
    for (p, q) in checks {
        if p == 0.0 {
            if q < 0.0 {
                return None;
            }
        } else {
            let t = q / p;
            if p < 0.0 {
                t0 = t0.max(t);
            } else {
                t1 = t1.min(t);
            }
        }
    }
    (t0 <= t1).then_some(((x0 + t0 * dx, y0 + t0 * dy), (x0 + t1 * dx, y0 + t1 * dy)))
}

/// Spans covering a triangle whose corners are pixels, including every
/// pixel its Bresenham edges touch. This matches how the BBC's triangle
/// fill meets lines drawn along the same edges.
pub(crate) fn triangle_spans(p: [(i32, i32); 3]) -> Vec<Span> {
    let ymin = p.iter().map(|q| q.1).min().unwrap();
    let ymax = p.iter().map(|q| q.1).max().unwrap();
    let rows = (ymax - ymin + 1) as usize;
    let mut lo = vec![i32::MAX; rows];
    let mut hi = vec![i32::MIN; rows];
    for i in 0..3 {
        let (a, b) = (p[i], p[(i + 1) % 3]);
        line(a.0, a.1, b.0, b.1, |x, y| {
            let r = (y - ymin) as usize;
            lo[r] = lo[r].min(x);
            hi[r] = hi[r].max(x);
        });
    }
    (0..rows)
        .filter(|&r| lo[r] <= hi[r])
        .map(|r| Span { y: ymin + r as i32, x0: lo[r], x1: hi[r] })
        .collect()
}

/// Fill rule for polygons that cross themselves.
///
/// A polygon whose outline crosses itself, such as a five-pointed star drawn
/// as one path, has regions that the outline goes round more than once. The
/// fill rule decides whether those are inside. To test a point, imagine a
/// ray from it out to infinity and look at the edges it crosses:
///
/// * [`NonZero`](FillRule::NonZero) (the default): add 1 for each edge
///   going one way (say upwards) and subtract 1 for each going the other
///   way. The point is inside if the total, the *winding number*, is not
///   0. Everything the outline goes round is filled solid.
/// * [`EvenOdd`](FillRule::EvenOdd): count the crossings. The point is
///   inside if the count is odd, so regions alternate between filled and
///   empty: overlaps become holes.
///
/// For outlines that don't cross themselves both rules give the same
/// result. Use it with
/// [`Screen::polygon_fill_rule`](crate::Screen::polygon_fill_rule);
/// [`Screen::polygon_fill`](crate::Screen::polygon_fill) always uses
/// `NonZero`. `polygon_fill_rule` also plots the outline's edges with
/// `NonZero`, but fills only the interior pixel centres with `EvenOdd`.
///
/// # Examples
///
/// A pentagram's central pentagon is wound round twice:
///
/// ```
/// use pixel_art::{FillRule, Screen};
/// let star = [(640, 912), (405, 188), (1020, 636), (260, 636), (875, 188)];
///
/// let mut s = Screen::new(1);
/// s.gcol(0, 1).polygon_fill_rule(&star, FillRule::NonZero);
/// assert_eq!(s.pixel_at(640, 512), Some(1));   // centre filled
///
/// let mut s = Screen::new(1);
/// s.gcol(0, 1).polygon_fill_rule(&star, FillRule::EvenOdd);
/// assert_eq!(s.pixel_at(640, 512), Some(0));   // centre left as a hole
/// assert_eq!(s.pixel_at(640, 800), Some(1));   // the points are filled either way
///
/// assert_eq!(FillRule::default(), FillRule::NonZero);
/// ```
#[derive(Copy, Clone, Debug, PartialEq, Eq, Default)]
pub enum FillRule {
    /// Fill everything the outline winds around (no holes in a star).
    ///
    /// A point is inside if the outline's winding number around it is not
    /// zero. This is the default.
    #[default]
    NonZero,
    /// Alternate inside/outside at each crossing (a pentagram gets a hole).
    ///
    /// A point is inside if a ray from it crosses the outline an odd number
    /// of times.
    EvenOdd,
}

/// Interior spans of a polygon whose vertices are given in pixel units
/// (pixel `i` has its centre at `i`), sampled at pixel centres.
///
/// Each edge counts for rows from its lower end (included) up to its upper
/// end (excluded), so shared vertices are not counted twice. Fewer than 3
/// vertices give no spans; the result is clipped to `clip`.
pub(crate) fn polygon_spans(pts: &[(f64, f64)], rule: FillRule, clip: &PxRect) -> Vec<Span> {
    let mut spans = Vec::new();
    if pts.len() < 3 {
        return spans;
    }
    let ymin = pts.iter().map(|p| p.1).fold(f64::INFINITY, f64::min).ceil() as i32;
    let ymax = pts.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max).floor() as i32;
    let (ymin, ymax) = (ymin.max(clip.y0), ymax.min(clip.y1));
    let mut xs: Vec<(f64, i32)> = Vec::new();
    for y in ymin..=ymax {
        let yc = y as f64;
        xs.clear();
        for i in 0..pts.len() {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            if a.1 == b.1 {
                continue;
            }
            let (lo, hi, dir) = if a.1 < b.1 { (a, b, 1) } else { (b, a, -1) };
            // Half-open: include the lower end, exclude the upper.
            if yc >= lo.1 && yc < hi.1 {
                let t = (yc - lo.1) / (hi.1 - lo.1);
                xs.push((lo.0 + t * (hi.0 - lo.0), dir));
            }
        }
        xs.sort_by(|a, b| a.0.total_cmp(&b.0));
        // Between consecutive crossings the inside/outside state is constant.
        let mut wind = 0;
        let mut open: Option<f64> = None;
        for &(x, dir) in &xs {
            wind += match rule {
                FillRule::NonZero => dir,
                FillRule::EvenOdd => 1,
            };
            let inside = match rule {
                FillRule::NonZero => wind != 0,
                FillRule::EvenOdd => wind % 2 != 0,
            };
            match (inside, open) {
                (true, None) => open = Some(x),
                (false, Some(start)) => {
                    let x0 = (start.ceil() as i32).max(clip.x0);
                    let x1 = (x.floor() as i32).min(clip.x1);
                    if x0 <= x1 {
                        spans.push(Span { y, x0, x1 });
                    }
                    open = None;
                }
                _ => {}
            }
        }
    }
    spans
}

/// A set of pixels inside a bounding rectangle, used to plot each pixel of
/// a compound shape exactly once (so EOR plotting works).
pub(crate) struct PixelSet {
    // The bounding rectangle; pixels outside it are ignored.
    r: PxRect,
    // Width of `r` in pixels (the stride of `bits`).
    w: usize,
    // One flag per pixel of `r`, row by row from the top-left.
    bits: Vec<bool>,
}

impl PixelSet {
    /// An empty set covering rectangle `r` (which must be valid).
    pub fn new(r: PxRect) -> PixelSet {
        let w = (r.x1 - r.x0 + 1) as usize;
        let h = (r.y1 - r.y0 + 1) as usize;
        PixelSet { r, w, bits: vec![false; w * h] }
    }

    /// Add pixel `(x, y)`; ignored if it is outside the bounding rectangle.
    pub fn insert(&mut self, x: i32, y: i32) {
        if self.r.contains(x, y) {
            self.bits[(y - self.r.y0) as usize * self.w + (x - self.r.x0) as usize] = true;
        }
    }

    /// Add every pixel of a span, clipped to the bounding rectangle.
    pub fn insert_span(&mut self, s: Span) {
        if s.y < self.r.y0 || s.y > self.r.y1 {
            return;
        }
        let x0 = s.x0.max(self.r.x0);
        let x1 = s.x1.min(self.r.x1);
        for x in x0..=x1 {
            self.insert(x, s.y);
        }
    }

    /// Call `f(x, y)` for each pixel in the set, row by row from the top.
    pub fn for_each(&self, mut f: impl FnMut(i32, i32)) {
        for (i, &b) in self.bits.iter().enumerate() {
            if b {
                f(self.r.x0 + (i % self.w) as i32, self.r.y0 + (i / self.w) as i32);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn line_is_inclusive_and_symmetric() {
        let mut a = vec![];
        line(0, 0, 5, 2, |x, y| a.push((x, y)));
        assert_eq!(a.first(), Some(&(0, 0)));
        assert_eq!(a.last(), Some(&(5, 2)));
        assert_eq!(a.len() as i64, line_len(0, 0, 5, 2));
    }

    #[test]
    fn triangle_covers_corners() {
        let s = triangle_spans([(0, 0), (10, 0), (0, 10)]);
        assert_eq!(s.len(), 11);
        assert_eq!(s[0], Span { y: 0, x0: 0, x1: 10 });
        assert_eq!(s[10], Span { y: 10, x0: 0, x1: 0 });
    }

    #[test]
    fn square_polygon() {
        let clip = PxRect { x0: 0, y0: 0, x1: 100, y1: 100 };
        let s = polygon_spans(&[(1.0, 1.0), (5.0, 1.0), (5.0, 5.0), (1.0, 5.0)], FillRule::NonZero, &clip);
        assert_eq!(s.len(), 4); // rows 1..=4, top edge excluded by half-open rule
        assert!(s.iter().all(|sp| sp.x0 == 1 && sp.x1 == 5));
    }

    #[test]
    fn clip_rejects_outside() {
        let r = PxRect { x0: 0, y0: 0, x1: 10, y1: 10 };
        assert!(clip_segment((-5.0, -5.0), (-1.0, 20.0), &r).is_none());
        let ((ax, _), (bx, _)) = clip_segment((-10.0, 5.0), (20.0, 5.0), &r).unwrap();
        assert_eq!((ax, bx), (0.0, 10.0));
    }
}
