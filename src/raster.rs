//! Pixel-space rasterisation helpers. Everything here works in integer
//! screen pixels (x right, y down) and knows nothing about palettes.

/// A horizontal run of pixels `x0..=x1` on row `y`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) struct Span {
    pub y: i32,
    pub x0: i32,
    pub x1: i32,
}

/// An inclusive pixel rectangle.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) struct PxRect {
    pub x0: i32,
    pub y0: i32,
    pub x1: i32,
    pub y1: i32,
}

impl PxRect {
    pub fn contains(&self, x: i32, y: i32) -> bool {
        x >= self.x0 && x <= self.x1 && y >= self.y0 && y <= self.y1
    }

    pub fn intersect(&self, o: &PxRect) -> Option<PxRect> {
        let r = PxRect {
            x0: self.x0.max(o.x0),
            y0: self.y0.max(o.y0),
            x1: self.x1.min(o.x1),
            y1: self.y1.min(o.y1),
        };
        (r.x0 <= r.x1 && r.y0 <= r.y1).then_some(r)
    }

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

/// Number of pixels `line` visits.
pub(crate) fn line_len(x0: i32, y0: i32, x1: i32, y1: i32) -> i64 {
    (x1 as i64 - x0 as i64).abs().max((y1 as i64 - y0 as i64).abs()) + 1
}

/// Liang–Barsky clip of a segment in continuous pixel space against a
/// rectangle. Returns the clipped endpoints.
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
#[derive(Copy, Clone, Debug, PartialEq, Eq, Default)]
pub enum FillRule {
    /// Fill everything the outline winds around (no holes in a star).
    #[default]
    NonZero,
    /// Alternate inside/outside at each crossing (a pentagram gets a hole).
    EvenOdd,
}

/// Interior spans of a polygon whose vertices are given in pixel units
/// (pixel `i` has its centre at `i`), sampled at pixel centres.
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
    r: PxRect,
    w: usize,
    bits: Vec<bool>,
}

impl PixelSet {
    pub fn new(r: PxRect) -> PixelSet {
        let w = (r.x1 - r.x0 + 1) as usize;
        let h = (r.y1 - r.y0 + 1) as usize;
        PixelSet { r, w, bits: vec![false; w * h] }
    }

    pub fn insert(&mut self, x: i32, y: i32) {
        if self.r.contains(x, y) {
            self.bits[(y - self.r.y0) as usize * self.w + (x - self.r.x0) as usize] = true;
        }
    }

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
