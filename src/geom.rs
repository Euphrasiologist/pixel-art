//! Point-list generators and transforms for 2D shapes and curves.
//!
//! Everything here is pure maths on `(f64, f64)` points; nothing is drawn.
//! The functions return plain `Vec<(f64, f64)>` so you can transform them
//! ([`rotate`], [`scale`], [`translate`], [`fit_paths`]) and then hand them
//! to [`Screen::polyline`](crate::Screen::polyline),
//! [`polygon`](crate::Screen::polygon),
//! [`polygon_fill`](crate::Screen::polygon_fill),
//! [`shade_polygon`](crate::Screen::shade_polygon) and friends.
//!
//! # Conventions
//!
//! The functions work in any units, but points meant for a
//! [`Screen`](crate::Screen) are logical coordinates with **y up**. So
//! "anticlockwise" means anticlockwise on the displayed picture, and angles
//! are measured from the positive x axis (east) towards positive y (north).
//! [`rotate`] takes degrees.
//!
//! | Function | Produces |
//! |---|---|
//! | [`bezier_points`] | `n + 1` points along a cubic Bézier curve |
//! | [`catmull_rom`] | a smooth spline through every given point |
//! | [`catenary_points`] | a chain hanging between two points with some slack |
//! | [`circle_points`] | `n` points evenly spaced round a circle |
//! | [`rotate`], [`scale`], [`translate`] | transformed copies of a point list |
//! | [`bounds`] | the bounding box of a point list |
//! | [`fit_paths`] | several paths scaled and centred to fit a rectangle |
//!
//! # Example
//!
//! ```
//! use pixel_art::geom;
//! use pixel_art::prelude::*;
//!
//! // A hexagon with a flat top, centred on the screen.
//! let hex = geom::circle_points(0.0, 0.0, 200.0, 6);
//! let hex = geom::rotate(&hex, (0.0, 0.0), 30.0);
//! let hex = geom::translate(&hex, 640.0, 512.0);
//!
//! let mut s = Screen::new(2);
//! s.gcol(0, CYAN).polygon_fill(&hex);
//! assert_eq!(s.pixel_at(640, 512), Some(CYAN));
//! ```

use std::f64::consts::TAU;

/// Points along a cubic Bézier curve: `n` segments, `n + 1` points.
///
/// Evaluates `B(t) = (1−t)³·p0 + 3(1−t)²t·p1 + 3(1−t)t²·p2 + t³·p3` at
/// `t = i / n` for `i = 0..=n`. The first point is exactly `p0` and the last
/// exactly `p3`. The curve leaves `p0` heading towards `p1` and arrives at
/// `p3` from the direction of `p2`; it does not usually pass through the
/// control points `p1` and `p2`.
///
/// The `t` values are evenly spaced, not the points: they bunch together
/// where the curve moves slowly (for example near a control point that is
/// close to an end).
///
/// # Arguments
///
/// * `p0`, `p3`: start and end points.
/// * `p1`, `p2`: control points.
/// * `n`: number of straight segments; 0 is treated as 1.
///
/// See [`Screen::bezier`](crate::Screen::bezier) to draw one directly.
///
/// # Examples
///
/// ```
/// use pixel_art::geom::bezier_points;
///
/// let pts = bezier_points((0.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0), 2);
/// assert_eq!(pts, vec![(0.0, 0.0), (0.5, 0.75), (1.0, 0.0)]); // t = 0, 0.5, 1
/// ```
pub fn bezier_points(
    p0: (f64, f64),
    p1: (f64, f64),
    p2: (f64, f64),
    p3: (f64, f64),
    n: usize,
) -> Vec<(f64, f64)> {
    let n = n.max(1);
    (0..=n)
        .map(|i| {
            let t = i as f64 / n as f64;
            let u = 1.0 - t;
            let (a, b, c, d) = (u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t);
            (
                a * p0.0 + b * p1.0 + c * p2.0 + d * p3.0,
                a * p0.1 + b * p1.1 + c * p2.1 + d * p3.1,
            )
        })
        .collect()
}

/// A Catmull–Rom spline through all of `pts`, with `steps` segments between
/// each neighbouring pair.
///
/// Between `P1 = pts[i]` and `P2 = pts[i + 1]` the curve is the uniform
/// Catmull–Rom cubic, for `t` from 0 to 1,
///
/// ```text
/// P(t) = ½ · ( 2·P1
///            + (P2 − P0)·t
///            + (2·P0 − 5·P1 + 4·P2 − P3)·t²
///            + (3·P1 − P0 − 3·P2 + P3)·t³ )
/// ```
///
/// where `P0` and `P3` are the points either side. It passes through every
/// input point, and its direction at each point is parallel to the line
/// joining that point's two neighbours, so consecutive pieces join smoothly.
/// At the ends the missing neighbour is the end point itself.
///
/// The output has `(pts.len() − 1) × steps + 1` points: `steps` samples per
/// span at `t = 0, 1/steps, ..., (steps − 1)/steps`, then the last input
/// point. Output point `i × steps` is exactly input point `i`. With fewer
/// than 3 input points the input is returned unchanged.
///
/// # Arguments
///
/// * `pts`: the points to pass through, in order.
/// * `steps`: segments per span; 0 is treated as 1.
///
/// See [`Screen::spline`](crate::Screen::spline), which uses 12 steps.
///
/// # Examples
///
/// ```
/// use pixel_art::geom::catmull_rom;
///
/// let pts = [(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)];
/// let curve = catmull_rom(&pts, 4);
/// assert_eq!(curve.len(), 9);           // 2 spans × 4 steps + 1
/// assert_eq!(curve[4], (1.0, 1.0));     // passes through the middle point
/// assert_eq!(curve[8], (2.0, 0.0));     // and ends on the last one
/// ```
pub fn catmull_rom(pts: &[(f64, f64)], steps: usize) -> Vec<(f64, f64)> {
    if pts.len() < 3 {
        return pts.to_vec();
    }
    let steps = steps.max(1);
    let mut out = Vec::with_capacity(pts.len() * steps);
    let get = |i: isize| pts[i.clamp(0, pts.len() as isize - 1) as usize];
    for i in 0..pts.len() - 1 {
        let (p0, p1, p2, p3) = (get(i as isize - 1), get(i as isize), get(i as isize + 1), get(i as isize + 2));
        for s in 0..steps {
            let t = s as f64 / steps as f64;
            let (t2, t3) = (t * t, t * t * t);
            let f = |a: f64, b: f64, c: f64, d: f64| {
                0.5 * (2.0 * b + (-a + c) * t + (2.0 * a - 5.0 * b + 4.0 * c - d) * t2 + (-a + 3.0 * b - 3.0 * c + d) * t3)
            };
            out.push((f(p0.0, p1.0, p2.0, p3.0), f(p0.1, p1.1, p2.1, p3.1)));
        }
    }
    out.push(*pts.last().unwrap());
    out
}

/// Points along a chain hanging between `a` and `b` whose length is the
/// straight distance plus `slack` (y up, so the chain sags downwards).
///
/// A uniform chain hangs in a *catenary*, `y = c + k·cosh((x − x0) / k)`.
/// Writing `h` for the horizontal distance between the ends, `v` for their
/// height difference and `L = √(h² + v²) + slack` for the chain's length,
/// the function:
///
/// 1. finds the shape parameter `k` (larger `k` = flatter) by solving
///    `2k·sinh(h / 2k) = √(L² − v²)` with 200 steps of bisection on `ln k`,
///    searching `k` between `h·10⁻⁶` and `h·10⁶`;
/// 2. puts the lowest point at `x0 = (x_left + x_right) / 2 − k·atanh(v / L)`
///    and chooses `c` so the curve passes through the left end;
/// 3. samples `n + 1` points at evenly spaced *x* (not evenly spaced along
///    the chain), and pins the first and last exactly to the ends to remove
///    rounding error.
///
/// The points run from `a` to `b`, whichever is on the left. The ends may be
/// at different heights; if one is much higher, the lowest point of the
/// catenary lies beyond the lower end and the chain falls all the way
/// without a dip.
///
/// If `slack` is at most `1e-9` (including any negative value), or the ends
/// are directly above one another, the result is just `vec![a, b]`: a
/// straight line.
///
/// # Arguments
///
/// * `a`, `b`: the two pinned ends.
/// * `slack`: extra chain length, in the same units as the points. For a
///   level span of width `w` and small slack the sag is roughly
///   `√(3·w·slack / 8)`.
/// * `n`: number of segments; values below 2 are treated as 2.
///
/// See [`Screen::catenary`](crate::Screen::catenary), which uses 48 segments.
///
/// # Examples
///
/// ```
/// use pixel_art::geom::catenary_points;
///
/// let pts = catenary_points((0.0, 100.0), (200.0, 100.0), 50.0, 20);
/// assert_eq!(pts.len(), 21);
/// assert_eq!(pts[0], (0.0, 100.0));      // pinned exactly at the ends
/// assert_eq!(pts[20], (200.0, 100.0));
/// assert!(pts[10].1 < 60.0);             // the middle sags well below them
///
/// // The chain is (very nearly) 200 + 50 long.
/// let len: f64 = pts.windows(2).map(|w| (w[1].0 - w[0].0).hypot(w[1].1 - w[0].1)).sum();
/// assert!((len - 250.0).abs() < 2.0);
///
/// // No slack: a straight line.
/// assert_eq!(catenary_points((0.0, 0.0), (10.0, 5.0), 0.0, 20).len(), 2);
/// ```
pub fn catenary_points(a: (f64, f64), b: (f64, f64), slack: f64, n: usize) -> Vec<(f64, f64)> {
    let (p, q) = if a.0 <= b.0 { (a, b) } else { (b, a) };
    let h = q.0 - p.0;
    let v = q.1 - p.1;
    let dist = h.hypot(v);
    let len = dist + slack.max(0.0);
    if h < 1e-9 || slack <= 1e-9 {
        return vec![a, b];
    }
    // Solve 2k sinh(h / 2k) = sqrt(L² - v²) for k by bisection on ln k.
    let target = (len * len - v * v).sqrt();
    let g = |k: f64| 2.0 * k * (h / (2.0 * k)).sinh() - target;
    let (mut lo, mut hi) = ((h * 1e-6).ln(), (h * 1e6).ln());
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let val = g(mid.exp());
        if val.is_nan() || val > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let k = (0.5 * (lo + hi)).exp();
    let x0 = (p.0 + q.0) / 2.0 - k * (v / len).atanh();
    let c = p.1 - k * ((p.0 - x0) / k).cosh();
    let n = n.max(2);
    let mut pts: Vec<(f64, f64)> = (0..=n)
        .map(|i| {
            let x = p.0 + h * i as f64 / n as f64;
            (x, c + k * ((x - x0) / k).cosh())
        })
        .collect();
    // Pin the ends exactly.
    pts[0] = p;
    pts[n] = q;
    if a.0 > b.0 {
        pts.reverse();
    }
    pts
}

/// `n` points evenly spaced round a circle, starting due east and going
/// anticlockwise.
///
/// Point `i` is `(cx + r·cos θ, cy + r·sin θ)` with `θ = i × 360° / n`, so the
/// first is `(cx + r, cy)` and (with y up) the next ones go anticlockwise.
/// The first point is *not* repeated at the end; use
/// [`Screen::polygon`](crate::Screen::polygon) or
/// [`polygon_fill`](crate::Screen::polygon_fill), which close the shape
/// themselves.
///
/// # Arguments
///
/// * `cx`, `cy`: the centre.
/// * `r`: the radius (a negative radius starts due west instead).
/// * `n`: number of points; values below 3 are treated as 3.
///
/// # Examples
///
/// ```
/// use pixel_art::geom::circle_points;
///
/// let p = circle_points(0.0, 0.0, 1.0, 4);
/// assert_eq!(p.len(), 4);
/// assert_eq!(p[0], (1.0, 0.0));                                  // east
/// assert!(p[1].0.abs() < 1e-12 && (p[1].1 - 1.0).abs() < 1e-12); // then north
/// ```
pub fn circle_points(cx: f64, cy: f64, r: f64, n: usize) -> Vec<(f64, f64)> {
    let n = n.max(3);
    (0..n)
        .map(|i| {
            let a = i as f64 * TAU / n as f64;
            (cx + r * a.cos(), cy + r * a.sin())
        })
        .collect()
}

/// Rotates points about `centre` by `deg` degrees anticlockwise.
///
/// Each point `(x, y)` becomes
/// `(cx + dx·cos θ − dy·sin θ, cy + dx·sin θ + dy·cos θ)`, where
/// `(dx, dy) = (x − cx, y − cy)` and `θ` is `deg` in radians. With y up (the
/// screen's logical coordinates) positive angles turn anticlockwise on the
/// picture; negative angles turn clockwise. (In y-down pixel coordinates the
/// same numbers would turn clockwise.)
///
/// # Examples
///
/// ```
/// use pixel_art::geom::rotate;
///
/// let p = rotate(&[(2.0, 1.0)], (1.0, 1.0), 90.0); // a quarter turn about (1, 1)
/// assert!((p[0].0 - 1.0).abs() < 1e-12 && (p[0].1 - 2.0).abs() < 1e-12);
/// ```
pub fn rotate(pts: &[(f64, f64)], centre: (f64, f64), deg: f64) -> Vec<(f64, f64)> {
    let (s, c) = deg.to_radians().sin_cos();
    pts.iter()
        .map(|&(x, y)| {
            let (dx, dy) = (x - centre.0, y - centre.1);
            (centre.0 + dx * c - dy * s, centre.1 + dx * s + dy * c)
        })
        .collect()
}

/// Scales points about `centre` by `sx` horizontally and `sy` vertically.
///
/// Each point becomes `(cx + (x − cx)·sx, cy + (y − cy)·sy)`. Factors above
/// 1 enlarge, between 0 and 1 shrink, 0 collapses onto the centre line, and
/// negative factors mirror (`sx = -1.0` flips left to right about `cx`).
///
/// # Examples
///
/// ```
/// use pixel_art::geom::scale;
///
/// let p = scale(&[(3.0, 3.0)], (1.0, 1.0), 2.0, -1.0);
/// assert_eq!(p, vec![(5.0, -1.0)]); // twice as far right, mirrored vertically
/// ```
pub fn scale(pts: &[(f64, f64)], centre: (f64, f64), sx: f64, sy: f64) -> Vec<(f64, f64)> {
    pts.iter()
        .map(|&(x, y)| (centre.0 + (x - centre.0) * sx, centre.1 + (y - centre.1) * sy))
        .collect()
}

/// Moves points by `(dx, dy)`.
///
/// # Examples
///
/// ```
/// use pixel_art::geom::translate;
///
/// assert_eq!(translate(&[(1.0, 2.0)], 10.0, -2.0), vec![(11.0, 0.0)]);
/// ```
pub fn translate(pts: &[(f64, f64)], dx: f64, dy: f64) -> Vec<(f64, f64)> {
    pts.iter().map(|&(x, y)| (x + dx, y + dy)).collect()
}

/// The bounding box `(min_x, min_y, max_x, max_y)` of some points, or
/// `None` if there are none.
///
/// # Examples
///
/// ```
/// use pixel_art::geom::bounds;
///
/// assert_eq!(bounds(&[(1.0, 5.0), (-2.0, 3.0)]), Some((-2.0, 3.0, 1.0, 5.0)));
/// assert_eq!(bounds(&[]), None);
/// ```
pub fn bounds(pts: &[(f64, f64)]) -> Option<(f64, f64, f64, f64)> {
    let first = *pts.first()?;
    Some(pts.iter().fold((first.0, first.1, first.0, first.1), |b, &(x, y)| {
        (b.0.min(x), b.1.min(y), b.2.max(x), b.3.max(y))
    }))
}

/// Scales and centres a set of paths to fit inside the rectangle
/// `(left, bottom, width, height)`, preserving the aspect ratio.
///
/// All the paths are treated as one drawing: their combined
/// [`bounds`] are scaled uniformly by
/// `k = min(width / bbox_width, height / bbox_height)` so the drawing just
/// fits, then centred along the direction with room to spare. The result
/// has the same paths in the same order, with the same number of points
/// each. Useful for drawing turtle paths, L-systems and other point sets of
/// unknown size.
///
/// Edge cases: if the drawing has no width (or no height) it is stretched
/// to fill the rectangle in the other direction and centred across the
/// thin one; a drawing that is a single point is not centred (it lands at
/// the lower-left corner of a centred square of side
/// `min(width, height)`); and if there are no points at all the result is
/// an empty `Vec` (even if `paths` held empty paths).
///
/// # Examples
///
/// ```
/// use pixel_art::geom::fit_paths;
///
/// // A 2 × 1 drawing in a 100 × 100 box: scaled by 50 and centred vertically.
/// let fitted = fit_paths(&[vec![(0.0, 0.0), (2.0, 1.0)]], (0.0, 0.0, 100.0, 100.0));
/// assert_eq!(fitted, vec![vec![(0.0, 25.0), (100.0, 75.0)]]);
/// ```
pub fn fit_paths(paths: &[Vec<(f64, f64)>], rect: (f64, f64, f64, f64)) -> Vec<Vec<(f64, f64)>> {
    let all: Vec<(f64, f64)> = paths.iter().flatten().copied().collect();
    let Some((x0, y0, x1, y1)) = bounds(&all) else {
        return Vec::new();
    };
    let (w, h) = ((x1 - x0).max(1e-12), (y1 - y0).max(1e-12));
    let k = (rect.2 / w).min(rect.3 / h);
    let ox = rect.0 + (rect.2 - w * k) / 2.0;
    let oy = rect.1 + (rect.3 - h * k) / 2.0;
    paths
        .iter()
        .map(|p| p.iter().map(|&(x, y)| (ox + (x - x0) * k, oy + (y - y0) * k)).collect())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catenary_hits_endpoints_and_sags() {
        let pts = catenary_points((0.0, 100.0), (200.0, 100.0), 50.0, 20);
        assert_eq!(pts[0], (0.0, 100.0));
        assert_eq!(*pts.last().unwrap(), (200.0, 100.0));
        let mid = pts[10];
        assert!(mid.1 < 60.0, "should sag well below the endpoints: {mid:?}");
        // Length should be close to 250.
        let len: f64 = pts.windows(2).map(|w| (w[1].0 - w[0].0).hypot(w[1].1 - w[0].1)).sum();
        assert!((len - 250.0).abs() < 2.0, "length {len}");
    }

    #[test]
    fn fit_preserves_aspect() {
        let p = vec![vec![(0.0, 0.0), (2.0, 1.0)]];
        let f = fit_paths(&p, (0.0, 0.0, 100.0, 100.0));
        assert_eq!(f[0][0], (0.0, 25.0));
        assert_eq!(f[0][1], (100.0, 75.0));
    }
}
