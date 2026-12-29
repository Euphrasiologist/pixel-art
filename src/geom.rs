//! Point-list generators and transforms for 2D shapes and curves.
//!
//! These return plain `Vec<(f64, f64)>` so you can transform them, then
//! hand them to [`Screen::polyline`](crate::Screen::polyline),
//! [`polygon_fill`](crate::Screen::polygon_fill) and friends.

use std::f64::consts::TAU;

/// Points on a cubic Bézier curve (`n` segments, `n + 1` points).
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

/// A Catmull–Rom spline through all the points, `steps` segments between
/// each pair.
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

/// Points along a hanging chain between `a` and `b` whose length is the
/// straight distance plus `slack` (y up, so the chain sags downwards).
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

/// `n` points evenly spaced on a circle, starting due east.
pub fn circle_points(cx: f64, cy: f64, r: f64, n: usize) -> Vec<(f64, f64)> {
    let n = n.max(3);
    (0..n)
        .map(|i| {
            let a = i as f64 * TAU / n as f64;
            (cx + r * a.cos(), cy + r * a.sin())
        })
        .collect()
}

/// Rotate points about a centre by `deg` degrees anticlockwise.
pub fn rotate(pts: &[(f64, f64)], centre: (f64, f64), deg: f64) -> Vec<(f64, f64)> {
    let (s, c) = deg.to_radians().sin_cos();
    pts.iter()
        .map(|&(x, y)| {
            let (dx, dy) = (x - centre.0, y - centre.1);
            (centre.0 + dx * c - dy * s, centre.1 + dx * s + dy * c)
        })
        .collect()
}

/// Scale points about a centre.
pub fn scale(pts: &[(f64, f64)], centre: (f64, f64), sx: f64, sy: f64) -> Vec<(f64, f64)> {
    pts.iter()
        .map(|&(x, y)| (centre.0 + (x - centre.0) * sx, centre.1 + (y - centre.1) * sy))
        .collect()
}

/// Move points by an offset.
pub fn translate(pts: &[(f64, f64)], dx: f64, dy: f64) -> Vec<(f64, f64)> {
    pts.iter().map(|&(x, y)| (x + dx, y + dy)).collect()
}

/// Bounding box `(min_x, min_y, max_x, max_y)` of some points.
pub fn bounds(pts: &[(f64, f64)]) -> Option<(f64, f64, f64, f64)> {
    let first = *pts.first()?;
    Some(pts.iter().fold((first.0, first.1, first.0, first.1), |b, &(x, y)| {
        (b.0.min(x), b.1.min(y), b.2.max(x), b.3.max(y))
    }))
}

/// Scale and centre a set of paths to fit inside a rectangle
/// `(left, bottom, width, height)`, preserving aspect ratio.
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
