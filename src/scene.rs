//! Generative building blocks for the kinds of pictures BBC Micro Bot is
//! loved for: starfields, planets, nebulae and galaxies; skies, mountains,
//! suns, seas and forests; city skylines at night.
//!
//! Each function draws onto a [`Screen`] in logical coordinates and takes
//! an [`Rng`] (or seed) where it makes random choices, so the same seed
//! always gives the same picture. They are deliberately small and
//! composable: layer them, then add your own details with the drawing
//! primitives.

use crate::rng::{midpoint_displacement, Noise, Rng};
use crate::screen::{Coord, Screen};

// ======================================================================
// Space
// ======================================================================

/// Scatter `count` stars across the graphics window. Most are single
/// pixels in random `colours`; about one in thirty is a larger sparkle.
pub fn starfield(s: &mut Screen, rng: &mut Rng, count: usize, colours: &[u8]) {
    if colours.is_empty() {
        return;
    }
    let (lw, lh) = s.logical_size();
    let (xu, yu) = s.units();
    let (ox, oy) = (-s.origin.0, -s.origin.1);
    for _ in 0..count {
        let x = ox + rng.range(0.0, lw as f64);
        let y = oy + rng.range(0.0, lh as f64);
        let c = *rng.pick(colours);
        s.fg(c);
        if rng.chance(1.0 / 30.0) {
            let size = rng.range(2.0, 4.0) * xu.max(yu);
            sparkle(s, x, y, size, c);
        } else {
            s.point(x, y);
        }
    }
}

/// A four-pointed sparkle: a cross of length `size` with a bright centre.
pub fn sparkle(s: &mut Screen, x: impl Coord, y: impl Coord, size: impl Coord, colour: u8) {
    let (x, y, k) = (x.f(), y.f(), size.f());
    let (xu, yu) = s.units();
    let saved = s.fg.clone();
    s.fg(colour);
    s.line(x - k, y, x + k, y).line(x, y - k, x, y + k);
    if k > 3.0 * xu.max(yu) {
        let d = k * 0.35;
        s.line(x - d, y - d, x + d, y + d).line(x - d, y + d, x + d, y - d);
    }
    s.fg = saved;
}

/// A planetary ring.
#[derive(Clone, Debug, PartialEq)]
pub struct Ring {
    /// Inner radius as a multiple of the planet's radius.
    pub inner: f64,
    /// Outer radius as a multiple of the planet's radius.
    pub outer: f64,
    /// Vertical squash: 0 edge-on, 1 face-on.
    pub tilt: f64,
    /// Rotation of the ring in degrees.
    pub angle: f64,
    /// Colours from the inner to the outer edge (bands).
    pub colours: Vec<u8>,
}

impl Ring {
    /// A ring from 1.4 to 2.2 planet radii, tilted to 0.3, in the given
    /// colours.
    pub fn new(colours: &[u8]) -> Ring {
        Ring { inner: 1.4, outer: 2.2, tilt: 0.3, angle: -12.0, colours: colours.to_vec() }
    }
}

/// A planet: a lit sphere with optional gas-giant bands, craters, a ring
/// and an atmosphere.
#[derive(Clone, Debug, PartialEq)]
pub struct Planet {
    /// Centre.
    pub x: f64,
    /// Centre.
    pub y: f64,
    /// Radius.
    pub r: f64,
    /// Colours from unlit to brightest.
    pub ramp: Vec<u8>,
    /// Light direction (x right, y up, z towards the viewer).
    pub light: (f64, f64, f64),
    /// Brightness of the unlit side (0–1).
    pub ambient: f64,
    /// Number of cloud bands; 0 for none.
    pub bands: f64,
    /// Number of craters.
    pub craters: usize,
    /// An optional ring.
    pub ring: Option<Ring>,
    /// Rim colour on the lit side.
    pub atmosphere: Option<u8>,
    /// Seed for bands and craters.
    pub seed: u64,
}

impl Planet {
    /// A planet at `(x, y)` with radius `r` shaded through `ramp`, lit from
    /// the upper left.
    pub fn new(x: impl Coord, y: impl Coord, r: impl Coord, ramp: &[u8]) -> Planet {
        Planet {
            x: x.f(),
            y: y.f(),
            r: r.f(),
            ramp: ramp.to_vec(),
            light: (-0.6, 0.5, 0.65),
            ambient: 0.0,
            bands: 0.0,
            craters: 0,
            ring: None,
            atmosphere: None,
            seed: 1,
        }
    }

    /// Set the light direction.
    pub fn light(mut self, x: f64, y: f64, z: f64) -> Planet {
        self.light = (x, y, z);
        self
    }

    /// Set the ambient brightness.
    pub fn ambient(mut self, a: f64) -> Planet {
        self.ambient = a.clamp(0.0, 1.0);
        self
    }

    /// Add swirling cloud bands.
    pub fn bands(mut self, n: f64) -> Planet {
        self.bands = n;
        self
    }

    /// Add craters.
    pub fn craters(mut self, n: usize) -> Planet {
        self.craters = n;
        self
    }

    /// Add a ring.
    pub fn ring(mut self, ring: Ring) -> Planet {
        self.ring = Some(ring);
        self
    }

    /// Add an atmosphere rim.
    pub fn atmosphere(mut self, colour: u8) -> Planet {
        self.atmosphere = Some(colour);
        self
    }

    /// Set the random seed.
    pub fn seed(mut self, seed: u64) -> Planet {
        self.seed = seed;
        self
    }

    /// Draw it.
    pub fn draw(&self, s: &mut Screen) {
        planet(s, self)
    }
}

/// Draw a [`Planet`].
pub fn planet(s: &mut Screen, p: &Planet) {
    let (cx, cy, r) = (p.x, p.y, p.r.abs().max(1.0));
    if let Some(ring) = &p.ring {
        draw_ring(s, cx, cy, r, ring, false);
    }
    let l = norm(p.light);
    let noise = Noise::new(p.seed);
    let mut rng = Rng::new(p.seed ^ 0xC2A7E2);
    let craters: Vec<((f64, f64, f64), f64)> = (0..p.craters)
        .map(|_| {
            // Uniform on the visible hemisphere, avoiding the very edge.
            let z: f64 = rng.range(0.25, 1.0);
            let a = rng.range(0.0, std::f64::consts::TAU);
            let q = (1.0 - z * z).sqrt();
            let size = rng.range(0.05, 0.22) * rng.range(0.4, 1.0);
            ((q * a.cos(), q * a.sin(), z), size)
        })
        .collect();
    let (amb, bands) = (p.ambient, p.bands);
    s.shade_circle(cx, cy, r, &p.ramp, |x, y| {
        let nx = (x - cx) / r;
        let ny = (y - cy) / r;
        let nz = (1.0 - nx * nx - ny * ny).max(0.0).sqrt();
        let mut t = (nx * l.0 + ny * l.1 + nz * l.2).max(0.0);
        if bands > 0.0 {
            let swirl = noise.fbm(nx * 2.5 + 3.0, ny * bands * 0.6, 4);
            let b = ((ny * bands + swirl * 3.0) * std::f64::consts::PI).sin() * 0.5 + 0.5;
            t *= 0.62 + 0.45 * b;
        }
        for &((ox, oy, oz), size) in &craters {
            let d = (nx * ox + ny * oy + nz * oz).clamp(-1.0, 1.0).acos();
            if d < size {
                // Floor is darker; the wall facing away from the light is lit.
                let towards = ((nx - ox) * l.0 + (ny - oy) * l.1) / size.max(1e-9);
                t *= 0.55 - 0.35 * towards.clamp(-1.0, 1.0);
            } else if d < size * 1.25 {
                t *= 1.18;
            }
        }
        amb + (1.0 - amb) * t.clamp(0.0, 1.0)
    });
    if let Some(c) = p.atmosphere {
        let (xu, yu) = s.units();
        let w = 2.5 * xu.max(yu);
        let outer = r + w;
        s.stipple_circle(cx, cy, outer, c, |x, y| {
            let d = (x - cx).hypot(y - cy);
            if d < r - w {
                return 0.0;
            }
            let lit = ((x - cx) / d * l.0 + (y - cy) / d * l.1).max(0.0);
            let edge = 1.0 - ((d - r) / w).abs();
            (edge * 1.3 * lit.powf(0.6)).clamp(0.0, 1.0)
        });
    }
    if let Some(ring) = &p.ring {
        draw_ring(s, cx, cy, r, ring, true);
    }
}

fn draw_ring(s: &mut Screen, cx: f64, cy: f64, r: f64, ring: &Ring, front: bool) {
    if ring.colours.is_empty() {
        return;
    }
    let (sn, cs) = ring.angle.to_radians().sin_cos();
    let tilt = ring.tilt.clamp(0.02, 1.0);
    let (ri, ro) = (ring.inner * r, ring.outer * r);
    let cols = ring.colours.clone();
    s.shade_circle(cx, cy, ro, &cols, |x, y| {
        let (dx, dy) = (x - cx, y - cy);
        // Undo the rotation, then the tilt squash.
        let u = dx * cs + dy * sn;
        let v = (-dx * sn + dy * cs) / tilt;
        let d = u.hypot(v);
        if d < ri || d > ro {
            return f64::NAN;
        }
        // Near half (v < 0) is in front of the planet.
        let in_front = v < 0.0;
        if in_front != front {
            return f64::NAN;
        }
        if !front && dx * dx + dy * dy < r * r {
            return f64::NAN;
        }
        // A dark gap a third of the way out.
        let k = (d - ri) / (ro - ri);
        if (k - 0.36).abs() < 0.035 {
            return f64::NAN;
        }
        k
    });
}

/// Wispy clouds of gas across the graphics window, from domain-warped
/// noise. `density` around 0.4–0.6; `scale` is the cloud size in logical
/// units (try 400). Low values leave the background (and stars) showing.
pub fn nebula(s: &mut Screen, seed: u64, ramp: &[u8], density: f64, scale: f64) {
    let n = Noise::new(seed);
    let k = 1.0 / scale.max(1.0);
    let th = 1.0 - density.clamp(0.0, 1.0);
    s.shade(ramp, |x, y| {
        let (u, v) = (x * k, y * k);
        let q = n.fbm(u + 5.2, v + 1.3, 4);
        let w = n.fbm(u + 4.0 * q, v + 4.0 * q - 2.0, 5);
        let t = (w - th) / (1.0 - th).max(1e-9);
        if t <= 0.0 {
            f64::NAN
        } else {
            t.min(1.0).powf(0.8)
        }
    });
}

/// A spiral galaxy of `n` stars: `arms` logarithmic spiral arms around
/// `(cx, cy)`, radius `r`, squashed vertically by `tilt` (1 = face on),
/// coloured by density through `ramp`.
#[allow(clippy::too_many_arguments)]
pub fn galaxy(
    s: &mut Screen,
    rng: &mut Rng,
    cx: impl Coord,
    cy: impl Coord,
    r: impl Coord,
    arms: u32,
    tilt: f64,
    ramp: &[u8],
    n: usize,
) {
    let (cx, cy, r) = (cx.f(), cy.f(), r.f());
    let arms = arms.max(1);
    let angle = 0.35f64; // tilt of the galaxy on screen
    let (sa, ca) = angle.sin_cos();
    let place = |x: f64, y: f64| {
        let y = y * tilt;
        (cx + r * (x * ca - y * sa), cy + r * (x * sa + y * ca))
    };
    let bulge = n / 6;
    let mut pts: Vec<(f64, f64)> = Vec::with_capacity(n);
    for _ in 0..bulge {
        pts.push(place(rng.gauss() * 0.11, rng.gauss() * 0.11));
    }
    for _ in bulge..n {
        let arm = rng.int(0, arms as i64 - 1) as f64;
        let d = 0.08 + 0.92 * rng.f64().powf(0.8);
        let theta = 2.6 * (d * 12.0).ln() + arm * std::f64::consts::TAU / arms as f64;
        let spread = 0.025 + 0.06 * d;
        let (x, y) = (d * theta.cos() + rng.gauss() * spread, d * theta.sin() + rng.gauss() * spread);
        pts.push(place(x, y));
    }
    s.density(pts, ramp);
}

// ======================================================================
// Landscape
// ======================================================================

/// Fill the band `y0..y1` (full width) with a vertical gradient through
/// `ramp`, bottom colour first.
pub fn sky(s: &mut Screen, y0: impl Coord, y1: impl Coord, ramp: &[u8]) {
    let (lw, _) = s.logical_size();
    let (y0, y1) = (y0.f(), y1.f());
    s.gradient(-s.origin.0, y0, lw as f64, y1 - y0, ramp, 90);
}

/// A mountain range: a fractal ridge line between heights `low` and
/// `high`, filled down to the bottom of the screen in the foreground
/// colour. `roughness` 0.45 gives hills, 0.65 jagged peaks. Returns the
/// ridge points.
pub fn mountains(s: &mut Screen, rng: &mut Rng, low: impl Coord, high: impl Coord, roughness: f64) -> Vec<(f64, f64)> {
    let (lw, _) = s.logical_size();
    let (low, high) = (low.f(), high.f());
    let h = midpoint_displacement(rng, 8, roughness);
    let (mn, mx) = h.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &v| (a.0.min(v), a.1.max(v)));
    let span = (mx - mn).max(1e-9);
    let x0 = -s.origin.0;
    let ridge: Vec<(f64, f64)> = h
        .iter()
        .enumerate()
        .map(|(i, &v)| (x0 + lw as f64 * i as f64 / (h.len() - 1) as f64, low + (high - low) * (v - mn) / span))
        .collect();
    let mut poly = ridge.clone();
    let bottom = -s.origin.1 - 8.0;
    poly.push((x0 + lw as f64, bottom));
    poly.push((x0, bottom));
    s.polygon_fill(&poly);
    ridge
}

/// Snow on the parts of a ridge above `snowline`, `depth` units deep.
pub fn snowcaps(s: &mut Screen, ridge: &[(f64, f64)], snowline: f64, depth: f64, colour: u8) {
    let saved = s.fg.clone();
    s.fg(colour);
    for w in ridge.windows(2) {
        let (a, b) = (w[0], w[1]);
        if a.1 > snowline || b.1 > snowline {
            let da = depth * ((a.1 - snowline) / depth).clamp(0.0, 1.0);
            let db = depth * ((b.1 - snowline) / depth).clamp(0.0, 1.0);
            s.polygon_fill(&[a, b, (b.0, b.1 - db), (a.0, a.1 - da)]);
        }
    }
    s.fg = saved;
}

/// A sun with a vertical gradient (`ramp` from bottom to top) and,
/// if `stripes > 0`, horizontal gaps across its lower half that widen
/// towards the horizon — the retro-futurist sunset.
pub fn sun(s: &mut Screen, cx: impl Coord, cy: impl Coord, r: impl Coord, ramp: &[u8], stripes: u32) {
    let (cx, cy, r) = (cx.f(), cy.f(), r.f().abs());
    s.shade_circle(cx, cy, r, ramp, move |_, y| {
        let v = (y - (cy - r)) / (2.0 * r); // 0 bottom .. 1 top
        if stripes > 0 && v < 0.55 {
            let band = v / 0.55 * stripes as f64;
            let frac = band.fract();
            let gap = 0.5 * (1.0 - v / 0.55) + 0.08;
            if frac < gap {
                return f64::NAN;
            }
        }
        v
    });
}

/// Water from the bottom of the screen up to `top`: a base colour with
/// horizontal glints in `glint` that thin out towards the horizon.
pub fn sea(s: &mut Screen, rng: &mut Rng, top: impl Coord, base: u8, glint: u8, glints: usize) {
    let (lw, _) = s.logical_size();
    let top = top.f();
    let x0 = -s.origin.0;
    let bottom = -s.origin.1;
    let saved = s.fg.clone();
    s.fg(base).rect_fill(x0, bottom, lw as f64, top - bottom);
    s.fg(glint);
    let (xu, _) = s.units();
    for _ in 0..glints {
        let t = rng.f64().powf(0.7); // more near the horizon
        let y = bottom + (top - bottom) * t;
        let x = x0 + rng.range(0.0, lw as f64);
        let len = xu * rng.range(1.0, 6.0) * (1.4 - t);
        s.line(x, y, x + len, y);
    }
    s.fg = saved;
}

/// A shimmering reflection of a light source on water: horizontal dashes
/// centred on `cx`, from `top` down to `bottom`, widest near `top`.
#[allow(clippy::too_many_arguments)]
pub fn reflection(
    s: &mut Screen,
    rng: &mut Rng,
    cx: impl Coord,
    width: impl Coord,
    top: impl Coord,
    bottom: impl Coord,
    colour: u8,
) {
    let (cx, w, top, bottom) = (cx.f(), width.f(), top.f(), bottom.f());
    let (_, yu) = s.units();
    let saved = s.fg.clone();
    s.fg(colour);
    let mut y = top - yu;
    while y > bottom {
        let t = (top - y) / (top - bottom).max(1e-9);
        if rng.chance(0.75 - 0.4 * t) {
            let half = w * (1.0 - 0.6 * t) * rng.range(0.3, 1.0) / 2.0;
            let off = rng.gauss() * w * 0.12;
            s.line(cx + off - half, y, cx + off + half, y);
        }
        y -= yu * rng.range(1.0, 3.0);
    }
    s.fg = saved;
}

/// A perspective grid on the ground: lines converging on `(vx, horizon)`
/// and horizontal lines bunching up towards the horizon.
pub fn perspective_grid(s: &mut Screen, horizon: impl Coord, vx: impl Coord, verticals: u32, rows: u32) {
    let (lw, _) = s.logical_size();
    let (h, vx) = (horizon.f(), vx.f());
    let bottom = -s.origin.1;
    let x0 = -s.origin.0;
    let n = verticals.max(2);
    let rows = rows.max(1);
    // Verticals start where neighbouring lines are a few pixels apart, so
    // they don't merge into a solid wedge at the vanishing point.
    let (xu, _) = s.units();
    let t0 = (2.5 * xu * n as f64 / lw as f64).clamp(0.0, 0.6);
    let y_start = h - (h - bottom) * t0;
    for i in 0..=n * 3 {
        let x = x0 - lw as f64 + 3.0 * lw as f64 * i as f64 / (n * 3) as f64;
        let xs = vx + (x - vx) * t0;
        s.line(xs, y_start, x, bottom);
    }
    for j in 1..=rows {
        let t = (j as f64 / rows as f64).powi(2);
        let y = h - (h - bottom) * t;
        s.line(x0, y, x0 + lw as f64, y);
    }
}

/// A pine tree: stacked triangles with its base centre at `(x, y)`.
pub fn pine(s: &mut Screen, x: impl Coord, y: impl Coord, height: impl Coord) {
    let (x, y, h) = (x.f(), y.f(), height.f());
    let w = h * 0.36;
    s.rect_fill(x - w * 0.08, y, w * 0.16, h * 0.18);
    for k in 0..3 {
        let base = y + h * (0.12 + 0.24 * k as f64);
        let top = base + h * (0.5 - 0.08 * k as f64);
        let half = w * (1.0 - 0.25 * k as f64);
        s.triangle_fill(x - half, base, x + half, base, x, top);
    }
}

/// A row of pine trees along the baseline `y`, between `hmin` and `hmax`
/// tall, in the foreground colour.
pub fn forest(s: &mut Screen, rng: &mut Rng, y: impl Coord, count: usize, hmin: f64, hmax: f64) {
    let (lw, _) = s.logical_size();
    let y = y.f();
    let x0 = -s.origin.0;
    for _ in 0..count {
        let x = x0 + rng.range(0.0, lw as f64);
        pine(s, x, y + rng.range(-10.0, 10.0), rng.range(hmin, hmax));
    }
}

/// Soft stippled clouds in the band `y0..y1`.
pub fn clouds(s: &mut Screen, seed: u64, y0: impl Coord, y1: impl Coord, colour: u8, coverage: f64) {
    let n = Noise::new(seed);
    let (y0, y1) = (y0.f(), y1.f());
    let th = 1.0 - coverage.clamp(0.0, 1.0);
    s.stipple(colour, |x, y| {
        if y < y0 || y > y1 {
            return 0.0;
        }
        let band = ((y - y0) / (y1 - y0) * std::f64::consts::PI).sin();
        let v = n.fbm(x / 380.0, y / 110.0, 5) * band;
        ((v - th) * 4.0).clamp(0.0, 1.0)
    });
}

// ======================================================================
// City
// ======================================================================

/// Settings for [`skyline`].
#[derive(Clone, Debug, PartialEq)]
pub struct Skyline {
    /// Ground level.
    pub base: f64,
    /// Shortest building.
    pub min_height: f64,
    /// Tallest building.
    pub max_height: f64,
    /// Narrowest building.
    pub min_width: f64,
    /// Widest building.
    pub max_width: f64,
    /// Building colour.
    pub body: u8,
    /// Lit window colour.
    pub lit: u8,
    /// Unlit window colour (`None` to leave them as the body colour).
    pub unlit: Option<u8>,
    /// Fraction of windows lit.
    pub lit_fraction: f64,
    /// Window size `(w, h)`; 0 picks one pixel wide, two tall.
    pub window: (f64, f64),
    /// Window spacing `(dx, dy)`; 0 picks double the window size.
    pub spacing: (f64, f64),
    /// Chance of an antenna on top of a building.
    pub antennas: f64,
}

impl Default for Skyline {
    fn default() -> Skyline {
        Skyline {
            base: 0.0,
            min_height: 120.0,
            max_height: 600.0,
            min_width: 60.0,
            max_width: 180.0,
            body: 0,
            lit: 3,
            unlit: None,
            lit_fraction: 0.35,
            window: (0.0, 0.0),
            spacing: (0.0, 0.0),
            antennas: 0.25,
        }
    }
}

/// Draw a row of buildings across the screen with randomly lit windows,
/// assorted rooftops and antennas. Call it several times, back to front,
/// with darker colours and lower `lit_fraction` behind, for depth.
pub fn skyline(s: &mut Screen, rng: &mut Rng, cfg: &Skyline) {
    let (lw, _) = s.logical_size();
    let (xu, yu) = s.units();
    let (ww, wh) = (
        if cfg.window.0 > 0.0 { cfg.window.0 } else { xu.max(6.0) },
        if cfg.window.1 > 0.0 { cfg.window.1 } else { (2.0 * yu).max(10.0) },
    );
    let (sx, sy) = (
        if cfg.spacing.0 > 0.0 { cfg.spacing.0 } else { 2.0 * ww },
        if cfg.spacing.1 > 0.0 { cfg.spacing.1 } else { wh + (2.0 * yu).max(8.0) },
    );
    let saved = s.fg.clone();
    let mut x = -s.origin.0 - rng.range(0.0, cfg.max_width);
    let end = -s.origin.0 + lw as f64;
    while x < end {
        let w = rng.range(cfg.min_width, cfg.max_width);
        let h = rng.range(cfg.min_height, cfg.max_height);
        let top = cfg.base + h;
        s.fg(cfg.body).rect_fill(x, cfg.base, w, h);
        // Rooftop.
        match rng.int(0, 5) {
            0 => {
                // Stepped top.
                let w2 = w * 0.6;
                let h2 = h * rng.range(0.06, 0.15);
                s.rect_fill(x + (w - w2) / 2.0, top, w2, h2);
                let w3 = w2 * 0.5;
                s.rect_fill(x + (w - w3) / 2.0, top + h2, w3, h2 * 0.8);
            }
            1 => {
                // Spire.
                s.triangle_fill(x + w * 0.2, top, x + w * 0.8, top, x + w / 2.0, top + h * rng.range(0.12, 0.3));
            }
            2 => {
                // Slanted roof.
                s.triangle_fill(x, top, x + w, top, x + w, top + w * 0.3);
            }
            _ => {}
        }
        if rng.chance(cfg.antennas) {
            let ax = x + w * rng.range(0.3, 0.7);
            let ah = rng.range(30.0, 90.0);
            s.line(ax, top, ax, top + ah);
            if rng.chance(0.5) {
                s.fg(1u8).point(ax, top + ah);
                s.fg(cfg.body);
            }
        }
        // Windows on a grid inset from the walls.
        let margin_x = (w % sx) / 2.0 + (sx - ww) / 2.0;
        let mut wy = cfg.base + sy;
        while wy + wh < top - sy * 0.5 {
            let mut wx = x + margin_x;
            while wx + ww <= x + w - (sx - ww) / 2.0 {
                if rng.chance(cfg.lit_fraction) {
                    s.fg(cfg.lit).rect_fill(wx, wy, ww, wh);
                } else if let Some(c) = cfg.unlit {
                    s.fg(c).rect_fill(wx, wy, ww, wh);
                }
                wx += sx;
            }
            wy += sy;
        }
        x += w + rng.range(-w * 0.2, w * 0.15).max(-w * 0.2);
    }
    s.fg = saved;
}

fn norm(v: (f64, f64, f64)) -> (f64, f64, f64) {
    let l = (v.0 * v.0 + v.1 * v.1 + v.2 * v.2).sqrt().max(1e-12);
    (v.0 / l, v.1 / l, v.2 / l)
}
