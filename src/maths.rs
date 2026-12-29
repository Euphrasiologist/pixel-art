//! Mathematical art: graphs, curves, fractals, attractors and the classic
//! hidden-line surface plot.
//!
//! Curve and attractor generators return plain point lists in their own
//! natural coordinates; a [`Viewport`] maps those onto the screen.

use crate::draw::Point;
use crate::rng::Rng;
use crate::screen::{Coord, Ink, Screen};
use std::f64::consts::{PI, TAU};

// ----------------------------------------------------------------------
// Viewport
// ----------------------------------------------------------------------

/// Maps a rectangle of "data" coordinates onto a rectangle of the screen.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Viewport {
    /// Data x range.
    pub x: (f64, f64),
    /// Data y range.
    pub y: (f64, f64),
    /// Screen rectangle `(left, bottom, right, top)` in logical coordinates.
    pub rect: (f64, f64, f64, f64),
}

impl Viewport {
    /// Data ranges mapped onto the BBC's full 1280×1024 screen.
    pub fn new(x: (f64, f64), y: (f64, f64)) -> Viewport {
        Viewport { x, y, rect: (0.0, 0.0, 1280.0, 1024.0) }
    }

    /// Data ranges mapped onto a screen's full logical area, inset by
    /// `margin` logical units.
    pub fn fit(screen: &Screen, x: (f64, f64), y: (f64, f64), margin: f64) -> Viewport {
        let (w, h) = screen.logical_size();
        Viewport { x, y, rect: (margin, margin, w as f64 - margin, h as f64 - margin) }
    }

    /// Choose the screen rectangle.
    pub fn on(mut self, left: impl Coord, bottom: impl Coord, right: impl Coord, top: impl Coord) -> Viewport {
        self.rect = (left.f(), bottom.f(), right.f(), top.f());
        self
    }

    /// Widen one of the data ranges so a unit is the same length on both
    /// axes (circles stay circular).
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

    /// Data → screen.
    pub fn map(&self, p: impl Point) -> (f64, f64) {
        let (x, y) = p.xy();
        let u = (x - self.x.0) / (self.x.1 - self.x.0);
        let v = (y - self.y.0) / (self.y.1 - self.y.0);
        (self.rect.0 + u * (self.rect.2 - self.rect.0), self.rect.1 + v * (self.rect.3 - self.rect.1))
    }

    /// Screen → data.
    pub fn unmap(&self, p: impl Point) -> (f64, f64) {
        let (sx, sy) = p.xy();
        let u = (sx - self.rect.0) / (self.rect.2 - self.rect.0);
        let v = (sy - self.rect.1) / (self.rect.3 - self.rect.1);
        (self.x.0 + u * (self.x.1 - self.x.0), self.y.0 + v * (self.y.1 - self.y.0))
    }

    /// Map a whole list of points.
    pub fn map_all<P: Point>(&self, pts: &[P]) -> Vec<(f64, f64)> {
        pts.iter().map(|p| self.map(*p)).collect()
    }
}

impl Screen {
    /// Run `f` with the graphics window temporarily set to a viewport's
    /// screen rectangle.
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

    /// Draw x and y axes through the data origin (or the nearest edge),
    /// with tick marks every `tick_x` / `tick_y` data units (0 for none).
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

    /// Dotted grid lines every `step_x` / `step_y` data units.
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
    /// column. Breaks the line where `f` is not finite.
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

    /// Graph a parametric curve `t ↦ (x, y)` for `t` in `t0..=t1`.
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

    /// Graph a polar curve `θ ↦ r` for `θ` in `th0..=th1` (radians).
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

    /// Plot data points as single pixels.
    pub fn scatter<P: Point>(&mut self, vp: &Viewport, pts: &[P]) -> &mut Self {
        for p in pts {
            let (x, y) = vp.map(*p);
            self.point(x, y);
        }
        self
    }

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

fn sample(n: usize, t0: f64, t1: f64, f: impl Fn(f64) -> (f64, f64)) -> Vec<(f64, f64)> {
    let n = n.max(2);
    (0..=n).map(|i| f(t0 + (t1 - t0) * i as f64 / n as f64)).collect()
}

/// A Lissajous figure `(sin(a t + δ), sin(b t))`, in `[-1, 1]²`.
pub fn lissajous(a: f64, b: f64, delta: f64, n: usize) -> Vec<(f64, f64)> {
    sample(n, 0.0, TAU * lcm_turns(a, b), |t| ((a * t + delta).sin(), (b * t).sin()))
}

/// A rose curve `r = cos(k θ)` with `k = n / d`, in `[-1, 1]²`.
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

/// A hypotrochoid (Spirograph inside a ring): ring radius `big_r`, wheel
/// radius `r`, pen distance `d` from the wheel's centre.
pub fn hypotrochoid(big_r: f64, r: f64, d: f64, samples: usize) -> Vec<(f64, f64)> {
    let turns = spiro_turns(big_r, r);
    sample(samples, 0.0, TAU * turns, |t| {
        let k = (big_r - r) / r;
        ((big_r - r) * t.cos() + d * (k * t).cos(), (big_r - r) * t.sin() - d * (k * t).sin())
    })
}

/// An epitrochoid (Spirograph outside a ring).
pub fn epitrochoid(big_r: f64, r: f64, d: f64, samples: usize) -> Vec<(f64, f64)> {
    let turns = spiro_turns(big_r, r);
    sample(samples, 0.0, TAU * turns, |t| {
        let k = (big_r + r) / r;
        ((big_r + r) * t.cos() - d * (k * t).cos(), (big_r + r) * t.sin() - d * (k * t).sin())
    })
}

/// A damped two-pendulum harmonograph. `freq` and `phase` hold
/// `[x1, x2, y1, y2]`; `damping` around 0.002–0.02.
pub fn harmonograph(freq: [f64; 4], phase: [f64; 4], damping: f64, t_max: f64, samples: usize) -> Vec<(f64, f64)> {
    sample(samples, 0.0, t_max, |t| {
        let e = (-damping * t).exp();
        (
            0.5 * e * ((freq[0] * t + phase[0]).sin() + (freq[1] * t + phase[1]).sin()),
            0.5 * e * ((freq[2] * t + phase[2]).sin() + (freq[3] * t + phase[3]).sin()),
        )
    })
}

/// Gielis' superformula: a single equation for starfish, flowers and
/// polygons.
pub fn superformula(m: f64, n1: f64, n2: f64, n3: f64, samples: usize) -> Vec<(f64, f64)> {
    sample(samples, 0.0, TAU, |t| {
        let a = ((m * t / 4.0).cos()).abs().powf(n2);
        let b = ((m * t / 4.0).sin()).abs().powf(n3);
        let r = (a + b).powf(-1.0 / n1);
        let r = if r.is_finite() { r } else { 0.0 };
        (r * t.cos(), r * t.sin())
    })
}

/// An Archimedean spiral of `turns` turns, radius 0 → 1.
pub fn spiral(turns: f64, samples: usize) -> Vec<(f64, f64)> {
    sample(samples, 0.0, 1.0, |u| {
        let a = u * turns * TAU;
        (u * a.cos(), u * a.sin())
    })
}

/// Sunflower-seed (phyllotaxis) points: `n` points at the golden angle,
/// filling the unit disc.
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

/// A Hilbert curve of the given order filling the unit square.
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

fn is_int(v: f64) -> bool {
    (v - v.round()).abs() < 1e-9
}

fn gcd(a: u64, b: u64) -> u64 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

fn spiro_turns(big_r: f64, r: f64) -> f64 {
    if is_int(big_r) && is_int(r) && r.abs() >= 1.0 {
        let (a, b) = (big_r.round().abs() as u64, r.round().abs() as u64);
        (b / gcd(a, b).max(1)) as f64
    } else {
        20.0
    }
}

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

/// Points of the Clifford attractor
/// `x' = sin(a y) + c cos(a x)`, `y' = sin(b x) + d cos(b y)`.
/// Try `(-1.4, 1.6, 1.0, 0.7)`. Range about `[-3, 3]²`.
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

/// Points of the Peter de Jong attractor
/// `x' = sin(a y) − cos(b x)`, `y' = sin(c x) − cos(d y)`.
/// Try `(1.4, -2.3, 2.4, -2.1)`. Range `[-2, 2]²`.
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

/// The Lorenz attractor (σ = 10, ρ = 28, β = 8/3) integrated with step
/// `dt`, as 3D points.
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

/// Barnsley's fern via its four affine maps. Range about
/// `x ∈ [-2.2, 2.7]`, `y ∈ [0, 10]`.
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

/// The chaos game: repeatedly jump `ratio` of the way towards a random
/// vertex. Three vertices and 0.5 give the Sierpiński triangle.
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
#[derive(Copy, Clone, Debug, PartialEq)]
pub enum Fractal {
    /// `z → z² + c`, `z₀ = 0`, `c` = the pixel.
    Mandelbrot,
    /// `z → z² + c` for a fixed `c`, `z₀` = the pixel.
    Julia(f64, f64),
    /// The Burning Ship: `z → (|Re z| + i|Im z|)² + c`.
    BurningShip,
    /// The Tricorn: `z → conj(z)² + c`.
    Tricorn,
}

/// A view of an escape-time fractal.
#[derive(Clone, Debug, PartialEq)]
pub struct FractalView {
    /// The fractal.
    pub kind: Fractal,
    /// Complex-plane point at the centre of the graphics window.
    pub centre: (f64, f64),
    /// Complex-plane width of the graphics window.
    pub width: f64,
    /// Iteration limit.
    pub max_iter: u32,
    /// Colour for points that never escape (`None` leaves them alone).
    pub inside: Option<u8>,
    /// How many times to run through the ramp (ping-pong). 0 maps the
    /// whole escape range onto the ramp once.
    pub cycles: f64,
}

impl FractalView {
    /// The whole Mandelbrot set.
    pub fn mandelbrot() -> FractalView {
        FractalView { kind: Fractal::Mandelbrot, centre: (-0.65, 0.0), width: 3.4, max_iter: 64, inside: Some(0), cycles: 0.0 }
    }

    /// A Julia set for constant `c = re + i·im`.
    pub fn julia(re: f64, im: f64) -> FractalView {
        FractalView { kind: Fractal::Julia(re, im), centre: (0.0, 0.0), width: 3.2, ..FractalView::mandelbrot() }
    }

    /// The Burning Ship.
    pub fn burning_ship() -> FractalView {
        FractalView { kind: Fractal::BurningShip, centre: (-0.45, -0.5), width: 3.4, ..FractalView::mandelbrot() }
    }

    /// Zoom to a centre and width.
    pub fn at(mut self, re: f64, im: f64, width: f64) -> FractalView {
        self.centre = (re, im);
        self.width = width;
        self
    }

    /// Set the iteration limit.
    pub fn iterations(mut self, n: u32) -> FractalView {
        self.max_iter = n.max(1);
        self
    }

    /// Set the inside colour.
    pub fn inside(mut self, c: Option<u8>) -> FractalView {
        self.inside = c;
        self
    }

    /// Set ramp cycling.
    pub fn cycles(mut self, cycles: f64) -> FractalView {
        self.cycles = cycles.max(0.0);
        self
    }

    /// The smooth escape count at a complex point, or `None` if it never
    /// escapes.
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
    /// Draw an escape-time fractal across the graphics window, colouring
    /// escaping points along `ramp` with the current dither.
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
/// hidden-line plot of `y = f(x, z)`, as drawn by countless BBC Micros.
#[derive(Clone, Debug, PartialEq)]
pub struct Surface {
    /// Range of x.
    pub x_range: (f64, f64),
    /// Range of z (depth).
    pub z_range: (f64, f64),
    /// Number of lines drawn front to back.
    pub rows: usize,
    /// Samples along each line.
    pub samples: usize,
    /// Screen position of the centre of the base.
    pub centre: (f64, f64),
    /// Half-width of the base on screen, in logical units.
    pub size: f64,
    /// Screen units per unit of height.
    pub height: f64,
    /// Viewing elevation in degrees (0 side-on, 90 straight down).
    pub tilt: f64,
    /// Rotation about the vertical axis, in degrees.
    pub turn: f64,
    /// Also draw the underside where it shows.
    pub underside: bool,
    /// Cycle through these colours row by row instead of using the
    /// foreground.
    pub row_colours: Vec<u8>,
}

impl Default for Surface {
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
    /// Draw a hidden-line surface plot of `height = f(x, z)`.
    ///
    /// ```no_run
    /// use pixel_art::{Screen, maths::Surface};
    /// let mut s = Screen::new(1);
    /// let surf = Surface { x_range: (-3.0, 3.0), z_range: (-3.0, 3.0), ..Surface::default() };
    /// s.surface(&surf, |x, z| { let r = (x * x + z * z).sqrt(); (r * 2.0).cos() * (-r / 2.0).exp() });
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
