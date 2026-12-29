//! Shaded fills: smooth values turned into dithered colour ramps, and
//! full-colour pictures reduced to the screen's palette.
//!
//! A *ramp* is a list of logical colours from dark to light (or any order
//! you like). Shading functions compute a value `t` for each pixel; `t = 0`
//! picks the first colour, `t = 1` the last, and values in between are
//! dithered between neighbouring entries using the screen's
//! [`Dither`] setting. Return `f64::NAN` to leave a pixel
//! untouched.

use crate::colour::{Physical, Rgb};
use crate::draw::Point;
use crate::export::Image;
use crate::pattern::Dither;
use crate::raster::FillRule;
use crate::screen::{Coord, Ink, Screen};

impl Screen {
    fn shade_list(&mut self, pixels: Vec<(i32, i32)>, ramp: &[u8], f: &dyn Fn(f64, f64) -> f64) {
        if ramp.is_empty() {
            return;
        }
        let d = self.dither;
        for (px, py) in pixels {
            let (ax, ay) = self.centre_abs(px, py);
            let t = f(ax - self.origin.0, ay - self.origin.1);
            if t.is_nan() {
                continue;
            }
            let c = d.pick(ramp, t, px, py);
            self.put(px, py, Ink::Colour(c));
        }
    }

    /// Shade every pixel in the graphics window with `f(x, y)` → `t`.
    pub fn shade(&mut self, ramp: &[u8], f: impl Fn(f64, f64) -> f64) -> &mut Self {
        let w = self.gwin;
        let mut px = Vec::with_capacity(((w.x1 - w.x0 + 1) * (w.y1 - w.y0 + 1)) as usize);
        for y in w.y0..=w.y1 {
            for x in w.x0..=w.x1 {
                px.push((x, y));
            }
        }
        self.shade_list(px, ramp, &f);
        self
    }

    /// Shade the rectangle `[x, x+w) × [y, y+h)`.
    pub fn shade_rect(
        &mut self,
        x: impl Coord,
        y: impl Coord,
        w: impl Coord,
        h: impl Coord,
        ramp: &[u8],
        f: impl Fn(f64, f64) -> f64,
    ) -> &mut Self {
        let (x, y, w, h) = (x.f(), y.f(), w.f(), h.f());
        let (x0, x1) = (x.min(x + w), x.max(x + w));
        let (y0, y1) = (y.min(y + h), y.max(y + h));
        let inside = |ax: f64, ay: f64| ax >= x0 && ax < x1 && ay >= y0 && ay < y1;
        let o = self.origin;
        let px = self.region_pixels(
            (x0 + o.0, y0 + o.1, x1 + o.0, y1 + o.1),
            &|ax, ay| inside(ax - o.0, ay - o.1),
            false,
        );
        self.shade_list(px, ramp, &f);
        self
    }

    /// Shade a filled circle.
    pub fn shade_circle(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        r: impl Coord,
        ramp: &[u8],
        f: impl Fn(f64, f64) -> f64,
    ) -> &mut Self {
        self.shade_ellipse(cx, cy, r.f(), r.f(), ramp, f)
    }

    /// Shade a filled axis-aligned ellipse.
    pub fn shade_ellipse(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        rx: impl Coord,
        ry: impl Coord,
        ramp: &[u8],
        f: impl Fn(f64, f64) -> f64,
    ) -> &mut Self {
        let (cx, cy) = self.abs(cx.f(), cy.f());
        let (cx, cy) = self.snap_abs(cx, cy);
        let (rx, ry) = (rx.f().abs().max(1e-9), ry.f().abs().max(1e-9));
        let inside = move |x: f64, y: f64| ((x - cx) / rx).powi(2) + ((y - cy) / ry).powi(2) <= 1.0 + 1e-9;
        let px = self.region_pixels((cx - rx, cy - ry, cx + rx, cy + ry), &inside, false);
        self.shade_list(px, ramp, &f);
        self
    }

    /// Shade a filled polygon.
    pub fn shade_polygon<P: Point>(&mut self, pts: &[P], ramp: &[u8], f: impl Fn(f64, f64) -> f64) -> &mut Self {
        let abs: Vec<(f64, f64)> = pts
            .iter()
            .map(|p| {
                let (x, y) = p.xy();
                self.abs(x, y)
            })
            .collect();
        let set = self.polygon_set(&abs, FillRule::NonZero, true);
        let mut px = Vec::new();
        set.for_each(|x, y| px.push((x, y)));
        self.shade_list(px, ramp, &f);
        self
    }

    /// A linear gradient across a rectangle. `angle` in degrees gives the
    /// direction of increasing `t`: 0 runs left→right, 90 bottom→top.
    #[allow(clippy::too_many_arguments)]
    pub fn gradient(
        &mut self,
        x: impl Coord,
        y: impl Coord,
        w: impl Coord,
        h: impl Coord,
        ramp: &[u8],
        angle: impl Coord,
    ) -> &mut Self {
        let (x, y, w, h) = (x.f(), y.f(), w.f(), h.f());
        let (s, c) = angle.f().to_radians().sin_cos();
        // Project the corners onto the direction to normalise t.
        let corners = [(x, y), (x + w, y), (x, y + h), (x + w, y + h)];
        let proj: Vec<f64> = corners.iter().map(|&(px, py)| px * c + py * s).collect();
        let lo = proj.iter().cloned().fold(f64::INFINITY, f64::min);
        let hi = proj.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let span = (hi - lo).max(1e-9);
        self.shade_rect(x, y, w, h, ramp, move |px, py| (px * c + py * s - lo) / span)
    }

    /// A filled circle shaded from `ramp[0]` at the centre to the last
    /// colour at the rim: glows, halos, suns.
    pub fn radial_gradient(&mut self, cx: impl Coord, cy: impl Coord, r: impl Coord, ramp: &[u8]) -> &mut Self {
        let (x0, y0, rr) = (cx.f(), cy.f(), r.f().abs().max(1e-9));
        self.shade_circle(x0, y0, rr, ramp, move |x, y| (x - x0).hypot(y - y0) / rr)
    }

    /// A lit sphere: a disc shaded with Lambertian lighting from direction
    /// `light` (x right, y up, z towards the viewer). `ramp` runs from the
    /// unlit colour to the brightest highlight.
    pub fn sphere(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        r: impl Coord,
        ramp: &[u8],
        light: (f64, f64, f64),
    ) -> &mut Self {
        let (x0, y0, rr) = (cx.f(), cy.f(), r.f().abs().max(1e-9));
        let l = norm3(light);
        self.shade_circle(x0, y0, rr, ramp, move |x, y| {
            let nx = (x - x0) / rr;
            let ny = (y - y0) / rr;
            let nz = (1.0 - nx * nx - ny * ny).max(0.0).sqrt();
            let d = nx * l.0 + ny * l.1 + nz * l.2;
            d.max(0.0)
        })
    }

    /// Dithered transparency: `f(x, y)` gives a coverage from 0 (leave the
    /// pixel alone) to 1 (paint it `colour`); in between, a matching
    /// fraction of pixels is painted in the dither pattern. Covers the
    /// graphics window. Great for mist, glows, clouds and shadows.
    pub fn stipple(&mut self, colour: u8, f: impl Fn(f64, f64) -> f64) -> &mut Self {
        let w = self.gwin;
        let o = self.origin;
        let d = self.dither;
        for py in w.y0..=w.y1 {
            for px in w.x0..=w.x1 {
                let (ax, ay) = self.centre_abs(px, py);
                let a = f(ax - o.0, ay - o.1);
                if a > d.threshold(px, py) {
                    self.put_unclipped(px, py, Ink::Colour(colour));
                }
            }
        }
        self
    }

    /// [`stipple`](Screen::stipple) restricted to a circle.
    pub fn stipple_circle(
        &mut self,
        cx: impl Coord,
        cy: impl Coord,
        r: impl Coord,
        colour: u8,
        f: impl Fn(f64, f64) -> f64,
    ) -> &mut Self {
        let (cx, cy) = self.abs(cx.f(), cy.f());
        let r = r.f().abs().max(1e-9);
        let inside = move |x: f64, y: f64| (x - cx).powi(2) + (y - cy).powi(2) <= r * r;
        let px = self.region_pixels((cx - r, cy - r, cx + r, cy + r), &inside, false);
        let o = self.origin;
        let d = self.dither;
        for (x, y) in px {
            let (ax, ay) = self.centre_abs(x, y);
            if f(ax - o.0, ay - o.1) > d.threshold(x, y) {
                self.put(x, y, Ink::Colour(colour));
            }
        }
        self
    }

    /// A soft glow: `colour` stippled around a point, fading from
    /// `strength` (0–1) at the centre to nothing at radius `r`.
    pub fn glow(&mut self, cx: impl Coord, cy: impl Coord, r: impl Coord, colour: u8, strength: f64) -> &mut Self {
        let (x0, y0, rr) = (cx.f(), cy.f(), r.f().abs().max(1e-9));
        self.stipple_circle(x0, y0, rr, colour, move |x, y| {
            let d = (x - x0).hypot(y - y0) / rr;
            strength * (1.0 - d).max(0.0).powi(2)
        })
    }

    /// Transform every pixel in the graphics window: `f(px, py, colour)`
    /// returns the new colour. Pixel coordinates, y down.
    pub fn map_pixels(&mut self, mut f: impl FnMut(i32, i32, u8) -> u8) -> &mut Self {
        let w = self.gwin;
        for py in w.y0..=w.y1 {
            for px in w.x0..=w.x1 {
                let old = self.raw(px, py);
                let new = f(px, py, old);
                self.set_px(px, py, new);
            }
        }
        self
    }

    /// Plot a cloud of points as a density map: pixels hit more often get
    /// colours further along `ramp` (log scale). Pixels never hit are left
    /// alone. Ideal for strange attractors and the chaos game.
    pub fn density<I, P>(&mut self, points: I, ramp: &[u8]) -> &mut Self
    where
        I: IntoIterator<Item = P>,
        P: Point,
    {
        if ramp.is_empty() {
            return self;
        }
        let w = self.gwin;
        let ww = (w.x1 - w.x0 + 1) as usize;
        let mut counts = vec![0u32; ww * (w.y1 - w.y0 + 1) as usize];
        for p in points {
            let (x, y) = p.xy();
            let (ax, ay) = self.abs(x, y);
            let (px, py) = self.px_of(ax, ay);
            if w.contains(px, py) {
                let i = (py - w.y0) as usize * ww + (px - w.x0) as usize;
                counts[i] = counts[i].saturating_add(1);
            }
        }
        let max = counts.iter().copied().max().unwrap_or(0);
        if max == 0 {
            return self;
        }
        let lmax = (max as f64).ln_1p();
        let d = self.dither;
        for (i, &n) in counts.iter().enumerate() {
            if n == 0 {
                continue;
            }
            let px = w.x0 + (i % ww) as i32;
            let py = w.y0 + (i / ww) as i32;
            let t = if lmax > 0.0 { (n as f64).ln_1p() / lmax } else { 1.0 };
            let c = d.pick(ramp, t, px, py);
            self.put(px, py, Ink::Colour(c));
        }
        self
    }

    // ------------------------------------------------------------------
    // Full colour → palette
    // ------------------------------------------------------------------

    /// Paint the graphics window from a full-colour function `f(x, y)`,
    /// reducing each pixel to the nearest steady palette colour with the
    /// current dither. With the BBC's eight primaries and ordered dither
    /// this produces the classic crosshatched look.
    pub fn paint_rgb(&mut self, f: impl Fn(f64, f64) -> Rgb) -> &mut Self {
        let w = self.gwin;
        let o = self.origin;
        let cells: Vec<(i32, i32, Rgb)> = (w.y0..=w.y1)
            .flat_map(|py| (w.x0..=w.x1).map(move |px| (px, py)))
            .map(|(px, py)| {
                let (ax, ay) = self.centre_abs(px, py);
                (px, py, f(ax - o.0, ay - o.1))
            })
            .collect();
        self.quantise_into((w.x1 - w.x0 + 1) as usize, &cells);
        self
    }

    /// Draw a full-colour image into the rectangle `[x, x+w) × [y, y+h)`,
    /// scaled to fit and reduced to the palette with the current dither.
    pub fn draw_image(
        &mut self,
        img: &Image,
        x: impl Coord,
        y: impl Coord,
        w: impl Coord,
        h: impl Coord,
    ) -> &mut Self {
        if img.width == 0 || img.height == 0 {
            return self;
        }
        let (x, y, w, h) = (x.f(), y.f(), w.f(), h.f());
        let (x0, y0) = self.abs(x, y);
        let (gx0, gy1) = self.px_of(x0, y0);
        let (gx1, gy0) = self.px_of(x0 + w - 1e-6, y0 + h - 1e-6);
        let r = crate::raster::PxRect { x0: gx0.min(gx1), y0: gy0.min(gy1), x1: gx0.max(gx1), y1: gy0.max(gy1) };
        let Some(r) = r.intersect(&self.gwin) else {
            return self;
        };
        let mut cells = Vec::new();
        for py in r.y0..=r.y1 {
            for px in r.x0..=r.x1 {
                let (ax, ay) = self.centre_abs(px, py);
                let u = ((ax - x0) / w).clamp(0.0, 0.999_999);
                let v = 1.0 - ((ay - y0) / h).clamp(0.000_001, 1.0);
                let sx = (u * img.width as f64) as u32;
                let sy = (v * img.height as f64) as u32;
                cells.push((px, py, img.get(sx.min(img.width - 1), sy.min(img.height - 1))));
            }
        }
        self.quantise_into((r.x1 - r.x0 + 1) as usize, &cells);
        self
    }

    /// Reduce a row-major block of RGB cells to palette colours.
    fn quantise_into(&mut self, width: usize, cells: &[(i32, i32, Rgb)]) {
        let candidates: Vec<(u8, Rgb)> = self
            .palette
            .iter()
            .enumerate()
            .filter_map(|(i, p)| match p {
                Physical::Solid(c) => Some((i as u8, *c)),
                Physical::Flashing(..) => None,
            })
            .collect();
        if candidates.is_empty() || cells.is_empty() {
            return;
        }
        let nearest = |c: (f64, f64, f64)| -> (u8, Rgb) {
            let q = Rgb(
                c.0.round().clamp(0.0, 255.0) as u8,
                c.1.round().clamp(0.0, 255.0) as u8,
                c.2.round().clamp(0.0, 255.0) as u8,
            );
            *candidates.iter().min_by_key(|(_, k)| k.dist2(q)).unwrap()
        };
        let d = self.dither;
        if d == Dither::FloydSteinberg {
            let height = cells.len() / width;
            let mut err = vec![(0.0f64, 0.0f64, 0.0f64); width * (height + 1) + 2];
            for (i, &(px, py, c)) in cells.iter().enumerate() {
                let (cx, cy) = (i % width, i / width);
                let e = err[i];
                let want = (c.0 as f64 + e.0, c.1 as f64 + e.1, c.2 as f64 + e.2);
                let (idx, got) = nearest(want);
                let q = (want.0 - got.0 as f64, want.1 - got.1 as f64, want.2 - got.2 as f64);
                let mut spread = |dx: isize, dy: usize, k: f64| {
                    let nx = cx as isize + dx;
                    if nx >= 0 && (nx as usize) < width {
                        let j = (cy + dy) * width + nx as usize;
                        if j < err.len() {
                            err[j].0 += q.0 * k;
                            err[j].1 += q.1 * k;
                            err[j].2 += q.2 * k;
                        }
                    }
                };
                spread(1, 0, 7.0 / 16.0);
                spread(-1, 1, 3.0 / 16.0);
                spread(0, 1, 5.0 / 16.0);
                spread(1, 1, 1.0 / 16.0);
                self.put(px, py, Ink::Colour(idx));
            }
        } else {
            let n = candidates.len() as f64;
            let spread = if d == Dither::None { 0.0 } else { 255.0 / (n.cbrt() - 1.0).max(1.0) };
            for &(px, py, c) in cells {
                let t = d.threshold(px, py) - 0.5;
                let o = t * spread;
                let (idx, _) = nearest((c.0 as f64 + o, c.1 as f64 + o, c.2 as f64 + o));
                self.put(px, py, Ink::Colour(idx));
            }
        }
    }
}

fn norm3(v: (f64, f64, f64)) -> (f64, f64, f64) {
    let l = (v.0 * v.0 + v.1 * v.1 + v.2 * v.2).sqrt().max(1e-12);
    (v.0 / l, v.1 / l, v.2 / l)
}

/// A small multi-coloured bitmap with transparency, for characters,
/// spaceships, trees and other repeated pixel art.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sprite {
    w: u32,
    h: u32,
    px: Vec<Option<u8>>,
}

impl Sprite {
    /// A fully transparent sprite.
    pub fn new(w: u32, h: u32) -> Sprite {
        Sprite { w, h, px: vec![None; (w * h) as usize] }
    }

    /// A sprite drawn as text. Each character is looked up in `key`;
    /// characters not in the key (use `.`) are transparent. Lines are
    /// trimmed, blank lines skipped, and short rows padded.
    ///
    /// ```
    /// use pixel_art::{Sprite, bbc::*};
    /// let ship = Sprite::from_art("
    ///     ..W..
    ///     .WCW.
    ///     WWWWW
    ///     R.R.R
    /// ", &[('W', WHITE), ('C', CYAN), ('R', RED)]);
    /// assert_eq!(ship.width(), 5);
    /// ```
    pub fn from_art(art: &str, key: &[(char, u8)]) -> Sprite {
        let rows: Vec<&str> = art.lines().map(str::trim).filter(|l| !l.is_empty()).collect();
        let w = rows.iter().map(|r| r.chars().count()).max().unwrap_or(0) as u32;
        let h = rows.len() as u32;
        let mut s = Sprite::new(w, h);
        for (y, row) in rows.iter().enumerate() {
            for (x, ch) in row.chars().enumerate() {
                if let Some(&(_, c)) = key.iter().find(|(k, _)| *k == ch) {
                    s.set(x as u32, y as u32, Some(c));
                }
            }
        }
        s
    }

    /// An 8×8 sprite from a font glyph in one colour.
    pub fn from_glyph(glyph: crate::font::Glyph, colour: u8) -> Sprite {
        let mut s = Sprite::new(8, 8);
        for (y, bits) in glyph.iter().enumerate() {
            for x in 0..8 {
                if bits & (0x80 >> x) != 0 {
                    s.set(x, y as u32, Some(colour));
                }
            }
        }
        s
    }

    /// Width in pixels.
    pub fn width(&self) -> u32 {
        self.w
    }

    /// Height in pixels.
    pub fn height(&self) -> u32 {
        self.h
    }

    /// The colour at `(x, y)`, or `None` if transparent.
    pub fn get(&self, x: u32, y: u32) -> Option<u8> {
        if x < self.w && y < self.h {
            self.px[(y * self.w + x) as usize]
        } else {
            None
        }
    }

    /// Set a pixel (`None` = transparent).
    pub fn set(&mut self, x: u32, y: u32, c: Option<u8>) {
        if x < self.w && y < self.h {
            self.px[(y * self.w + x) as usize] = c;
        }
    }

    /// Mirror left-right.
    pub fn flip_h(&self) -> Sprite {
        let mut s = Sprite::new(self.w, self.h);
        for y in 0..self.h {
            for x in 0..self.w {
                s.set(self.w - 1 - x, y, self.get(x, y));
            }
        }
        s
    }

    /// Mirror top-bottom.
    pub fn flip_v(&self) -> Sprite {
        let mut s = Sprite::new(self.w, self.h);
        for y in 0..self.h {
            for x in 0..self.w {
                s.set(x, self.h - 1 - y, self.get(x, y));
            }
        }
        s
    }

    /// Swap colours through a function.
    pub fn recolour(&self, f: impl Fn(u8) -> u8) -> Sprite {
        Sprite { w: self.w, h: self.h, px: self.px.iter().map(|p| p.map(&f)).collect() }
    }
}

impl Screen {
    /// Draw a sprite with its top-left corner at `(x, y)`, one sprite pixel
    /// per screen pixel, using the foreground action (so EOR sprites can be
    /// drawn and erased).
    pub fn sprite(&mut self, s: &Sprite, x: impl Coord, y: impl Coord) -> &mut Self {
        self.sprite_scaled(s, x, y, 1, 1)
    }

    /// Draw a sprite magnified `sx` × `sy` times.
    pub fn sprite_scaled(&mut self, s: &Sprite, x: impl Coord, y: impl Coord, sx: u32, sy: u32) -> &mut Self {
        let (sx, sy) = (sx.max(1) as i32, sy.max(1) as i32);
        let (ax, ay) = self.abs(x.f(), y.f());
        let (px0, py0) = self.px_of(ax, ay);
        for yy in 0..s.h {
            for xx in 0..s.w {
                if let Some(c) = s.get(xx, yy) {
                    for dy in 0..sy {
                        for dx in 0..sx {
                            self.put(px0 + xx as i32 * sx + dx, py0 + yy as i32 * sy + dy, Ink::Colour(c));
                        }
                    }
                }
            }
        }
        self
    }
}
