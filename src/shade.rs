//! Shaded fills, dithered transparency, density plots, full-colour images
//! and sprites.
//!
//! A BBC screen shows only 2, 4 or 16 colours, so smooth tones are faked by
//! *dithering*: mixing two neighbouring colours in a fine pattern whose
//! proportions give the in-between shade. Everything here works that way.
//! The module adds methods to [`Screen`] and defines the [`Sprite`] type.
//!
//! # Ramps and shading values
//!
//! A *ramp* (`ramp: &[u8]`) is a list of logical colours from one end of a
//! shade to the other, such as `&[BLACK, BLUE, CYAN, WHITE]` (dark to light)
//! or any order you like. A shading function returns a value `t` for each
//! pixel, which picks a colour from the ramp:
//!
//! * `t ≤ 0` gives the first colour and `t ≥ 1` the last.
//! * In between, `t` is scaled to a position `p = t × (len − 1)` along the
//!   ramp. The pixel takes the colour at `⌊p⌋` or the next one, choosing the
//!   next one when the fractional part of `p` is above the dither threshold
//!   at that pixel. So a fraction of 0.25 gives about a quarter of the pixels
//!   the next colour, in the dither's pattern.
//! * `f64::NAN` leaves the pixel untouched, so a shading function can cut out
//!   any shape.
//! * An empty ramp draws nothing; a one-colour ramp gives a flat fill.
//!
//! The shading closures `f(x, y)` receive the centre of each pixel in logical
//! coordinates relative to the graphics origin: the same coordinates you
//! draw with (y up), *not* relative to the shape's own centre.
//!
//! Ramp colours are logical colours, wrapped to the mode's colour count, and
//! are combined with the screen using the current foreground **GCOL action**
//! (so `gcol(3, 0)` makes every shading EOR). The foreground *paint* is not
//! used. Everything is clipped to the graphics window, and nothing in this
//! module moves the graphics cursor.
//!
//! # Dithering
//!
//! [`Screen::set_dither`] chooses the threshold pattern ([`Dither`]):
//!
//! | Dither | Thresholds | Look |
//! |---|---|---|
//! | `None` | 0.5 everywhere | hard bands: each pixel takes the nearer colour |
//! | `Bayer4` | 4×4 ordered matrix, 16 levels | coarse "8-bit" crosshatch |
//! | `Bayer8` (default) | 8×8 ordered matrix, 64 levels | fine crosshatch |
//! | `Noise` | hashed per pixel | grainy stipple, the same on every run |
//! | `Checker` | 0.25 / 0.75 alternating | solid, checkerboard, solid |
//! | `FloydSteinberg` | error diffusion | for full-colour images; acts as `Bayer8` elsewhere |
//!
//! Patterns are anchored to the screen's pixel grid, so neighbouring shapes
//! dithered the same way join seamlessly.
//!
//! # Stippling: dithered transparency
//!
//! [`stipple`](Screen::stipple), [`stipple_circle`](Screen::stipple_circle)
//! and [`glow`](Screen::glow) paint one colour over what is already there,
//! on a fraction of the pixels. The closure returns a *coverage* `a` and a
//! pixel is painted when `a` is greater than the dither threshold at that
//! pixel. All thresholds lie strictly between 0 and 1, so:
//!
//! * `a ≤ 0` (or `NaN`) never paints and `a ≥ 1` always paints;
//! * in between, a fraction `a` of the pixels is painted: with `Bayer8`, a
//!   coverage of `k / 64` paints exactly `k` pixels of every 8×8 tile.
//!
//! Unpainted pixels keep their colour, so layers of stippling build up mist,
//! glows, clouds and shadows over a picture.
//!
//! # Density plots
//!
//! [`density`](Screen::density) counts how many points land in each pixel
//! and colours each pixel that was hit with
//! `t = ln(1 + hits) / ln(1 + most hits)`. The logarithm keeps sparse areas
//! visible next to very dense ones; the busiest pixel gets the last ramp
//! colour and pixels never hit are left alone.
//!
//! # Full colour to palette
//!
//! [`paint_rgb`](Screen::paint_rgb) and [`draw_image`](Screen::draw_image)
//! reduce full-colour [`Rgb`] values to the screen's palette. Each pixel gets
//! the nearest *steady* palette entry (flashing colours are never chosen),
//! measured by the weighted distance `2·ΔR² + 4·ΔG² + 3·ΔB²`
//! ([`Rgb::dist2`]). The dither decides how in-between colours are mixed:
//!
//! * `None`: the nearest colour, giving flat posterised areas.
//! * Ordered (`Bayer4`, `Bayer8`, `Noise`, `Checker`): before matching,
//!   `(threshold − 0.5) × spread` is added to each of red, green and blue,
//!   where `spread = 255 / (∛n − 1)` (at least 1 in the denominator) for `n`
//!   steady colours: 255 for the BBC's eight. With the BBC's primaries this
//!   gives the classic crosshatched look.
//! * `FloydSteinberg`: error diffusion. Pixels are matched row by row from
//!   the top, left to right, and each one's colour error is passed on to its
//!   unvisited neighbours (7/16 to the right, 3/16 below left, 5/16 below,
//!   1/16 below right). Smoother and more photographic.
//!
//! # Sprites
//!
//! A [`Sprite`] is a small grid of logical colours with transparency,
//! usually written as text art. [`Screen::sprite`] draws one *screen pixel
//! per sprite pixel* (or a block, with
//! [`sprite_scaled`](Screen::sprite_scaled)), with the sprite's **top-left**
//! corner at the pixel containing `(x, y)`, extending right and *down*.
//! Because sprites are measured in pixels rather than logical units, they
//! look wider in MODE 2 (8×4 units per pixel) than in MODE 1 (4×4).
//!
//! # Example
//!
//! ```
//! use pixel_art::prelude::*;
//!
//! let mut s = Screen::new(2);
//! s.gradient(0, 0, 1280, 1024, &[BLUE, CYAN, WHITE], 90);       // sky, dark at the bottom
//! s.sphere(640, 512, 200, &[BLACK, RED, YELLOW], (-1.0, 1.0, 1.0)); // lit from the top left
//! s.stipple(WHITE, |_, y| if y < 200.0 { 0.5 } else { 0.0 });   // a 50% mist near the ground
//!
//! assert_eq!(s.pixel_at(524, 626), Some(YELLOW)); // the highlight, facing the light
//! assert_eq!(s.pixel_at(780, 370), Some(BLACK));  // the shadowed side
//! ```

use crate::colour::{Physical, Rgb};
use crate::draw::Point;
use crate::export::Image;
use crate::pattern::Dither;
use crate::raster::FillRule;
use crate::screen::{Coord, Ink, Screen};

impl Screen {
    /// Shades the listed pixels: evaluates `f` at each pixel centre
    /// (origin-relative logical coordinates), skips `NaN`, and plots the
    /// dithered ramp colour with the foreground action.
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

    /// Shades every pixel in the graphics window with colours from `ramp`
    /// chosen by `f(x, y)`.
    ///
    /// For each pixel, `f` is called with the pixel's centre in logical
    /// coordinates relative to the graphics origin (y up) and returns `t`:
    /// `t ≤ 0` picks `ramp[0]`, `t ≥ 1` the last colour, values in between
    /// are dithered between neighbouring ramp entries with the screen's
    /// [`Dither`] setting, and `NaN` leaves the pixel untouched (see the
    /// [module docs](crate::shade)). Colours are plotted with the foreground
    /// GCOL action. An empty ramp draws nothing.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.set_dither(Dither::None) // hard bands, to make the result easy to check
    ///     .shade(&[BLACK, RED, YELLOW], |x, _y| x / 1280.0);
    /// assert_eq!(s.pixel_at(10, 500), Some(BLACK));
    /// assert_eq!(s.pixel_at(640, 500), Some(RED));
    /// assert_eq!(s.pixel_at(1270, 500), Some(YELLOW));
    /// ```
    ///
    /// Returning `NaN` outside a shape cuts it out:
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.shade(&[BLUE, WHITE], |x, y| {
    ///     let d = (x - 640.0).hypot(y - 512.0);
    ///     if d < 300.0 { d / 300.0 } else { f64::NAN }
    /// });
    /// assert_eq!(s.pixel_at(644, 514), Some(BLUE));  // the centre: t ≈ 0
    /// assert_eq!(s.pixel_at(100, 100), Some(BLACK)); // outside: untouched
    /// ```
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

    /// Shades the pixels whose centres lie in the rectangle
    /// `[x, x+w) × [y, y+h)`, with colours from `ramp` chosen by `f(x, y)`.
    ///
    /// `(x, y)` is the bottom-left corner for positive `w` and `h`; negative
    /// sizes extend left or down instead. A pixel is included when its
    /// *centre* is inside (left and bottom edges inclusive, right and top
    /// exclusive). For rectangles whose edges fall on pixel boundaries this
    /// is the same block [`rect_fill`](Screen::rect_fill) fills; otherwise
    /// it can be a pixel smaller, and a rectangle narrower than a pixel may
    /// cover nothing.
    ///
    /// `f` receives pixel centres in logical coordinates relative to the
    /// origin, as for [`shade`](Screen::shade), and its result picks from the
    /// ramp in the same way (`NaN` leaves the pixel alone).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1); // MODE 1: one pixel is 4×4 logical units
    /// s.shade_rect(0, 0, 40, 20, &[2], |_, _| 0.0); // a flat 10 × 5 pixel block
    /// assert_eq!(s.pixels().iter().filter(|&&c| c == 2).count(), 50);
    /// ```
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

    /// Shades a filled circle of radius `r` around `(cx, cy)` with colours
    /// from `ramp` chosen by `f(x, y)`.
    ///
    /// Covers the same pixels as [`circle_fill`](Screen::circle_fill): every
    /// pixel whose centre lies within `r` logical units of the centre (which
    /// snaps to a pixel centre). Unlike `circle_fill`, a circle too small to
    /// contain any pixel centre draws nothing. `r`'s sign is ignored.
    ///
    /// `f` receives pixel centres in logical coordinates relative to the
    /// graphics origin, *not* relative to `(cx, cy)`; its result picks from
    /// the ramp as for [`shade`](Screen::shade) (`NaN` leaves the pixel
    /// alone). See [`radial_gradient`](Screen::radial_gradient) and
    /// [`sphere`](Screen::sphere) for ready-made shadings.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// // Left half blue, right half white, inside the circle only.
    /// s.shade_circle(640, 512, 200, &[BLUE, WHITE], |x, _| if x < 640.0 { 0.0 } else { 1.0 });
    /// assert_eq!(s.pixel_at(560, 512), Some(BLUE));
    /// assert_eq!(s.pixel_at(720, 512), Some(WHITE));
    /// assert_eq!(s.pixel_at(1000, 512), Some(BLACK)); // outside the circle
    /// ```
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

    /// Shades a filled axis-aligned ellipse centred on `(cx, cy)` with
    /// colours from `ramp` chosen by `f(x, y)`.
    ///
    /// Covers every pixel whose centre satisfies
    /// `((x − cx) / rx)² + ((y − cy) / ry)² ≤ 1`, where the centre snaps to a
    /// pixel centre: the same pixels as
    /// [`ellipse_fill`](Screen::ellipse_fill), except that an ellipse too
    /// small to contain any pixel centre draws nothing. `rx` is the
    /// horizontal semi-axis and `ry` the vertical one, in logical units;
    /// signs are ignored.
    ///
    /// `f` receives pixel centres in logical coordinates relative to the
    /// graphics origin (not to the ellipse's centre); its result picks from
    /// the ramp as for [`shade`](Screen::shade).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// // Shade from the bottom of the ellipse (y = 412) to its top (y = 612).
    /// s.shade_ellipse(640, 512, 400, 100, &[RED, YELLOW], |_, y| (y - 412.0) / 200.0);
    /// assert_eq!(s.pixel_at(640, 420), Some(RED));
    /// assert_eq!(s.pixel_at(640, 605), Some(YELLOW));
    /// ```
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

    /// Shades a filled polygon with colours from `ramp` chosen by `f(x, y)`.
    ///
    /// Covers the same pixels as [`polygon_fill`](Screen::polygon_fill):
    /// vertices snapped to pixels, the non-zero winding rule, and the outline
    /// edges included. The polygon closes automatically; an empty list draws
    /// nothing. `f` receives pixel centres in logical coordinates relative to
    /// the graphics origin; its result picks from the ramp as for
    /// [`shade`](Screen::shade).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// let roof = [(200, 400), (1080, 400), (640, 900)];
    /// s.shade_polygon(&roof, &[RED, YELLOW], |_, y| (y - 400.0) / 500.0);
    /// assert_eq!(s.pixel_at(640, 410), Some(RED));    // the bottom: t ≈ 0
    /// assert_eq!(s.pixel_at(640, 880), Some(YELLOW)); // near the top: t ≈ 1
    /// ```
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

    /// Fills a rectangle with a dithered linear gradient through `ramp`,
    /// running in the direction `angle`.
    ///
    /// `angle` is in degrees, anticlockwise from east, and gives the
    /// direction in which `t` increases: 0 runs left → right, 90 bottom →
    /// top, 180 right → left, 270 top → bottom, and 45 diagonally up and to
    /// the right. `t` is 0 at the corner of the rectangle furthest *back*
    /// along that direction and 1 at the corner furthest forward, so the
    /// whole ramp always fits the rectangle. Directions are in logical units,
    /// so 45° is a true diagonal on the displayed picture in every mode.
    ///
    /// Covers the same pixels as [`shade_rect`](Screen::shade_rect) (pixel
    /// centres in `[x, x+w) × [y, y+h)`), dithered with the screen's
    /// [`Dither`] setting and plotted with the foreground GCOL action.
    ///
    /// # Arguments
    ///
    /// * `x`, `y`: bottom-left corner (for positive `w`, `h`), logical units
    ///   relative to the origin.
    /// * `w`, `h`: size in logical units.
    /// * `ramp`: colours from `t = 0` to `t = 1`.
    /// * `angle`: direction of increasing `t`, in degrees anticlockwise from
    ///   east.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gradient(0, 0, 1280, 1024, &[BLUE, CYAN, WHITE], 90); // sky: blue at the bottom
    /// assert_eq!(s.pixel_at(640, 4), Some(BLUE));
    /// assert_eq!(s.pixel_at(640, 1020), Some(WHITE));
    /// ```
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

    /// Fills a circle with a dithered radial gradient: `ramp[0]` at the
    /// centre, fading to the last colour at the rim. For glows, halos and
    /// suns.
    ///
    /// `t` is the distance from `(cx, cy)` divided by `r`, so it rises
    /// linearly from 0 at the centre to 1 at radius `r`. The pixels covered
    /// are those of [`shade_circle`](Screen::shade_circle). `r`'s sign is
    /// ignored.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.radial_gradient(640, 512, 300, &[WHITE, YELLOW, RED]);
    /// assert_eq!(s.pixel_at(644, 514), Some(WHITE)); // the centre pixel
    /// assert_eq!(s.pixel_at(640, 1000), Some(BLACK)); // outside the circle
    /// ```
    pub fn radial_gradient(&mut self, cx: impl Coord, cy: impl Coord, r: impl Coord, ramp: &[u8]) -> &mut Self {
        let (x0, y0, rr) = (cx.f(), cy.f(), r.f().abs().max(1e-9));
        self.shade_circle(x0, y0, rr, ramp, move |x, y| (x - x0).hypot(y - y0) / rr)
    }

    /// Draws a lit sphere: a disc shaded as a ball lit from the direction
    /// `light` (Lambertian, or "matt", lighting).
    ///
    /// Each pixel of the disc is treated as a point on the front half of a
    /// ball of radius `r`, with unit surface normal
    /// `n = ((x − cx) / r, (y − cy) / r, √(1 − nx² − ny²))`. Its brightness is
    /// `t = max(0, n · l)`, where `l` is `light` scaled to unit length, and
    /// `t` picks from `ramp` (dithered) as for [`shade`](Screen::shade). The
    /// point facing the light directly gets the last ramp colour; the side
    /// facing away gets solid `ramp[0]` (there is no ambient light).
    ///
    /// The disc covers the pixels of [`shade_circle`](Screen::shade_circle).
    ///
    /// # Arguments
    ///
    /// * `cx`, `cy`, `r`: centre and radius in logical units (`r`'s sign is
    ///   ignored).
    /// * `ramp`: colours from unlit (`t = 0`) to the brightest highlight
    ///   (`t = 1`).
    /// * `light`: the direction *towards* the light, as `(x, y, z)` with x to
    ///   the right, y up and z out of the screen towards the viewer. Any
    ///   length (it is normalised). `(-1.0, 1.0, 1.0)` lights from the top
    ///   left and slightly in front; `(0.0, 0.0, 1.0)` from the viewer,
    ///   making the centre brightest; `(1.0, 0.0, 0.0)` from the right, a
    ///   half-lit "half moon". A zero vector leaves the whole disc `ramp[0]`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.sphere(640, 512, 300, &[BLACK, BLUE, CYAN, WHITE], (-1.0, 1.0, 1.0));
    /// assert_eq!(s.pixel_at(500, 650), Some(WHITE)); // facing the light
    /// assert_eq!(s.pixel_at(820, 330), Some(BLACK)); // facing away
    /// ```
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

    /// Dithered transparency over the whole graphics window: paints `colour`
    /// on a fraction `f(x, y)` of the pixels, leaving the rest alone.
    ///
    /// For each pixel in the graphics window, `f` is called with the pixel's
    /// centre in logical coordinates relative to the graphics origin and
    /// returns a *coverage*. The pixel is painted `colour` (with the
    /// foreground GCOL action) when the coverage is greater than the dither
    /// threshold at that pixel, and otherwise left untouched:
    ///
    /// * coverage `≤ 0` or `NaN`: never painted;
    /// * coverage `≥ 1`: always painted;
    /// * in between: that fraction of pixels is painted, in the pattern of
    ///   the screen's [`Dither`] (with `Bayer8`, coverage `k / 64` paints `k`
    ///   pixels of every 8×8 tile; with `Dither::None`, only coverage above
    ///   0.5 paints, and then every pixel).
    ///
    /// Great for mist, glows, clouds and shadows.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    ///
    /// let mut s = Screen::new(1); // 320 × 256 pixels
    /// s.stipple(3, |_, _| 0.25);  // paint a quarter of the screen
    /// let painted = s.pixels().iter().filter(|&&c| c == 3).count();
    /// assert_eq!(painted, 320 * 256 / 4);
    /// ```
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

    /// [`stipple`](Screen::stipple) restricted to a circle: paints `colour`
    /// on a fraction `f(x, y)` of the pixels within `r` of `(cx, cy)`.
    ///
    /// Only pixels whose centres lie within `r` logical units of `(cx, cy)`
    /// are considered (the centre is used exactly, not snapped to a pixel).
    /// For each, `f` gets the pixel centre in logical coordinates relative to
    /// the graphics origin (not to the circle's centre) and returns a
    /// coverage; the pixel is painted `colour` with the foreground action
    /// when the coverage exceeds the dither threshold there, as described for
    /// [`stipple`](Screen::stipple). Clipped to the graphics window.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.stipple_circle(640, 512, 300, WHITE, |_, _| 1.0); // full coverage: a solid disc
    /// assert_eq!(s.pixel_at(640, 512), Some(WHITE));
    /// assert_eq!(s.pixel_at(640, 900), Some(BLACK)); // outside the circle
    /// ```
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

    /// A soft glow: `colour` stippled around `(cx, cy)`, dense in the middle
    /// and fading to nothing at radius `r`.
    ///
    /// The coverage at distance `d` from the centre is
    /// `strength × (1 − d / r)²`: a quadratic falloff that gives a bright core
    /// and a long soft edge. It is applied with
    /// [`stipple_circle`](Screen::stipple_circle), so unpainted pixels keep
    /// what was there and only a fraction of pixels (in the dither pattern)
    /// take `colour`, using the foreground GCOL action.
    ///
    /// # Arguments
    ///
    /// * `cx`, `cy`, `r`: centre and radius in logical units (`r`'s sign is
    ///   ignored).
    /// * `colour`: the logical colour to stipple.
    /// * `strength`: coverage at the very centre, normally 0 to 1. Values
    ///   above 1 make a solid core out to where the coverage drops below 1.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.glow(640, 512, 200, YELLOW, 0.8);
    /// let lit = s.pixels().iter().filter(|&&c| c == YELLOW).count();
    /// assert!(lit > 0);
    /// assert_eq!(s.pixel_at(900, 512), Some(BLACK)); // beyond the radius
    /// ```
    pub fn glow(&mut self, cx: impl Coord, cy: impl Coord, r: impl Coord, colour: u8, strength: f64) -> &mut Self {
        let (x0, y0, rr) = (cx.f(), cy.f(), r.f().abs().max(1e-9));
        self.stipple_circle(x0, y0, rr, colour, move |x, y| {
            let d = (x - x0).hypot(y - y0) / rr;
            strength * (1.0 - d).max(0.0).powi(2)
        })
    }

    /// Transforms every pixel in the graphics window: `f(px, py, colour)`
    /// returns the new colour.
    ///
    /// Unlike the rest of this module, `f` works in *pixel* coordinates:
    /// `px` from 0 at the left, `py` from 0 at the *top* (y down), as in
    /// [`get_px`](Screen::get_px). Pixels are visited row by row from the
    /// top, left to right, and `f` may keep state (it is `FnMut`). The new
    /// colour is written directly: wrapped to the mode's colour count, and
    /// ignoring the GCOL action and the paint.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.gcol(0, RED).rect_fill(0, 0, 640, 1024);
    /// s.map_pixels(|_, _, c| if c == RED { BLUE } else { c }); // recolour red to blue
    /// assert_eq!(s.pixel_at(100, 100), Some(BLUE));
    /// assert_eq!(s.pixel_at(1000, 100), Some(BLACK));
    /// ```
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

    /// Plots a cloud of points as a density map: pixels hit more often get
    /// colours further along `ramp`, on a logarithmic scale.
    ///
    /// Each point (logical coordinates relative to the graphics origin)
    /// counts one hit for the pixel containing it; points outside the
    /// graphics window are ignored. Every pixel hit at least once is then
    /// coloured with `t = ln(1 + hits) / ln(1 + most hits)`, dithered from
    /// `ramp` and plotted with the foreground GCOL action: the busiest pixel
    /// gets the last colour, and the logarithm keeps faint areas visible.
    /// Pixels never hit are left alone. Nothing happens if `ramp` is empty or
    /// no point lands in the window.
    ///
    /// Ideal for strange attractors and the chaos game, which produce
    /// millions of points; `points` can be any iterator, so they need not all
    /// be held in memory.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// let pts = [(100, 100), (100, 100), (100, 100), (600, 600)];
    /// s.density(pts, &[RED, YELLOW, WHITE]);
    /// assert_eq!(s.pixel_at(100, 100), Some(WHITE));  // 3 hits: the maximum
    /// assert_eq!(s.pixel_at(600, 600), Some(YELLOW)); // 1 hit: t = ln 2 / ln 4 = 0.5
    /// assert_eq!(s.pixel_at(900, 900), Some(BLACK));  // never hit
    /// ```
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

    /// Paints the graphics window from a full-colour function `f(x, y)`,
    /// reducing each pixel to the palette with the current dither.
    ///
    /// `f` is called with each pixel's centre in logical coordinates relative
    /// to the graphics origin (y up) and returns the [`Rgb`] colour wanted
    /// there. Each pixel gets the nearest *steady* palette colour (flashing
    /// entries are never chosen), mixed according to the screen's [`Dither`]:
    /// flat for `None`, crosshatched for the ordered dithers and error
    /// diffused for `FloydSteinberg` (details in the
    /// [module docs](crate::shade)). The chosen logical colour is plotted
    /// with the foreground GCOL action. With the BBC's eight primaries and an
    /// ordered dither this produces the classic crosshatched look.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut s = Screen::new(2);
    /// s.set_dither(Dither::None).paint_rgb(|x, _| {
    ///     if x < 640.0 { Rgb(250, 10, 10) } else { Rgb(20, 20, 200) }
    /// });
    /// assert_eq!(s.pixel_at(100, 100), Some(RED));   // nearest to (250, 10, 10)
    /// assert_eq!(s.pixel_at(1000, 100), Some(BLUE)); // nearest to (20, 20, 200)
    /// ```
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

    /// Draws a full-colour [`Image`] stretched over the rectangle
    /// `[x, x+w) × [y, y+h)`, reduced to the palette with the current dither.
    ///
    /// The image's top-left pixel goes at the rectangle's top-left corner
    /// `(x, y + h)`, so the picture appears the right way up. It is stretched
    /// to fill the rectangle exactly (the aspect ratio is *not* kept), using
    /// nearest-neighbour sampling: each screen pixel takes the image pixel
    /// under its centre. The screen pixels covered run from the one
    /// containing `(x, y)` to the one just inside `(x + w, y + h)`, clipped
    /// to the graphics window. Colours are matched to the palette as for
    /// [`paint_rgb`](Screen::paint_rgb) (nearest steady colour, dithered with
    /// the screen's [`Dither`]; `Dither::FloydSteinberg` suits photographs)
    /// and plotted with the foreground GCOL action.
    ///
    /// An image with no pixels draws nothing.
    ///
    /// # Arguments
    ///
    /// * `img`: the picture, for example from
    ///   [`Image::load_png`](crate::Image::load_png).
    /// * `x`, `y`: bottom-left corner in logical units relative to the
    ///   origin.
    /// * `w`, `h`: size in logical units; should be non-zero. A negative
    ///   value extends the rectangle left (or down) from `(x, y)` and mirrors
    ///   the image in that direction.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut img = Image::new(2, 1); // two pixels: red | white
    /// img.set(0, 0, Rgb(255, 0, 0));
    /// img.set(1, 0, Rgb(255, 255, 255));
    ///
    /// let mut s = Screen::new(2);
    /// s.set_dither(Dither::None).draw_image(&img, 640, 0, 160, 100);
    /// assert_eq!(s.pixel_at(650, 50), Some(RED));   // left half of the rectangle
    /// assert_eq!(s.pixel_at(790, 50), Some(WHITE)); // right half
    /// ```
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
    ///
    /// `cells` lists `(px, py, colour)` row by row, `width` cells per row.
    /// Picks the nearest steady palette entry by [`Rgb::dist2`], with ordered
    /// offsets or Floyd–Steinberg error diffusion depending on the dither,
    /// and plots it with the foreground action.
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

/// `v` scaled to unit length (a zero vector stays zero).
fn norm3(v: (f64, f64, f64)) -> (f64, f64, f64) {
    let l = (v.0 * v.0 + v.1 * v.1 + v.2 * v.2).sqrt().max(1e-12);
    (v.0 / l, v.1 / l, v.2 / l)
}

/// A small multi-coloured bitmap with transparency, for characters,
/// spaceships, trees and other repeated pixel art.
///
/// A sprite is a `width × height` grid in which each cell is either a
/// logical colour (`Some(c)`) or transparent (`None`). Cell `(0, 0)` is the
/// top-left; `x` runs right and `y` runs *down*, as in the text art it is
/// usually written in. The colours are logical, so how they look depends on
/// the screen's palette, and they are wrapped to the mode's colour count when
/// drawn.
///
/// Make one with [`from_art`](Sprite::from_art) (text, `.` for transparent),
/// [`from_glyph`](Sprite::from_glyph) (an 8×8 font character) or
/// [`new`](Sprite::new) and [`set`](Sprite::set); transform it with
/// [`flip_h`](Sprite::flip_h), [`flip_v`](Sprite::flip_v) and
/// [`recolour`](Sprite::recolour); draw it with [`Screen::sprite`] or
/// [`Screen::sprite_scaled`].
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
///
/// let ship = Sprite::from_art("
///     ..W..
///     .WCW.
///     WWWWW
///     R.R.R
/// ", &[('W', WHITE), ('C', CYAN), ('R', RED)]);
///
/// let mut s = Screen::new(2);
/// s.sprite(&ship, 600, 500);
/// let (px, py) = s.to_pixel(600, 500);          // the sprite's top-left pixel
/// assert_eq!(s.get_px(px + 2, py), Some(WHITE)); // top row: the nose
/// assert_eq!(s.get_px(px + 2, py + 1), Some(CYAN));
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sprite {
    w: u32,
    h: u32,
    px: Vec<Option<u8>>,
}

impl Sprite {
    /// Creates a fully transparent sprite `w` pixels wide and `h` high.
    ///
    /// Fill it in with [`set`](Sprite::set). `w × h` must fit in a `u32`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Sprite;
    ///
    /// let mut s = Sprite::new(3, 2);
    /// assert_eq!(s.get(0, 0), None);
    /// s.set(2, 1, Some(5));
    /// assert_eq!(s.get(2, 1), Some(5));
    /// ```
    pub fn new(w: u32, h: u32) -> Sprite {
        Sprite { w, h, px: vec![None; (w * h) as usize] }
    }

    /// Creates a sprite from text art: one line per row, one character per
    /// pixel, each looked up in `key`.
    ///
    /// * Each line is trimmed of leading and trailing whitespace, and blank
    ///   lines are skipped, so the art can be indented and start on the line
    ///   after the opening quote. (A row therefore cannot *begin* with
    ///   transparent spaces: use `.`.)
    /// * The first line is the top row. The width is the longest row, in
    ///   characters; shorter rows are padded with transparency on the right.
    /// * A character found in `key` gets that logical colour (the first
    ///   matching entry wins). Any other character, conventionally `.`, is
    ///   transparent; unlike [`Pattern::from_art`](crate::Pattern::from_art)
    ///   this never panics.
    ///
    /// # Examples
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
    /// assert_eq!(ship.height(), 4);
    /// assert_eq!(ship.get(2, 0), Some(WHITE)); // top row, middle
    /// assert_eq!(ship.get(0, 0), None);        // '.' is transparent
    /// assert_eq!(ship.get(4, 3), Some(RED));   // bottom-right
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

    /// Creates an 8×8 sprite from a font glyph, in one colour.
    ///
    /// The glyph's eight bytes are its rows, top first, and the most
    /// significant bit of each byte is the leftmost pixel (the `VDU 23`
    /// layout). Set bits become `colour`; clear bits are transparent.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{font, Sprite};
    ///
    /// let alien = Sprite::from_glyph(font::udg::ALIEN, 2);
    /// // ALIEN's top row is 0x18 = 0b0001_1000: pixels 3 and 4 set.
    /// assert_eq!(alien.get(3, 0), Some(2));
    /// assert_eq!(alien.get(0, 0), None);
    /// ```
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

    /// Width in sprite pixels.
    pub fn width(&self) -> u32 {
        self.w
    }

    /// Height in sprite pixels.
    pub fn height(&self) -> u32 {
        self.h
    }

    /// The colour at `(x, y)`, or `None` if that pixel is transparent or
    /// outside the sprite.
    ///
    /// `(0, 0)` is the top-left; `y` counts down.
    pub fn get(&self, x: u32, y: u32) -> Option<u8> {
        if x < self.w && y < self.h {
            self.px[(y * self.w + x) as usize]
        } else {
            None
        }
    }

    /// Sets the pixel at `(x, y)` to a logical colour, or to transparent with
    /// `None`.
    ///
    /// `(0, 0)` is the top-left; `y` counts down. Positions outside the
    /// sprite are ignored.
    pub fn set(&mut self, x: u32, y: u32, c: Option<u8>) {
        if x < self.w && y < self.h {
            self.px[(y * self.w + x) as usize] = c;
        }
    }

    /// Returns a copy mirrored left to right (pixel `x` moves to
    /// `width − 1 − x`).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Sprite;
    ///
    /// let s = Sprite::from_art("1.", &[('1', 1)]);
    /// assert_eq!(s.flip_h().get(1, 0), Some(1));
    /// assert_eq!(s.flip_h().get(0, 0), None);
    /// ```
    pub fn flip_h(&self) -> Sprite {
        let mut s = Sprite::new(self.w, self.h);
        for y in 0..self.h {
            for x in 0..self.w {
                s.set(self.w - 1 - x, y, self.get(x, y));
            }
        }
        s
    }

    /// Returns a copy mirrored top to bottom (row `y` moves to
    /// `height − 1 − y`).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Sprite;
    ///
    /// let s = Sprite::from_art("1\n.", &[('1', 1)]);
    /// assert_eq!(s.flip_v().get(0, 1), Some(1));
    /// ```
    pub fn flip_v(&self) -> Sprite {
        let mut s = Sprite::new(self.w, self.h);
        for y in 0..self.h {
            for x in 0..self.w {
                s.set(x, self.h - 1 - y, self.get(x, y));
            }
        }
        s
    }

    /// Returns a copy with every opaque pixel's colour passed through `f`;
    /// transparent pixels stay transparent.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let red = Sprite::from_art("RR.", &[('R', RED)]);
    /// let yellow = red.recolour(|c| if c == RED { YELLOW } else { c });
    /// assert_eq!(yellow.get(0, 0), Some(YELLOW));
    /// assert_eq!(yellow.get(2, 0), None);
    /// ```
    pub fn recolour(&self, f: impl Fn(u8) -> u8) -> Sprite {
        Sprite { w: self.w, h: self.h, px: self.px.iter().map(|p| p.map(&f)).collect() }
    }
}

impl Screen {
    /// Draws a sprite with its top-left corner at `(x, y)`, one sprite pixel
    /// per screen pixel.
    ///
    /// The sprite's top-left pixel lands in the screen pixel containing
    /// `(x, y)` (logical coordinates relative to the origin) and the sprite
    /// extends to the right and *downwards* on screen, covering
    /// `width × x_units` by `height × y_units` logical units (for example
    /// 4×4 units per sprite pixel in MODE 1, 8×4 in MODE 2, so sprites look
    /// twice as wide in MODE 2). Transparent pixels leave the screen alone;
    /// the others are combined with the screen using the foreground GCOL
    /// action (the foreground paint is not used), so an EOR sprite
    /// (`gcol(3, 0)`) can be drawn and then erased by drawing it again.
    /// Clipped to the graphics window. The graphics cursor does not move.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let spr = Sprite::from_art("
    ///     RG
    ///     B.
    /// ", &[('R', RED), ('G', GREEN), ('B', BLUE)]);
    /// let mut s = Screen::new(2); // MODE 2: one pixel is 8×4 logical units
    /// s.sprite(&spr, 400, 500);
    /// assert_eq!(s.pixel_at(400, 500), Some(RED));   // top-left at (x, y)
    /// assert_eq!(s.pixel_at(408, 500), Some(GREEN)); // one pixel right
    /// assert_eq!(s.pixel_at(400, 496), Some(BLUE));  // one pixel *down*
    /// assert_eq!(s.pixel_at(408, 496), Some(BLACK)); // transparent
    /// ```
    pub fn sprite(&mut self, s: &Sprite, x: impl Coord, y: impl Coord) -> &mut Self {
        self.sprite_scaled(s, x, y, 1, 1)
    }

    /// Draws a sprite magnified `sx` times across and `sy` times down, with
    /// its top-left corner at `(x, y)`.
    ///
    /// Each sprite pixel becomes a block of `sx × sy` screen pixels. The
    /// placement and plotting rules are those of
    /// [`sprite`](Screen::sprite): the top-left block starts at the screen
    /// pixel containing `(x, y)` and the sprite extends right and down;
    /// transparent pixels are skipped; the foreground GCOL action is used;
    /// output is clipped to the graphics window; the cursor does not move.
    ///
    /// # Arguments
    ///
    /// * `s`: the sprite.
    /// * `x`, `y`: where its top-left corner goes, in logical units relative
    ///   to the origin.
    /// * `sx`, `sy`: magnification in whole screen pixels; 0 is treated as 1.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let dot = Sprite::from_art("W", &[('W', WHITE)]);
    /// let mut s = Screen::new(1); // MODE 1: one pixel is 4×4 logical units
    /// s.sprite_scaled(&dot, 400, 500, 3, 2); // a 3 × 2 pixel block
    /// assert_eq!(s.pixels().iter().filter(|&&c| c != 0).count(), 6);
    /// assert_eq!(s.pixel_at(408, 496), Some(WHITE & 3)); // WHITE wraps to 3 in MODE 1
    /// ```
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
