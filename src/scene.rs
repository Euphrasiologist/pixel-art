//! Generative building blocks for the kinds of pictures BBC Micro Bot is
//! loved for: starfields, planets, nebulae and galaxies; skies, mountains,
//! suns, seas and forests; city skylines at night.
//!
//! The functions are deliberately small and composable: layer them, then
//! add your own details with the ordinary drawing primitives. Each one
//! draws straight onto a [`Screen`] with the usual machinery, so the usual
//! rules apply:
//!
//! * **Logical coordinates.** Positions, radii, widths and heights are in
//!   *logical units*: in the BBC modes a 1280×1024 space with (0, 0) at the
//!   bottom-left and y pointing up, whatever the mode's real resolution.
//!   They are measured from the graphics origin ([`Screen::origin`],
//!   normally the bottom-left corner). Arguments typed
//!   [`impl Coord`](Coord) accept any integer or float type.
//! * **Logical colours.** Colours are logical colour numbers (`u8`), shown
//!   as whatever physical colour the palette maps them to
//!   ([`Screen::palette`], [`Screen::palette_rgb`]). Numbers above the
//!   mode's colour count wrap round.
//! * **Clipping and plotting action.** Everything is clipped to the
//!   graphics window ([`Screen::graphics_window`]) and every pixel is
//!   written with the current `GCOL` action ([`Screen::gcol`],
//!   [`Screen::action`]). Normally that is action 0 (set, the default); with
//!   action 3 (EOR) a scene is exclusive-ORed onto what is already there.
//! * **Full screen means full screen.** Functions described as covering
//!   "the full width" span the whole logical width of the screen (from the
//!   left edge to the right edge, whatever the origin); functions covering
//!   "the graphics window" work pixel by pixel over the window only.
//!
//! # Ramps
//!
//! Many functions take a `ramp: &[u8]`, a list of logical colours that a
//! smooth value `t` between 0 and 1 is mapped through: `t = 0` gives
//! `ramp[0]`, `t = 1` the last entry, and values in between are dithered
//! between the two nearest entries using the screen's
//! [`Dither`](crate::Dither) setting ([`Screen::set_dither`]). Each
//! function says what `t` means (lighting, height, density, ...) and so
//! which end of the ramp is used for what. Repeat an entry
//! (`&[8, 9, 9, 10]`) to give it a bigger share. An empty ramp draws
//! nothing.
//!
//! # Randomness
//!
//! Functions that make random choices take either a `&mut Rng` or a
//! `seed`, never the system clock, so the same program always draws the
//! same picture.
//!
//! * [`Rng`] is a deterministic generator: the same seed gives the same
//!   sequence on every platform. Functions taking `&mut Rng` advance it, so
//!   the *order* of calls matters: adding a call early in a program changes
//!   everything drawn after it with the same generator. Use separate
//!   generators for parts you want to tweak independently.
//! * Functions taking a `seed: u64` ([`nebula`], [`clouds`],
//!   [`Planet::seed`]) build their own noise from it and don't touch any
//!   `Rng`.
//!
//! # Colours used and state left behind
//!
//! | Function | Draws with | Foreground afterwards |
//! |---|---|---|
//! | [`starfield`], [`sparkle`] | its colour arguments | restored |
//! | [`snowcaps`], [`sea`] | its colour arguments | restored |
//! | [`reflection`], [`skyline`] | its colour arguments | restored |
//! | [`mountains`], [`perspective_grid`] | the current foreground paint | unchanged |
//! | [`pine`], [`forest`] | the current foreground paint | unchanged |
//! | [`Planet`], [`nebula`], [`galaxy`] | its ramp | unchanged |
//! | [`sky`], [`sun`], [`clouds`] | its ramp or colour argument | unchanged |
//!
//! Functions that draw points, lines, rectangles or polygons (all except
//! [`Planet`], [`nebula`], [`galaxy`], [`sky`], [`sun`] and [`clouds`])
//! also move the graphics cursor, as any `PLOT` does, so don't rely on
//! where it is afterwards. Those six shade pixels directly and leave it
//! alone.
//!
//! # What's here
//!
//! | Item | Draws | Randomness |
//! |---|---|---|
//! | [`starfield`] | single-pixel stars with occasional sparkles, over the whole screen | `Rng` |
//! | [`sparkle`] | one cross-shaped glint, eight-pointed when large | none |
//! | [`nebula`] | wispy clouds of gas over the graphics window | `seed` |
//! | [`galaxy`] | a spiral galaxy plotted as a density map of `n` stars | `Rng` |
//! | [`Planet`], [`planet`] | a lit sphere: bands, craters, [`Ring`], atmosphere | `seed` |
//! | [`sky`] | a vertical gradient across the full width | none |
//! | [`sun`] | a disc with a vertical gradient and optional retro stripes | none |
//! | [`mountains`] | a fractal ridge filled down to the bottom of the screen | `Rng` |
//! | [`snowcaps`] | snow along the high parts of a ridge from [`mountains`] | none |
//! | [`clouds`] | stippled clouds in a horizontal band | `seed` |
//! | [`sea`] | water from the bottom of the screen to a horizon, with glints | `Rng` |
//! | [`reflection`] | a shimmering column of dashes under a light | `Rng` |
//! | [`perspective_grid`] | a receding floor grid | none |
//! | [`pine`] | one pine tree | none |
//! | [`forest`] | a row of pine trees | `Rng` |
//! | [`skyline`] with [`Skyline`] | a row of buildings with lit windows | `Rng` |
//!
//! # Layering: paint from back to front
//!
//! Every call paints over what is already there, except where a function
//! deliberately leaves pixels alone (the thin parts of a nebula, gaps in
//! sun stripes and rings, the speckled edges of clouds). So build a
//! picture like a painter, from the farthest thing to the nearest:
//!
//! 1. **Background**: [`sky`] (or [`Screen::clear`], or a gradient), then
//!    [`nebula`].
//! 2. **Distant lights**: [`starfield`], [`galaxy`], [`sparkle`]s.
//! 3. **Big bodies**: [`sun`], moons ([`Screen::sphere`]), [`Planet`]s and
//!    glows ([`Screen::glow`]).
//! 4. **Clouds**: [`clouds`] (stippled, so the sky shows through).
//! 5. **Land, farthest first**: several [`mountains`] calls from high and
//!    pale to low and dark, each followed by its [`snowcaps`] or a band of
//!    mist ([`Screen::stipple`]); or several [`skyline`] layers, the
//!    tallest and darkest behind.
//! 6. **Water or floor**: [`sea`] up to the horizon then [`reflection`]s
//!    of the sun or moon; or a [`perspective_grid`].
//! 7. **Foreground**: [`forest`], [`pine`]s, your own details and text.
//!
//! The examples `space.rs`, `landscape.rs`, `sunset.rs` and `city.rs` in
//! the crate's `examples` directory show complete pictures.
//!
//! # Example
//!
//! ```
//! use pixel_art::prelude::*;
//! use pixel_art::scene::{self, Planet, Ring};
//!
//! let mut s = Screen::new(2);                        // MODE 2: 16 colours
//! let mut rng = Rng::new(1981);
//! scene::sky(&mut s, 0, 1024, &[BLUE, BLACK]);       // blue at the bottom
//! scene::starfield(&mut s, &mut rng, 100, &[WHITE, CYAN]);
//! Planet::new(640, 640, 180, &[BLACK, RED, YELLOW, WHITE])
//!     .bands(5.0)
//!     .ring(Ring::new(&[RED, YELLOW]))
//!     .draw(&mut s);
//! s.gcol(0, GREEN);                                  // mountains use the foreground
//! let ridge = scene::mountains(&mut s, &mut rng, 100, 300, 0.5);
//! assert_eq!(ridge.len(), 257);
//! assert_eq!(s.pixel_at(640, 50), Some(GREEN));      // below the lowest point
//! ```

use crate::rng::{midpoint_displacement, Noise, Rng};
use crate::screen::{Coord, Screen};

// ======================================================================
// Space
// ======================================================================

/// Scatter `count` random stars over the whole screen: mostly single
/// pixels, about one in thirty a small [`sparkle`].
///
/// Each star is placed uniformly at random over the full logical screen
/// area (from edge to edge, whatever the graphics origin) and given a
/// colour picked uniformly from `colours`. Stars that fall outside the
/// graphics window are clipped away but still count towards `count`.
///
/// * About 29 in 30 stars are a single pixel, plotted like `PLOT 69`
///   ([`Screen::point`]).
/// * About 1 in 30 is a [`sparkle`] whose arms are 2–4 times the larger of
///   the pixel's logical width and height ([`Screen::units`]) long: 16–32
///   logical units in MODE 2.
///
/// # Arguments
///
/// * `s` — the screen to draw on.
/// * `rng` — the random generator. Advanced by four values per star (five
///   for a sparkle).
/// * `count` — how many stars to place. 100–300 suits a 1280×1024 screen.
/// * `colours` — logical colours to pick from. Repeat an entry to make it
///   more common: `&[WHITE, WHITE, WHITE, CYAN, YELLOW]` is mostly white.
///   If empty, nothing is drawn and `rng` is not advanced.
///
/// # State
///
/// The graphics foreground paint is restored afterwards. The graphics
/// cursor is moved. Pixels are written with the current `GCOL` action.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);                   // a new screen is all colour 0
/// s.gcol(0, RED);
/// let mut rng = Rng::new(42);
/// scene::starfield(&mut s, &mut rng, 200, &[WHITE, CYAN]);
/// let stars = s.pixels().iter().filter(|&&c| c != BLACK).count();
/// assert!(stars >= 150);                        // a few may share a pixel
/// assert!(s.pixels().iter().all(|c| [BLACK, WHITE, CYAN].contains(c)));
/// assert_eq!(s.foreground(), &Paint::Colour(RED)); // foreground restored
/// ```
pub fn starfield(s: &mut Screen, rng: &mut Rng, count: usize, colours: &[u8]) {
    if colours.is_empty() {
        return;
    }
    let (lw, lh) = s.logical_size();
    let (xu, yu) = s.units();
    let (ox, oy) = (-s.origin.0, -s.origin.1);
    let saved = s.fg.clone();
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
    s.fg = saved;
}

/// Draw a sparkle: a `+`-shaped glint centred on `(x, y)`, with a smaller
/// `×` added when it is large.
///
/// Draws a horizontal and a vertical line through `(x, y)`, each reaching
/// `size` logical units either side of the centre (so the cross is
/// `2 × size` across). If `size` is more than three times the larger of the
/// pixel's logical width and height ([`Screen::units`]), i.e. more than
/// 24 units in MODE 2 or 12 in MODE 1, it also draws two diagonal lines
/// reaching `0.35 × size` along each axis, giving an eight-pointed star.
///
/// # Arguments
///
/// * `x`, `y` — the centre, in logical coordinates.
/// * `size` — arm length in logical units, from the centre to the tip.
///   A negative size draws the same `+` but never the diagonals.
/// * `colour` — logical colour to draw in.
///
/// # State
///
/// The graphics foreground paint is restored afterwards; the graphics
/// cursor moves. The lines use the current `GCOL` action. With EOR
/// (action 3) the centre pixel, which every line crosses, is plotted an
/// even number of times and so ends up unchanged.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// scene::sparkle(&mut s, 640, 512, 40, YELLOW);
/// assert_eq!(s.pixel_at(640, 512), Some(YELLOW)); // centre
/// assert_eq!(s.pixel_at(670, 512), Some(YELLOW)); // on the horizontal arm
/// assert_eq!(s.pixel_at(640, 540), Some(YELLOW)); // on the vertical arm
/// assert_eq!(s.pixel_at(700, 512), Some(BLACK));  // past the end of the arm
/// assert_eq!(s.foreground(), &Paint::Colour(WHITE)); // MODE 2's default, restored
/// ```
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

/// A planetary ring for [`Planet::ring`]: a flat, banded disc with a hole,
/// seen at an angle, like Saturn's.
///
/// The ring is an annulus between [`inner`](Ring::inner) and
/// [`outer`](Ring::outer) planet radii, squashed vertically by
/// [`tilt`](Ring::tilt) so it looks like a flat disc seen from slightly
/// above, then rotated by [`angle`](Ring::angle). It is shaded through
/// [`colours`](Ring::colours) from the inner edge to the outer edge, with a
/// narrow gap (left undrawn, like Saturn's Cassini division) about 36% of
/// the way out, 7% of the ring's width wide.
///
/// The half of the ring on the near side of its long axis (below the
/// planet's centre when the angle is 0) passes in front of the planet; the
/// far half is hidden behind it. See [`Planet`] for the drawing order.
///
/// Create one with [`Ring::new`] and adjust the public fields with struct
/// update syntax.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene::{Planet, Ring};
///
/// // A thin, nearly edge-on ring tilted up to the right.
/// let ring = Ring { tilt: 0.12, angle: 20.0, ..Ring::new(&[RED, YELLOW, WHITE]) };
/// assert_eq!((ring.inner, ring.outer), (1.4, 2.2));
///
/// let mut s = Screen::new(2);
/// Planet::new(640, 512, 150, &[BLACK, BLUE, CYAN]).ring(ring).draw(&mut s);
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Ring {
    /// Radius of the inner edge, as a multiple of the planet's radius
    /// (default 1.4), measured in the ring's own plane, i.e. along its long
    /// axis on screen.
    ///
    /// Values below 1 start the ring inside the planet. The drawn ring's
    /// apparent height is `tilt` times its width, so even with `inner > 1`
    /// the planet usually covers part of the hole.
    pub inner: f64,
    /// Radius of the outer edge, as a multiple of the planet's radius
    /// (default 2.2), measured along the ring's long axis.
    ///
    /// Must be greater than [`inner`](Ring::inner), otherwise nothing is
    /// drawn.
    pub outer: f64,
    /// How open the ring appears: the ratio of its apparent height to its
    /// width (default 0.3).
    ///
    /// 1 is face-on (a circular annulus), small values nearly edge-on (a
    /// thin ellipse); 0.3 matches a typical view of Saturn. Clamped to
    /// `0.02..=1` when drawn.
    pub tilt: f64,
    /// Rotation of the ring's long axis on screen, in degrees anticlockwise
    /// from horizontal (default −12: sloping gently down to the right).
    pub angle: f64,
    /// Logical colours from the inner edge (`colours[0]`) to the outer edge
    /// (the last entry), dithered in between: a ramp across the ring's
    /// width. An empty list draws no ring.
    pub colours: Vec<u8>,
}

impl Ring {
    /// A ring in the given band colours with the default geometry: from 1.4
    /// to 2.2 planet radii, `tilt` 0.3 and `angle` −12°.
    ///
    /// `colours` runs from the inner edge to the outer edge; see
    /// [`Ring::colours`].
    pub fn new(colours: &[u8]) -> Ring {
        Ring { inner: 1.4, outer: 2.2, tilt: 0.3, angle: -12.0, colours: colours.to_vec() }
    }
}

/// A planet: a lit, shaded sphere with optional gas-giant cloud bands,
/// craters, a ring and an atmospheric rim.
///
/// Create one with [`Planet::new`], add features with the builder methods
/// ([`light`](Planet::light), [`ambient`](Planet::ambient),
/// [`bands`](Planet::bands), [`craters`](Planet::craters),
/// [`ring`](Planet::ring), [`atmosphere`](Planet::atmosphere),
/// [`seed`](Planet::seed)) and draw it with [`draw`](Planet::draw). The
/// fields are public too, and the builder methods just set them.
///
/// # Shading
///
/// Each pixel of the disc gets a brightness `t` from simple (Lambertian)
/// lighting: the cosine of the angle between the sphere's surface there
/// and the direction of the light, or 0 where the surface faces away.
/// Bands and craters then scale `t`, it is clamped to 0–1, lifted by the
/// ambient level (`ambient + (1 − ambient) × t`) and mapped through
/// [`ramp`](Planet::ramp): `ramp[0]` for the unlit side, the last entry for
/// the brightest highlight, dithered in between.
///
/// # Drawing order
///
/// 1. The far half of the [`ring`](Planet::ring), outside the planet's disc.
/// 2. The body: the shaded disc with its bands and craters.
/// 3. The [`atmosphere`](Planet::atmosphere), stippled around the lit edge.
/// 4. The near half of the ring, over the body.
///
/// Gaps in the ring and the unstippled parts of the atmosphere leave what
/// was there before, so draw the background and stars first. Drawing uses
/// the screen's dither setting and current `GCOL` action, is clipped to
/// the graphics window, and leaves the foreground colour and graphics
/// cursor unchanged.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene::{Planet, Ring};
///
/// let mut s = Screen::new(2);
/// Planet::new(640, 512, 200, &[BLUE, CYAN, WHITE]) // dark side BLUE
///     .bands(6.0)
///     .ring(Ring::new(&[RED, MAGENTA]))
///     .seed(7)
///     .draw(&mut s);
/// // The right-hand edge faces away from the default upper-left light.
/// assert_eq!(s.pixel_at(830, 512), Some(BLUE));
/// // The ring passes in front of the planet below its centre...
/// assert!(matches!(s.pixel_at(618, 406), Some(RED) | Some(MAGENTA)));
/// // ...and shows on either side of it.
/// assert!(matches!(s.pixel_at(992, 437), Some(RED) | Some(MAGENTA)));
/// ```
///
/// A cratered grey moon lit from the right:
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene::Planet;
///
/// let mut s = Screen::new(2);
/// s.palette_rgb(8, Rgb::hex(0x30303A)).palette_rgb(9, Rgb::hex(0x606070));
/// Planet::new(640, 512, 120, &[BLACK, 8, 9, WHITE])
///     .light(1.0, 0.2, 0.6)
///     .craters(18)
///     .seed(11)
///     .draw(&mut s);
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Planet {
    /// Centre x, in logical coordinates relative to the graphics origin.
    pub x: f64,
    /// Centre y, in logical coordinates relative to the graphics origin
    /// (y up).
    pub y: f64,
    /// Radius in logical units. Its absolute value is used, with a minimum
    /// of 1.
    ///
    /// Logical units are the same size horizontally and vertically on the
    /// exported picture, so the planet is round in every BBC mode even
    /// though MODE 2's pixels are twice as wide as they are tall.
    pub r: f64,
    /// Logical colours from the unlit side (`ramp[0]`) to the brightest
    /// highlight (the last entry), e.g. `&[BLACK, RED, YELLOW, WHITE]`.
    ///
    /// An empty ramp draws no body (the ring and atmosphere are still
    /// drawn).
    pub ramp: Vec<u8>,
    /// Direction *towards* the light, as `(x, y, z)`: x right, y up, z out
    /// of the screen towards the viewer. Only the direction matters (it is
    /// normalised when drawn).
    ///
    /// Default `(-0.6, 0.5, 0.65)`: from the upper left and in front. See
    /// [`Planet::light`] for examples.
    pub light: (f64, f64, f64),
    /// Brightness floor for the unlit side, 0–1 (default 0): the final
    /// brightness is `ambient + (1 − ambient) × t`.
    ///
    /// [`Planet::ambient`] clamps to 0–1; values written to this field
    /// directly are used as they are.
    pub ambient: f64,
    /// Number of cloud bands from the bottom of the disc to the top; 0
    /// (the default) or less for none. See [`Planet::bands`].
    pub bands: f64,
    /// Number of craters (default 0). See [`Planet::craters`].
    pub craters: usize,
    /// An optional [`Ring`] (default `None`).
    pub ring: Option<Ring>,
    /// Logical colour of an optional atmospheric rim on the lit side
    /// (default `None`). See [`Planet::atmosphere`].
    pub atmosphere: Option<u8>,
    /// Seed for the band swirls and the crater positions and sizes
    /// (default 1). See [`Planet::seed`].
    pub seed: u64,
}

impl Planet {
    /// Start a planet centred on `(x, y)` with radius `r`, shaded through
    /// `ramp` and lit from the upper left.
    ///
    /// Defaults: [`light`](Planet::light) `(-0.6, 0.5, 0.65)` (upper left,
    /// in front), [`ambient`](Planet::ambient) 0, no bands, no craters, no
    /// ring, no atmosphere, [`seed`](Planet::seed) 1. Nothing is drawn until
    /// you call [`draw`](Planet::draw).
    ///
    /// # Arguments
    ///
    /// * `x`, `y` — the centre, in logical coordinates relative to the
    ///   graphics origin.
    /// * `r` — the radius in logical units (absolute value used, at least 1).
    /// * `ramp` — logical colours from the unlit side (`ramp[0]`) to the
    ///   brightest highlight (the last entry).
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

    /// Set the direction *towards* the light: `x` right, `y` up, `z` out of
    /// the screen towards the viewer.
    ///
    /// The vector is normalised when drawn, so only its direction matters.
    /// The part of the sphere that faces this direction gets the last ramp
    /// colour; the side facing away gets `ramp[0]` (lifted by
    /// [`ambient`](Planet::ambient)). The `x`, `y` part also decides which
    /// edge the [`atmosphere`](Planet::atmosphere) rim appears on. A zero
    /// vector leaves the whole planet unlit.
    ///
    /// | Call | Lit from | Looks like |
    /// |---|---|---|
    /// | `.light(-0.6, 0.5, 0.65)` | upper left, in front (default) | mostly lit |
    /// | `.light(0.0, 0.0, 1.0)` | straight in front | full, brightest in the middle |
    /// | `.light(1.0, 0.0, 0.0)` | the right | right half lit |
    /// | `.light(-1.0, 0.3, -0.6)` | behind, to the left | a thin crescent on the left |
    pub fn light(mut self, x: f64, y: f64, z: f64) -> Planet {
        self.light = (x, y, z);
        self
    }

    /// Set the ambient brightness, 0–1: how far up the ramp the unlit side
    /// starts.
    ///
    /// The final value is `a + (1 − a) × t`, where `t` is the brightness
    /// from the light. So 0 (the default) leaves the night side in
    /// `ramp[0]`, 0.3 starts it 30% of the way along the ramp, and 1 paints
    /// the whole disc in the last colour. Values outside 0–1 are clamped.
    pub fn ambient(mut self, a: f64) -> Planet {
        self.ambient = a.clamp(0.0, 1.0);
        self
    }

    /// Add gas-giant cloud bands: `n` light/dark stripes from the bottom
    /// of the disc to the top, made to swirl by noise.
    ///
    /// The brightness is multiplied by `0.62 + 0.45 × b`, where `b` (0–1)
    /// follows a sine wave in the height on the sphere, making `n` complete
    /// dark-to-light cycles from the bottom of the disc to the top: `n` = 7
    /// gives seven light bands. The wave is pushed up and down by smooth
    /// noise (seeded by [`seed`](Planet::seed)) so the bands wobble and
    /// swirl. Bands stay horizontal whatever the ring's angle. Fractional
    /// values work; 0 or less means no bands. 4–10 looks good.
    pub fn bands(mut self, n: f64) -> Planet {
        self.bands = n;
        self
    }

    /// Add `n` craters, positioned and sized by the [`seed`](Planet::seed).
    ///
    /// Each crater is a circular patch on the visible face of the sphere,
    /// at a random position whose centre is never closer than about 3% of
    /// the radius to the edge of the disc, with a random radius of 0.02 to
    /// 0.22 times the planet's radius (measured over the sphere's surface).
    /// Inside a crater the brightness is multiplied by 0.2 to 0.9: darkest
    /// on the side nearer the light and brightest on the far side, so it
    /// looks like a hollow lit from the same direction as the planet. A
    /// thin rim just outside it (out to 1.25 times its radius) is 18%
    /// brighter. Overlapping craters combine. 10–30 suits a moon with a
    /// grey ramp.
    pub fn craters(mut self, n: usize) -> Planet {
        self.craters = n;
        self
    }

    /// Give the planet a [`Ring`], replacing any previous one.
    ///
    /// The far half of the ring is drawn before the planet and the near
    /// half after it; see [`Planet`] for the full order.
    pub fn ring(mut self, ring: Ring) -> Planet {
        self.ring = Some(ring);
        self
    }

    /// Add an atmospheric rim in logical colour `colour` along the lit edge,
    /// replacing any previous atmosphere colour.
    ///
    /// A band stretching 2.5 pixels (2.5 times the larger of the pixel's
    /// logical width and height) either side of the planet's edge is
    /// stippled with `colour` in the screen's dither pattern. It is densest
    /// exactly on the edge and fades to nothing at the inner and outer
    /// limits of the band. It appears only on the side the light comes
    /// from: strongest where the edge faces the light's `x`, `y` direction,
    /// fading to nothing a quarter of the way round, and fainter overall
    /// when the light is mostly in front (large `z`). It is drawn after the
    /// body, so it softens the lit limb and haloes a little way outside it.
    pub fn atmosphere(mut self, colour: u8) -> Planet {
        self.atmosphere = Some(colour);
        self
    }

    /// Set the seed for the band swirls and the crater positions and
    /// sizes (default 1).
    ///
    /// The planet builds its own noise and random generator from this
    /// seed, so it never consumes an external [`Rng`] and always looks the
    /// same for the same settings. Change it to get a different pattern of
    /// bands and craters.
    pub fn seed(mut self, seed: u64) -> Planet {
        self.seed = seed;
        self
    }

    /// Draw the planet onto `s`; the same as [`planet(s, self)`](planet).
    ///
    /// Draws the far half of the ring, the body, the atmosphere and the
    /// near half of the ring, in that order (see [`Planet`]). Uses the
    /// screen's dither setting and current `GCOL` action, is clipped to the
    /// graphics window, and leaves the foreground colour and graphics
    /// cursor unchanged. The planet can be drawn again, elsewhere or on
    /// another screen.
    pub fn draw(&self, s: &mut Screen) {
        planet(s, self)
    }
}

/// Draw a [`Planet`]: the far half of its ring, the body, the atmosphere,
/// then the near half of the ring.
///
/// This is what [`Planet::draw`] calls; see [`Planet`] for how the shading
/// works. Uses the screen's dither setting and current `GCOL` action, is
/// clipped to the graphics window, and leaves the foreground colour and
/// graphics cursor unchanged.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene::{self, Planet};
///
/// let mut s = Screen::new(2);
/// let moon = Planet::new(640, 512, 100, &[BLUE, WHITE]).ambient(1.0);
/// scene::planet(&mut s, &moon);              // ambient 1: all the last colour
/// assert_eq!(s.pixel_at(640, 512), Some(WHITE));
/// assert_eq!(s.pixel_at(800, 512), Some(BLACK)); // outside the disc
/// ```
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

/// Fill the graphics window with wispy clouds of gas, made from swirling
/// (domain-warped) noise.
///
/// For every pixel of the graphics window a smooth fractal noise value is
/// computed: [`Noise::fbm`] sampled at a position that is itself pushed
/// about by a second layer of noise, which gives the twisted, filamentary
/// look. Where the value is below a threshold of `1 − density` the pixel is
/// left untouched, so the background and any stars show through. Above
/// the threshold, the excess (scaled so that a noise value of 1 would give
/// `t = 1`, then slightly brightened by a power of 0.8) is mapped through
/// `ramp`. So `ramp[0]` is the faint outer edge of the gas and later
/// entries its thicker parts. Noise values near 1 are rare, so the last
/// colour appears only in the densest knots (more of it as `density`
/// rises).
///
/// The pattern is fixed to logical coordinates relative to the graphics
/// origin: the same `seed`, `density` and `scale` give the same clouds in
/// every mode.
///
/// # Arguments
///
/// * `s` — the screen; only its graphics window is affected.
/// * `seed` — selects the noise pattern: same seed, same nebula.
/// * `ramp` — logical colours from the faint edge to the densest parts.
///   Starting with a dark colour close to the background (deep navy on
///   black, say) gives soft edges.
/// * `density` — how much of the window the gas covers, 0–1 (clamped).
///   Roughly (it varies with the seed): 0.3 gives a few faint wisps (3% of
///   the area), 0.4 about 20%, 0.5 about half, 0.6 about 85%, and 0.7 or
///   more covers nearly everything. 0 draws nothing.
/// * `scale` — the size of the large cloud features, in logical units
///   (values below 1 count as 1). The noise changes over about this
///   distance: 150 gives small knots, 400 a few large clouds across a
///   1280-unit screen, 1000 one broad wash.
///
/// Draws with the screen's dither setting and current `GCOL` action; the
/// foreground colour and graphics cursor are unchanged. Draw it first,
/// over a cleared or gradient background, then put stars on top.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// scene::nebula(&mut s, 7, &[BLUE, MAGENTA, RED], 0.5, 400.0);
/// let gas = s.pixels().iter().filter(|&&c| c != BLACK).count();
/// assert!(gas > 0 && gas < s.pixels().len());       // some gas, some space
/// assert!(s.pixels().iter().all(|c| [BLACK, BLUE, MAGENTA, RED].contains(c)));
/// ```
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

/// Draw a spiral galaxy of `n` stars around `(cx, cy)`, coloured by how
/// crowded each pixel is.
///
/// The stars are generated in a disc of radius 1 and then fitted to the
/// screen:
///
/// * **Bulge.** One sixth of them (`n / 6`) form a round central blob,
///   normally distributed with a standard deviation of 0.11 × `r`.
/// * **Arms.** The rest are shared at random between `arms` logarithmic
///   spiral arms, evenly spaced around the centre. A star's distance from
///   the centre is between 0.08 × `r` and `r` (slightly favouring the
///   outer parts). Its angle is `2.6 × ln(12 × d)` radians (`d` being that
///   distance as a fraction of `r`) plus its arm's offset, so each arm
///   winds about one full turn anticlockwise going outwards. The winding is
///   fixed; there is no twist parameter. Each star is then scattered by
///   normally distributed noise whose spread grows from about 0.03 × `r`
///   near the core to 0.085 × `r` at the rim, so the arms fan out.
/// * **View.** The disc is squashed vertically by `tilt` to show it at an
///   angle, then the whole galaxy is rotated a fixed 0.35 radians (about
///   20°) anticlockwise.
///
/// Finally the points are plotted with [`Screen::density`]: each pixel's
/// hit count is mapped through `ramp` on a logarithmic scale, so `ramp[0]`
/// marks pixels hit once (the faint outskirts) and the last colour the
/// most crowded pixel (in the core). Pixels with no stars are left
/// untouched, as are stars outside the graphics window.
///
/// # Arguments
///
/// * `rng` — the random generator. Advanced for every star (even when
///   `ramp` is empty): four values per bulge star, six per arm star.
/// * `cx`, `cy` — the centre, in logical coordinates.
/// * `r` — the radius in logical units: the arms reach about this far
///   (the scatter takes a few stars a little beyond).
/// * `arms` — the number of spiral arms; 0 counts as 1. 2 gives a classic
///   two-armed spiral; 3 or more a busier one.
/// * `tilt` — vertical squash, applied before the rotation: 1 is face-on,
///   0.5 seen at 60° from face-on, near 0 almost edge-on. Not clamped; a
///   negative value mirrors the spiral.
/// * `ramp` — logical colours from the sparsest pixels (`ramp[0]`) to the
///   densest (last). Empty draws nothing.
/// * `n` — the total number of stars. More stars give denser, brighter
///   arms: 10 000–30 000 suits a radius of about 500 in MODE 1.
///
/// Uses the screen's dither setting and current `GCOL` action; the
/// foreground colour and graphics cursor are unchanged.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(1);                  // MODE 1: colours 0–3
/// let mut rng = Rng::new(3);
/// scene::galaxy(&mut s, &mut rng, 640, 512, 400, 2, 0.6, &[1, 2, 3], 20_000);
/// assert_ne!(s.pixel_at(640, 512), Some(0));   // the core is full of stars
/// assert_eq!(s.pixel_at(40, 40), Some(0));     // far outside: untouched
/// ```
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

/// Fill a horizontal band of the screen with a vertical gradient through
/// `ramp`, from `ramp[0]` at the bottom to the last colour at the top.
///
/// The band spans the full logical width of the screen (edge to edge,
/// whatever the graphics origin) and the heights from `y0` up to `y1`:
/// pixels whose centres lie at or above `y0` and below `y1`. The colour
/// depends only on the height: `ramp[0]` along the lower edge, the last
/// entry along the upper edge, dithered in between. If `y1` is below `y0`
/// the band still covers the heights between them, with `ramp[0]` at the
/// lower one. This is [`Screen::gradient`] at 90° across the whole width.
///
/// # Arguments
///
/// * `y0`, `y1` — the bottom and top of the band, in logical coordinates.
///   `sky(&mut s, 0, 1024, ramp)` fills a whole BBC screen; start at the
///   horizon to leave room for land or sea below.
/// * `ramp` — logical colours from the bottom (usually the horizon glow)
///   to the top of the sky, e.g. `&[YELLOW, RED, MAGENTA, BLUE]` for a
///   sunset.
///
/// Uses the screen's dither setting and current `GCOL` action, clipped to
/// the graphics window; the foreground colour and graphics cursor are
/// unchanged. It is usually the first thing drawn.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// scene::sky(&mut s, 300, 1024, &[RED, BLUE]);
/// assert_eq!(s.pixel_at(640, 302), Some(RED));    // lower edge: ramp[0]
/// assert_eq!(s.pixel_at(640, 1020), Some(BLUE));  // upper edge: last colour
/// assert_eq!(s.pixel_at(640, 200), Some(BLACK));  // below the band: untouched
/// ```
pub fn sky(s: &mut Screen, y0: impl Coord, y1: impl Coord, ramp: &[u8]) {
    let (lw, _) = s.logical_size();
    let (y0, y1) = (y0.f(), y1.f());
    s.gradient(-s.origin.0, y0, lw as f64, y1 - y0, ramp, 90);
}

/// Draw a mountain range: a random fractal ridge filled down to the bottom
/// of the screen in the current foreground colour. Returns the ridge line.
///
/// Generates 257 heights by one-dimensional midpoint displacement
/// ([`midpoint_displacement`] with 8 levels), rescales them so that the
/// lowest is exactly `low` and the highest exactly `high`, and spaces them
/// evenly across the full logical width of the screen, from the left edge
/// to the right edge whatever the graphics origin. The polygon between
/// that ridge and a line just below the bottom of the screen is filled
/// with the current graphics foreground paint and `GCOL` action, so **set
/// the colour first** (`s.gcol(0, colour)`); a pattern works too.
///
/// # Arguments
///
/// * `rng` — the random generator; advanced by 257 values.
/// * `low`, `high` — logical y of the lowest and highest points of the
///   ridge. If `low` is above `high` the ridge is turned upside down (the
///   peaks become valleys).
/// * `roughness` — how quickly the random bumps shrink: each finer level
///   of detail is `roughness` times the size of the one before. 0.45 gives
///   smooth rolling hills, 0.55 ordinary mountains, 0.65 jagged peaks; 1 or
///   more is just noise. As the ridge is always rescaled to fit
///   `low..=high`, roughness changes the shape, not the height.
///
/// # Returns
///
/// The ridge line: 257 `(x, y)` points from the left edge of the screen to
/// the right edge, in logical coordinates relative to the graphics origin.
/// Pass it to [`snowcaps`], or use it to stand trees and houses on the
/// slopes.
///
/// # State
///
/// The foreground colour is unchanged; the graphics cursor moves. For
/// depth, draw several ranges from back to front: the farthest highest
/// and palest, nearer ones lower and darker (see `examples/landscape.rs`).
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// let mut rng = Rng::new(7);
/// s.gcol(0, BLUE);
/// let ridge = scene::mountains(&mut s, &mut rng, 400, 700, 0.55);
/// assert_eq!(ridge.len(), 257);
/// assert_eq!((ridge[0].0, ridge[256].0), (0.0, 1280.0));  // edge to edge
/// let lowest = ridge.iter().map(|p| p.1).fold(f64::INFINITY, f64::min);
/// let highest = ridge.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max);
/// assert_eq!((lowest, highest), (400.0, 700.0));
/// assert_eq!(s.pixel_at(640, 300), Some(BLUE));   // below the ridge: filled
/// assert_eq!(s.pixel_at(640, 800), Some(BLACK));  // above the peaks: untouched
/// ```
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

/// Paint snow along the parts of a ridge that rise above `snowline`.
///
/// For each segment of `ridge` with at least one end above `snowline`,
/// fills a strip hanging down from the ridge. Below each end point the
/// strip is `depth` logical units deep, or exactly as deep as the point is
/// above the snowline if that is less (and zero for a point below it), and
/// it tapers in a straight line between the two ends. So the snow follows
/// the peaks like a cap, `depth` thick near the tops and thinning to
/// nothing where the ridge comes down to the snowline. (On a segment that
/// crosses the snowline the strip tapers to its lower end point, so a thin
/// wedge reaches a little below the snowline; with the closely spaced
/// points from [`mountains`], 5 units apart on a BBC screen, this is
/// invisible.)
///
/// # Arguments
///
/// * `ridge` — the ridge line, left to right: usually the points returned
///   by [`mountains`], but any polyline works.
/// * `snowline` — logical y above which there is snow.
/// * `depth` — the greatest thickness of the snow, measured straight down
///   from the ridge, in logical units.
/// * `colour` — logical colour of the snow.
///
/// Draws with the current `GCOL` action; the graphics foreground is
/// restored afterwards and the graphics cursor moves. Call it straight
/// after the [`mountains`] call that made the ridge, before drawing nearer
/// ranges over it.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// let ridge = [(0.0, 400.0), (640.0, 800.0), (1280.0, 400.0)]; // one peak
/// s.gcol(0, BLUE).polygon_fill(&ridge);
/// scene::snowcaps(&mut s, &ridge, 600.0, 80.0, WHITE);
/// assert_eq!(s.pixel_at(640, 760), Some(WHITE));  // just under the summit
/// assert_eq!(s.pixel_at(640, 650), Some(BLUE));   // more than 80 units down
/// assert_eq!(s.pixel_at(100, 405), Some(BLUE));   // below the snowline
/// ```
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

/// Draw a sun: a disc shaded from bottom to top through `ramp`, optionally
/// cut by horizontal stripes in its lower half (the retro-futurist
/// sunset).
///
/// The disc of radius `r` centred on `(cx, cy)` is shaded by height alone:
/// `ramp[0]` at its lowest point, the last colour at its highest, dithered
/// in between. For a setting sun put the warm horizon colours first:
/// `&[RED, YELLOW]`.
///
/// If `stripes > 0`, the lower 55% of the disc's height is divided into
/// `stripes` equal horizontal bands and the bottom part of each band is
/// left undrawn, so whatever is behind shows through. The gaps are thin
/// near the middle of the disc (8% of a band) and widen steadily towards
/// the bottom (58% of a band at the lowest point). The upper 45% is always
/// solid.
///
/// # Arguments
///
/// * `cx`, `cy` — the centre, in logical coordinates.
/// * `r` — the radius in logical units (absolute value used).
/// * `ramp` — logical colours from the bottom of the disc to the top.
/// * `stripes` — the number of bands in the lower part; 0 for a plain
///   disc. 5–8 looks right.
///
/// Uses the screen's dither setting and current `GCOL` action, clipped to
/// the graphics window; the foreground colour and graphics cursor are
/// unchanged. To sink it into the horizon, draw the sun first and the
/// ground or sea over its lower part afterwards.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let lit = |s: &Screen| s.pixels().iter().filter(|&&c| c != BLACK).count();
///
/// let mut plain = Screen::new(2);
/// plain.set_dither(Dither::None);               // hard bands: exact colours
/// scene::sun(&mut plain, 640, 512, 256, &[RED, YELLOW], 0);
/// assert_eq!(plain.pixel_at(640, 350), Some(RED));     // lower half: ramp[0]
/// assert_eq!(plain.pixel_at(640, 700), Some(YELLOW));  // upper half: last colour
///
/// let mut striped = Screen::new(2);
/// scene::sun(&mut striped, 640, 512, 256, &[RED, YELLOW], 6);
/// assert!(lit(&striped) < lit(&plain));         // the gaps are left undrawn
/// ```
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

/// Draw water from the bottom of the screen up to the horizon `top`: a
/// solid `base` colour with short horizontal glints in `glint`.
///
/// First fills the full width of the screen, from its bottom edge up to
/// (not including) `top`, with `base`. Then draws `glints` short horizontal
/// lines in `glint` at random positions. Their heights are biased towards
/// the horizon (the height fraction is `u^0.7` for a uniform random `u`),
/// so they crowd together in the distance, and they get shorter with
/// distance: about 1–8 pixels long at the bottom of the screen and 1–2
/// at the horizon.
///
/// # Arguments
///
/// * `rng` — the random generator; advanced by three values per glint.
/// * `top` — logical y of the horizon, where the water ends.
/// * `base` — logical colour of the water.
/// * `glint` — logical colour of the glints (a lighter shade of the water,
///   or the sky colour).
/// * `glints` — how many glints to draw; 100–300 suits a full-width sea.
///
/// Draws with the current `GCOL` action; the graphics foreground is
/// restored afterwards and the graphics cursor moves. Follow it with
/// [`reflection`] for the path of light under a sun or moon.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// let mut rng = Rng::new(1);
/// scene::sea(&mut s, &mut rng, 300, BLUE, CYAN, 100);
/// assert!(matches!(s.pixel_at(640, 150), Some(BLUE) | Some(CYAN)));
/// assert_eq!(s.pixel_at(640, 500), Some(BLACK));  // above the horizon: untouched
/// assert!(s.pixels().contains(&CYAN));            // some glints
/// ```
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

/// Draw the shimmering reflection of a light (sun, moon, street lamp) on
/// water: a column of horizontal dashes below it, widest near `top`.
///
/// Works downwards from one pixel row below `top` to `bottom`, stepping
/// down 1–3 pixel rows at a time. At each step it draws, with a
/// probability falling from 75% at the top to 35% at the bottom, one
/// horizontal dash centred near `cx` (shifted sideways by normally
/// distributed noise with a standard deviation of 12% of `width`). The
/// longest possible dash is `width` at the top, shrinking to 40% of that
/// at the bottom, and each dash is a random 30–100% of the longest for its
/// height. So the reflection is broad and dense at the horizon and breaks
/// up into scattered flecks further down.
///
/// # Arguments
///
/// * `rng` — the random generator; advanced by two values per step, five
///   when a dash is drawn.
/// * `cx` — logical x of the light being reflected (the centre of the
///   column).
/// * `width` — the longest dash, in logical units (at the top).
/// * `top` — logical y where the reflection starts: usually the horizon,
///   the `top` given to [`sea`].
/// * `bottom` — logical y where it ends. Must be below `top`, otherwise
///   nothing is drawn.
/// * `colour` — logical colour of the dashes.
///
/// Draws with the current `GCOL` action; the graphics foreground is
/// restored afterwards and the graphics cursor moves. Draw it after
/// [`sea`].
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// let mut rng = Rng::new(5);
/// scene::reflection(&mut s, &mut rng, 640, 200, 400, 100, YELLOW);
/// // Find the logical height of every yellow pixel.
/// let w = s.width() as usize;
/// let ys: Vec<f64> = (0..s.pixels().len())
///     .filter(|&i| s.pixels()[i] == YELLOW)
///     .map(|i| s.from_pixel((i % w) as i32, (i / w) as i32).1)
///     .collect();
/// assert!(!ys.is_empty());
/// assert!(ys.iter().all(|&y| y > 100.0 && y < 400.0));
/// ```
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

/// Draw a perspective floor grid: lines receding towards a vanishing point
/// on the horizon, crossed by horizontal lines that bunch up towards it.
///
/// The ground between the bottom of the screen and `horizon` is drawn as a
/// flat, tiled plane seen in perspective:
///
/// * **Receding lines.** `3 × verticals + 1` straight lines, all aimed at
///   the vanishing point `(vx, horizon)`. Along the bottom edge of the
///   screen they are evenly spaced, one screen width divided by
///   `verticals` apart, and they extend a full screen width beyond each
///   side so the edges stay filled whatever `vx` is. They stop short of
///   the vanishing point, at the height where neighbouring lines would be
///   about 2.5 pixels apart, so they don't merge into a solid wedge; but
///   they always reach at least 40% of the way from the bottom of the
///   screen to the horizon.
/// * **Cross lines.** `rows` horizontal lines across the full width, at
///   heights `horizon − (horizon − bottom) × (j / rows)²` for `j` = 1 to
///   `rows`, where `bottom` is the bottom edge of the screen. The last one
///   runs along the bottom edge and the rest crowd closer together towards
///   the horizon. No line is drawn on the horizon itself.
///
/// Everything is drawn in the current graphics foreground paint and
/// `GCOL` action, so set the colour first. The foreground colour is
/// unchanged; the graphics cursor moves. Draw the horizon line yourself if
/// you want one.
///
/// # Arguments
///
/// * `horizon` — logical y of the horizon.
/// * `vx` — logical x of the vanishing point; 640 centres it on a BBC
///   screen.
/// * `verticals` — how many gaps between receding lines there are across
///   the bottom edge of the screen (at least 2; smaller values count as 2).
/// * `rows` — how many horizontal lines to draw (at least 1).
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// s.gcol(0, MAGENTA);
/// scene::perspective_grid(&mut s, 400, 640, 12, 10);
/// assert_eq!(s.pixel_at(320, 0), Some(MAGENTA));   // the bottom cross line
/// assert_eq!(s.pixel_at(640, 200), Some(MAGENTA)); // the central receding line
/// assert_eq!(s.pixel_at(640, 600), Some(BLACK));   // above the horizon: untouched
/// ```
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

/// Draw a pine tree whose trunk stands on `(x, y)`: a short trunk under
/// three stacked triangles, in the current foreground colour.
///
/// Every part is proportional to `height` (`h` below), and centred on `x`:
///
/// | Part | Bottom | Top | Width |
/// |---|---|---|---|
/// | trunk (rectangle) | `y` | `y + 0.18h` | `0.058h` |
/// | lower tier (triangle) | `y + 0.12h` | `y + 0.62h` | `0.72h` |
/// | middle tier | `y + 0.36h` | `y + 0.78h` | `0.54h` |
/// | top tier | `y + 0.60h` | `y + 0.94h` | `0.36h` |
///
/// So the tip is at `y + 0.94 × height` and the tree is 0.72 × `height`
/// wide at its widest. A negative height draws it upside down.
///
/// Drawn in the current graphics foreground paint and `GCOL` action, so
/// set the colour first. The tiers overlap and overlapping parts are
/// plotted twice, which gives odd results with EOR (action 3). The
/// foreground colour is unchanged; the graphics cursor moves.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// s.gcol(0, GREEN);
/// scene::pine(&mut s, 640, 100, 400);
/// assert_eq!(s.pixel_at(640, 300), Some(GREEN));  // inside the tiers
/// assert_eq!(s.pixel_at(640, 500), Some(BLACK));  // above the tip (100 + 376)
/// ```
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

/// Draw a row of `count` pine trees along the baseline `y`, in the current
/// foreground colour.
///
/// Each tree is a [`pine`] at a random x across the full width of the
/// screen, standing on a random height within 10 logical units of `y` (so
/// the row looks natural rather than regimented), with a random height
/// between `hmin` and `hmax`. The trees are drawn in the order generated,
/// all in the current graphics foreground paint and `GCOL` action, so the
/// row reads as one silhouette. For depth, draw several rows from back to
/// front, the farther ones smaller and paler.
///
/// # Arguments
///
/// * `rng` — the random generator; advanced by three values per tree.
/// * `y` — logical y of the baseline the trunks stand on (±10).
/// * `count` — how many trees; 20–40 makes a dense treeline across a
///   1280-unit screen.
/// * `hmin`, `hmax` — the range of tree heights, in logical units. The tip
///   of a tree is at 0.94 × its height (see [`pine`]).
///
/// The foreground colour is unchanged; the graphics cursor moves.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// let mut rng = Rng::new(9);
/// s.gcol(0, GREEN);
/// scene::forest(&mut s, &mut rng, 200, 30, 80.0, 160.0);
/// assert!(s.pixels().contains(&GREEN));
/// // The tallest possible tip is at 210 + 0.94 × 160, about 360.
/// assert_eq!(s.pixel_at(640, 400), Some(BLACK));
/// ```
pub fn forest(s: &mut Screen, rng: &mut Rng, y: impl Coord, count: usize, hmin: f64, hmax: f64) {
    let (lw, _) = s.logical_size();
    let y = y.f();
    let x0 = -s.origin.0;
    for _ in 0..count {
        let x = x0 + rng.range(0.0, lw as f64);
        pine(s, x, y + rng.range(-10.0, 10.0), rng.range(hmin, hmax));
    }
}

/// Draw soft, stippled clouds in the horizontal band between heights `y0`
/// and `y1`.
///
/// A smooth fractal noise field ([`Noise::fbm`]), stretched sideways so
/// that its features are about 380 logical units wide and 110 tall, is
/// faded out towards the top and bottom of the band by a half sine wave
/// (so the clouds are thickest along the middle of the band) and compared
/// with a threshold of `1 − coverage`. Each pixel is painted `colour` with
/// a probability that rises from 0 at the threshold to 1 a little above it,
/// using the screen's dither pattern ([`Screen::stipple`]): the cores of
/// the clouds are solid and their edges a dithered speckle through which
/// the sky shows. Pixels outside the band are never touched.
///
/// The pattern is fixed to logical coordinates relative to the graphics
/// origin, so the same seed gives the same clouds in every mode.
///
/// # Arguments
///
/// * `seed` — selects the cloud pattern: same seed, same clouds.
/// * `y0`, `y1` — logical y of the bottom and top of the band. `y1` must be
///   above `y0`, otherwise nothing is drawn.
/// * `colour` — logical colour of the clouds.
/// * `coverage` — how cloudy, 0–1 (clamped). 0 is a clear sky, 0.5 a few
///   small wisps, 0.6–0.7 scattered clouds, 1 a nearly solid bank along the
///   middle of the band. (Over a band covering the whole screen, 0.6
///   paints about 14% of it, 0.8 about half and 1 about 80%.)
///
/// Draws with the current `GCOL` action, only inside the graphics window;
/// the foreground colour and graphics cursor are unchanged.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene;
///
/// let mut s = Screen::new(2);
/// scene::clouds(&mut s, 4, 600, 1000, WHITE, 0.8);
/// // Find the logical height of every cloud pixel.
/// let w = s.width() as usize;
/// let ys: Vec<f64> = (0..s.pixels().len())
///     .filter(|&i| s.pixels()[i] == WHITE)
///     .map(|i| s.from_pixel((i % w) as i32, (i / w) as i32).1)
///     .collect();
/// assert!(!ys.is_empty());
/// assert!(ys.iter().all(|&y| (600.0..=1000.0).contains(&y)));
/// ```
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

/// Settings for one row of buildings drawn by [`skyline`].
///
/// All lengths are in logical units (1280×1024 on a BBC screen) and all
/// colours are logical colour numbers. Start from `Skyline::default()`
/// and change what you need with struct update syntax:
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene::Skyline;
///
/// let far = Skyline { base: 300.0, max_height: 560.0, body: BLUE, lit: CYAN,
///                     lit_fraction: 0.2, ..Skyline::default() };
/// assert_eq!(far.min_width, 60.0);                  // the default
/// ```
///
/// | Field | Default | Meaning |
/// |---|---|---|
/// | [`base`](Skyline::base) | 0 | ground level the buildings stand on |
/// | [`min_height`](Skyline::min_height) | 120 | shortest building, above `base` |
/// | [`max_height`](Skyline::max_height) | 600 | tallest building, above `base` |
/// | [`min_width`](Skyline::min_width) | 60 | narrowest building |
/// | [`max_width`](Skyline::max_width) | 180 | widest building |
/// | [`body`](Skyline::body) | 0 | building colour |
/// | [`lit`](Skyline::lit) | 3 | lit window colour |
/// | [`unlit`](Skyline::unlit) | `None` | unlit window colour, or none |
/// | [`lit_fraction`](Skyline::lit_fraction) | 0.35 | chance that each window is lit |
/// | [`window`](Skyline::window) | `(0, 0)` = automatic | window size |
/// | [`spacing`](Skyline::spacing) | `(0, 0)` = automatic | distance between windows |
/// | [`antennas`](Skyline::antennas) | 0.25 | chance of an antenna per building |
/// | [`light`](Skyline::light) | 1 | colour of the lights on antenna tips |
#[derive(Clone, Debug, PartialEq)]
pub struct Skyline {
    /// Ground level: the logical y (relative to the graphics origin) that
    /// every building stands on (default 0). Use the same value for every
    /// layer of a city, and as the `top` of a [`sea`] or river in front.
    pub base: f64,
    /// Height of the shortest building above [`base`](Skyline::base), in
    /// logical units (default 120). Heights are uniform random between
    /// this and [`max_height`](Skyline::max_height); rooftops and antennas
    /// add to it.
    pub min_height: f64,
    /// Height of the tallest building above [`base`](Skyline::base), in
    /// logical units (default 600), not counting rooftops and antennas.
    pub max_height: f64,
    /// Width of the narrowest building, in logical units (default 60).
    /// Widths are uniform random between this and
    /// [`max_width`](Skyline::max_width).
    pub min_width: f64,
    /// Width of the widest building, in logical units (default 180). Also
    /// how far before the left edge of the screen the row may start.
    pub max_width: f64,
    /// Logical colour of the buildings, their rooftops and antennas
    /// (default 0, black in the BBC modes).
    pub body: u8,
    /// Logical colour of lit windows (default 3: yellow in MODE 2's default
    /// palette, white in the default palettes of the 2- and 4-colour modes).
    pub lit: u8,
    /// Logical colour of unlit windows, or `None` (the default) to leave
    /// them in the [`body`](Skyline::body) colour, i.e. invisible.
    pub unlit: Option<u8>,
    /// The probability, 0–1, that each window is lit (default 0.35).
    /// Lower values for farther layers and later at night.
    pub lit_fraction: f64,
    /// Window size `(width, height)` in logical units. A component of 0
    /// (or less) picks a default (the default is `(0, 0)`): width the
    /// larger of 6 units and one pixel; height the larger of 10 units and
    /// two pixels. On a BBC screen that is 6×10 units in MODE 0 and 1
    /// (3×2.5 and 1.5×2.5 pixels) and 8×10 in MODE 2 (1×2.5 pixels).
    pub window: (f64, f64),
    /// Window pitch `(dx, dy)`: the distance from one window to the next,
    /// horizontally and vertically, in logical units. A component of 0 (or
    /// less) picks a default (the default is `(0, 0)`): `dx` is twice the
    /// window width; `dy` is the window height plus the larger of 8 units
    /// and two pixels.
    pub spacing: (f64, f64),
    /// The probability, 0–1, that a building has an antenna on its roof
    /// (default 0.25). Half of the antennas get a light at the tip in the
    /// [`light`](Skyline::light) colour.
    pub antennas: f64,
    /// Logical colour of the one-pixel lights on antenna tips (default 1:
    /// red in the default 4- and 16-colour palettes, white in the 2-colour
    /// modes).
    pub light: u8,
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
            light: 1,
        }
    }
}

/// Draw a row of buildings across the screen, with randomly lit windows,
/// assorted rooftops and antennas, as described by `cfg`.
///
/// Buildings are placed from left to right, starting a random distance (up
/// to [`max_width`](Skyline::max_width)) before the left edge of the
/// screen and continuing until the right edge is passed. For each one:
///
/// 1. **Body.** A random width (`min_width` to `max_width`) and height
///    (`min_height` to `max_height`); a rectangle in `body` from `base` up.
/// 2. **Rooftop.** One of six equally likely choices: a stepped top (a
///    tier 60% of the width and 6–15% of the height, topped by a tier half
///    as wide and 80% as tall), a spire (a triangle 60% of the width wide
///    and 12–30% of the height tall), a slanted roof (rising to the right
///    by 0.3 × the width), or (three chances in six) flat.
/// 3. **Antenna.** With probability `antennas`, a vertical line 30–90
///    units tall somewhere in the middle 40% of the roof, in `body`. Half
///    of these get a one-pixel light at the tip in `light`.
/// 4. **Windows.** A regular grid with the size of `window` and the pitch
///    of `spacing`, centred between the walls. Rows start one pitch above
///    `base` and stop at least half a pitch below the top of the body.
///    Each window is `lit` with probability `lit_fraction`, otherwise
///    `unlit` (or left as `body` if that is `None`).
/// 5. **Next.** The next building starts somewhere between overlapping
///    this one by 20% of its width and leaving a gap of 15% of its width.
///
/// Later buildings are drawn over earlier ones, so neighbours overlap
/// naturally. Everything uses the current `GCOL` action; the graphics
/// foreground is restored afterwards and the graphics cursor moves.
///
/// For depth, call it several times from back to front with the same
/// `base`: the farther layers taller, darker and with fewer lit windows,
/// the nearest low, black and bright (see `examples/city.rs`).
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
/// use pixel_art::scene::{self, Skyline};
///
/// let mut s = Screen::new(2);
/// let mut rng = Rng::new(84);
/// let city = Skyline { base: 100.0, body: BLUE, lit: YELLOW, lit_fraction: 0.5,
///                      ..Skyline::default() };
/// scene::skyline(&mut s, &mut rng, &city);
/// assert_eq!(s.pixel_at(640, 50), Some(BLACK));  // below the base: untouched
/// assert!(s.pixels().contains(&BLUE));           // buildings
/// assert!(s.pixels().contains(&YELLOW));         // some windows are lit
/// assert_eq!(s.foreground(), &Paint::Colour(WHITE)); // restored
/// ```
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
                s.fg(cfg.light).point(ax, top + ah);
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
