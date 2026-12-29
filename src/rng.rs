//! Deterministic randomness and smooth noise, so a seed always gives the
//! same picture.
//!
//! * [`Rng`]: a small, fast, seeded pseudo-random number generator
//!   (xoshiro256**, seeded through splitmix64).
//! * [`Noise`]: seeded 2D gradient noise (Perlin-style), plus fractal
//!   ([`fbm`](Noise::fbm)) and ridged ([`ridged`](Noise::ridged)) layering,
//!   for clouds, nebulae and terrain.
//! * [`midpoint_displacement`]: a 1D fractal height profile for mountain
//!   ranges and skylines.
//!
//! # Determinism
//!
//! Nothing here reads the clock or the operating system: the same seed gives
//! the same results on every run. The integer outputs and the floats built
//! from them ([`Rng::f64`], [`Rng::range`], [`Rng::chance`]) use only integer
//! arithmetic and basic IEEE-754 operations, so they are bit-for-bit the same
//! on every platform. [`Rng::gauss`] and [`Noise`] also use `ln`, `sin` and
//! `cos` from the platform's maths library, which may in rare cases differ in
//! the last bit between platforms.
//!
//! Every call takes values from the generator's stream, so adding or
//! removing a call changes everything drawn after it. Give independent parts
//! of a picture their own [`Rng`] (with different seeds) so that changing one
//! does not reshuffle the others.
//!
//! # Output ranges
//!
//! | Call | Result |
//! |---|---|
//! | [`Rng::next_u64`], [`Rng::next_u32`] | any value of the type |
//! | [`Rng::f64`] | `[0, 1)`, a multiple of 2⁻⁵³ |
//! | [`Rng::range`]`(lo, hi)` | `[lo, hi)` |
//! | [`Rng::int`]`(lo, hi)` | `lo..=hi` (both ends included) |
//! | [`Rng::rnd`]`(n)` | `1..=n`, like BBC BASIC's `RND(n)` |
//! | [`Rng::chance`]`(p)` | `true` with probability `p` |
//! | [`Rng::gauss`] | normal distribution, mean 0, standard deviation 1 |
//! | [`Noise::get`], [`Noise::fbm`], [`Noise::ridged`] | `[0, 1]` |
//! | [`midpoint_displacement`] | around `[0, 1]`, not clamped |
//!
//! # Example
//!
//! ```
//! use pixel_art::prelude::*;
//!
//! let mut rng = Rng::new(1981);
//! let mut s = Screen::new(2);
//! for _ in 0..200 {
//!     let (x, y) = (rng.range(0.0, 1280.0), rng.range(0.0, 1024.0));
//!     let c = *rng.pick(&[WHITE, CYAN, YELLOW]);
//!     s.gcol(0, c).point(x, y);  // a starfield, the same every run
//! }
//!
//! let noise = Noise::new(7);
//! let v = noise.fbm(3.2, 1.7, 5);
//! assert!((0.0..=1.0).contains(&v));
//! ```

/// A small, fast, seedable pseudo-random number generator (xoshiro256**).
///
/// The 256-bit state is filled from the seed by four rounds of splitmix64,
/// so every `u64` seed, including 0, gives a good, distinct stream. The
/// generator then runs Blackman and Vigna's xoshiro256**: period
/// 2²⁵⁶ − 1, excellent statistical quality for graphics and simulations, but
/// *not* cryptographically secure.
///
/// The same seed always produces the same sequence on every platform, so
/// generative pictures are reproducible (see the
/// [module docs](crate::rng#determinism) for the fine print). `Clone` copies
/// the current state: the clone then produces the same values as the
/// original.
///
/// # BBC BASIC
///
/// `Rng::new(seed)` plays the part of `RND(-seed)` (reseeding), and
/// [`rnd`](Rng::rnd) and [`f64`](Rng::f64) the parts of `RND(n)` and
/// `RND(1)`. The numbers themselves differ from a real BBC Micro's.
///
/// # Examples
///
/// ```
/// use pixel_art::Rng;
///
/// let mut a = Rng::new(42);
/// let mut b = Rng::new(42);
/// assert_eq!(a.next_u64(), b.next_u64()); // same seed, same sequence
///
/// // The sequence is fixed: this is the first value for seed 42 everywhere.
/// assert_eq!(Rng::new(42).next_u64(), 1546998764402558742);
/// ```
#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

/// One step of splitmix64: advances `state` by the golden-ratio constant and
/// returns a well-mixed 64-bit value. Used to seed [`Rng`].
fn splitmix(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

impl Rng {
    /// Creates a generator from a seed.
    ///
    /// The four state words are four successive splitmix64 outputs starting
    /// from `seed`. Any seed is fine, including 0; nearby seeds give
    /// unrelated sequences.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Rng;
    ///
    /// let mut rng = Rng::new(2024);
    /// let roll = rng.rnd(6);
    /// assert!((1..=6).contains(&roll));
    /// ```
    pub fn new(seed: u64) -> Rng {
        let mut st = seed;
        Rng { s: [splitmix(&mut st), splitmix(&mut st), splitmix(&mut st), splitmix(&mut st)] }
    }

    /// The next 64 random bits: one step of xoshiro256**.
    ///
    /// The result is `rotl(s[1] × 5, 7) × 9` (wrapping arithmetic) from the
    /// current state, after which the state is advanced. Every other method
    /// is built on this one.
    pub fn next_u64(&mut self) -> u64 {
        let result = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    /// The next 32 random bits: the upper half of
    /// [`next_u64`](Rng::next_u64) (the better-mixed half).
    pub fn next_u32(&mut self) -> u32 {
        (self.next_u64() >> 32) as u32
    }

    /// A uniformly distributed float in `[0, 1)`: 0 is possible, 1 is not.
    ///
    /// Uses the top 53 bits of [`next_u64`](Rng::next_u64), so the result is
    /// a multiple of 2⁻⁵³ and every such value is equally likely.
    ///
    /// # BBC BASIC
    ///
    /// `RND(1)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Rng;
    ///
    /// let mut rng = Rng::new(1);
    /// for _ in 0..1000 {
    ///     let x = rng.f64();
    ///     assert!((0.0..1.0).contains(&x));
    /// }
    /// ```
    pub fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// A uniformly distributed float in `[lo, hi)`.
    ///
    /// Computed as `lo + (hi − lo) × f64()`, so `lo` is possible and `hi` is
    /// not (apart from floating-point rounding when the range is huge). If
    /// `hi < lo` the result lies in `(hi, lo]` instead; if they are equal it
    /// is always `lo`. Consumes one value either way.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Rng;
    ///
    /// let mut rng = Rng::new(3);
    /// let x = rng.range(-1.0, 1.0);
    /// assert!((-1.0..1.0).contains(&x));
    /// ```
    pub fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.f64()
    }

    /// A uniformly distributed integer in `lo..=hi`, both ends included.
    ///
    /// If `hi <= lo` the result is always `lo`, and no value is taken from
    /// the stream. The value is reduced with a modulo, which favours small
    /// results by a negligible amount unless the range spans a sizeable
    /// fraction of 2⁶⁴.
    ///
    /// # Panics
    ///
    /// If `hi − lo` does not fit in an `i64` (in debug builds), or if the
    /// range covers all 2⁶⁴ values of `i64`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Rng;
    ///
    /// let mut rng = Rng::new(5);
    /// let n = rng.int(-3, 3);
    /// assert!((-3..=3).contains(&n));
    /// assert_eq!(rng.int(10, 10), 10);
    /// ```
    pub fn int(&mut self, lo: i64, hi: i64) -> i64 {
        if hi <= lo {
            return lo;
        }
        let span = (hi - lo) as u64 + 1;
        lo + (self.next_u64() % span) as i64
    }

    /// BBC BASIC's `RND(n)`: a uniformly distributed integer from 1 to `n`
    /// inclusive.
    ///
    /// For `n` of 2 or more this matches `RND(n)`'s range (though not a real
    /// BBC's actual numbers). For `n` of 0 or 1 it returns 1 without taking a
    /// value from the stream: BBC BASIC's special cases do not carry over
    /// (`RND(1)` there is a float in `[0, 1)`, which is [`f64`](Rng::f64)
    /// here, and `RND(0)` repeats the last one; negative arguments reseed,
    /// which is [`Rng::new`]).
    ///
    /// # BBC BASIC
    ///
    /// `RND(n)` for `n > 1`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Rng;
    ///
    /// let mut rng = Rng::new(7);
    /// let die = rng.rnd(6); // like RND(6)
    /// assert!((1..=6).contains(&die));
    /// assert_eq!(rng.rnd(1), 1);
    /// ```
    pub fn rnd(&mut self, n: u32) -> u32 {
        if n <= 1 {
            return 1;
        }
        1 + (self.next_u64() % n as u64) as u32
    }

    /// Returns `true` with probability `p`.
    ///
    /// True when [`f64`](Rng::f64) is below `p`: so `p <= 0` is never true
    /// and `p >= 1` always is. Always consumes one value.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Rng;
    ///
    /// let mut rng = Rng::new(9);
    /// assert!(!rng.chance(0.0));
    /// assert!(rng.chance(1.0));
    /// let heads = (0..1000).filter(|_| rng.chance(0.5)).count();
    /// assert!((400..600).contains(&heads));
    /// ```
    pub fn chance(&mut self, p: f64) -> bool {
        self.f64() < p
    }

    /// A random element of a non-empty slice, each equally likely.
    ///
    /// # Panics
    ///
    /// If `items` is empty.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::prelude::*;
    ///
    /// let mut rng = Rng::new(11);
    /// let c = *rng.pick(&[RED, GREEN, BLUE]);
    /// assert!([RED, GREEN, BLUE].contains(&c));
    /// ```
    pub fn pick<'a, T>(&mut self, items: &'a [T]) -> &'a T {
        assert!(!items.is_empty(), "cannot pick from an empty slice");
        &items[(self.next_u64() % items.len() as u64) as usize]
    }

    /// A normally distributed value with mean 0 and standard deviation 1.
    ///
    /// Uses the Box–Muller transform on two [`f64`](Rng::f64) values (so it
    /// consumes two per call; the second normal value the transform could
    /// give is discarded). About 68% of results lie within ±1 and 99.7%
    /// within ±3. Scale it as `mean + spread * rng.gauss()`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Rng;
    ///
    /// let mut rng = Rng::new(13);
    /// let n = 10_000;
    /// let mean = (0..n).map(|_| rng.gauss()).sum::<f64>() / n as f64;
    /// assert!(mean.abs() < 0.05);
    /// ```
    pub fn gauss(&mut self) -> f64 {
        let u1 = self.f64().max(1e-300);
        let u2 = self.f64();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }

    /// Shuffles a slice in place, every order (nearly) equally likely.
    ///
    /// A Fisher–Yates shuffle, taking `items.len() − 1` values from the
    /// stream.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Rng;
    ///
    /// let mut v = [1, 2, 3, 4, 5];
    /// Rng::new(17).shuffle(&mut v);
    /// let mut sorted = v;
    /// sorted.sort();
    /// assert_eq!(sorted, [1, 2, 3, 4, 5]); // same elements, new order
    /// ```
    pub fn shuffle<T>(&mut self, items: &mut [T]) {
        for i in (1..items.len()).rev() {
            let j = (self.next_u64() % (i as u64 + 1)) as usize;
            items.swap(i, j);
        }
    }
}

/// Seeded 2D gradient (Perlin-style) noise: a smooth, random-looking field
/// of values in `[0, 1]`.
///
/// Every integer grid point `(i, j)` is given a pseudo-random unit gradient
/// direction (one of 256 angles, chosen through a 256-entry permutation
/// shuffled from the seed). [`get`](Noise::get) blends the four surrounding
/// gradients with Perlin's quintic fade curve `6t⁵ − 15t⁴ + 10t³`, giving a
/// smooth field with features about one unit across. The pattern repeats
/// every 256 units in both x and y.
///
/// [`fbm`](Noise::fbm) layers several octaves for clouds, nebulae and
/// terrain; [`ridged`](Noise::ridged) folds them into sharp creases for
/// mountains and filaments. Scale your coordinates to choose the feature
/// size: `noise.get(x / 200.0, y / 200.0)` gives blobs about 200 logical
/// units across.
///
/// # Examples
///
/// ```
/// use pixel_art::prelude::*;
///
/// let noise = Noise::new(3);
/// let mut s = Screen::new(2);
/// // Clouds: noise in [0, 1] used directly as a ramp position.
/// s.shade(&[BLUE, CYAN, WHITE], |x, y| noise.fbm(x / 300.0, y / 300.0, 4));
/// assert_eq!(noise.get(5.0, 9.0), 0.5); // always 0.5 on grid points
/// ```
#[derive(Clone, Debug)]
pub struct Noise {
    perm: Vec<u8>,
}

impl Noise {
    /// Creates noise from a seed; the same seed always gives the same field.
    ///
    /// The seed is mixed with a constant before shuffling, so `Noise::new(s)`
    /// is unrelated to the stream of `Rng::new(s)`.
    pub fn new(seed: u64) -> Noise {
        let mut rng = Rng::new(seed ^ 0x5EE_D0F7_015E);
        let mut p: Vec<u8> = (0..=255).collect();
        rng.shuffle(&mut p);
        let mut perm = p.clone();
        perm.extend_from_slice(&p);
        Noise { perm }
    }

    /// Dot product of the gradient at grid point `(ix, iy)` with the offset
    /// `(x, y)` from that point.
    fn grad(&self, ix: i64, iy: i64, x: f64, y: f64) -> f64 {
        let h = self.perm[(self.perm[(ix & 255) as usize] as i64 + (iy & 255)) as usize];
        let a = h as f64 * (std::f64::consts::TAU / 256.0);
        a.cos() * x + a.sin() * y
    }

    /// Smooth noise at `(x, y)`: a value in `[0, 1]` that varies on a scale
    /// of about 1 unit.
    ///
    /// The raw gradient-noise value (between −½√2 and ½√2) is scaled by
    /// `1/√2` and shifted by ½, then clamped to `[0, 1]` for safety. The
    /// result is exactly 0.5 at every integer grid point, and most values lie
    /// between about 0.2 and 0.8. It is continuous with continuous slope, and
    /// repeats every 256 units in x and y.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Noise;
    ///
    /// let n = Noise::new(1);
    /// let v = n.get(1.3, 2.7);
    /// assert!((0.0..=1.0).contains(&v));
    /// assert!((n.get(1.31, 2.7) - v).abs() < 0.05); // nearby points are similar
    /// ```
    pub fn get(&self, x: f64, y: f64) -> f64 {
        let (x0, y0) = (x.floor(), y.floor());
        let (fx, fy) = (x - x0, y - y0);
        let (ix, iy) = (x0 as i64, y0 as i64);
        let fade = |t: f64| t * t * t * (t * (t * 6.0 - 15.0) + 10.0);
        let (u, v) = (fade(fx), fade(fy));
        let n00 = self.grad(ix, iy, fx, fy);
        let n10 = self.grad(ix + 1, iy, fx - 1.0, fy);
        let n01 = self.grad(ix, iy + 1, fx, fy - 1.0);
        let n11 = self.grad(ix + 1, iy + 1, fx - 1.0, fy - 1.0);
        let a = n00 + u * (n10 - n00);
        let b = n01 + u * (n11 - n01);
        ((a + v * (b - a)) * std::f64::consts::FRAC_1_SQRT_2 + 0.5).clamp(0.0, 1.0)
    }

    /// Fractal Brownian motion: `octaves` layers of [`get`](Noise::get), each
    /// at twice the frequency and half the weight of the last. In `[0, 1]`.
    ///
    /// Layer `i` (from 0) samples `get(2ⁱ·x + 17.13·i, 2ⁱ·y − 17.13·i)` with
    /// weight `0.5ⁱ` (the offsets stop the layers' grid points lining up), and
    /// the result is the weighted *average*, so it stays within `[0, 1]`. The
    /// first layer sets the large shapes, about one unit across, and each
    /// extra layer adds finer detail; more layers also pull values towards
    /// 0.5. `octaves` of 0 is treated as 1, which is just `get(x, y)`. Cost
    /// grows linearly with `octaves`; 4 to 6 is typical.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Noise;
    ///
    /// let n = Noise::new(7);
    /// assert_eq!(n.fbm(2.5, 3.5, 1), n.get(2.5, 3.5));
    /// let v = n.fbm(2.5, 3.5, 5);
    /// assert!((0.0..=1.0).contains(&v));
    /// ```
    pub fn fbm(&self, x: f64, y: f64, octaves: u32) -> f64 {
        let (mut sum, mut amp, mut freq, mut norm) = (0.0, 1.0, 1.0, 0.0);
        for i in 0..octaves.max(1) {
            // Offset each octave so they don't line up at the origin.
            let o = i as f64 * 17.13;
            sum += amp * self.get(x * freq + o, y * freq - o);
            norm += amp;
            amp *= 0.5;
            freq *= 2.0;
        }
        sum / norm
    }

    /// Ridged noise: sharp creases, good for mountains and lightning-like
    /// nebula filaments. In `[0, 1]`.
    ///
    /// Like [`fbm`](Noise::fbm) (`octaves` layers, each twice the frequency
    /// and half the weight, averaged), but each layer contributes
    /// `(1 − |2·get − 1|)²`, sampled at `(2ⁱ·x + 31.7·i, 2ⁱ·y + 31.7·i)`. That
    /// is 1 along the lines where the noise crosses 0.5, making sharp ridges,
    /// and falls towards 0 at its highs and lows. `octaves` of 0 is treated
    /// as 1.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Noise;
    ///
    /// let n = Noise::new(7);
    /// assert_eq!(n.ridged(4.0, 9.0, 1), 1.0); // grid points sit on a ridge (get = 0.5)
    /// assert!((0.0..=1.0).contains(&n.ridged(4.3, 9.6, 5)));
    /// ```
    pub fn ridged(&self, x: f64, y: f64, octaves: u32) -> f64 {
        let (mut sum, mut amp, mut freq, mut norm) = (0.0, 1.0, 1.0, 0.0);
        for i in 0..octaves.max(1) {
            let o = i as f64 * 31.7;
            let n = 1.0 - (self.get(x * freq + o, y * freq + o) * 2.0 - 1.0).abs();
            sum += amp * n * n;
            norm += amp;
            amp *= 0.5;
            freq *= 2.0;
        }
        sum / norm
    }
}

/// 1D midpoint displacement: a fractal height profile of `2^levels + 1`
/// values around `[0, 1]`, for mountain ranges and skylines.
///
/// The two end heights are drawn uniformly from `[0.3, 0.7)`. Then, level by
/// level, every midpoint between two known heights is set to their average
/// plus a uniform random offset in `[−amp, amp)`, where `amp` starts at 0.5
/// and is multiplied by `roughness` after each level. Value `i` is the
/// height at position `i / 2^levels` of the way across.
///
/// The heights are *not* clamped and can stray outside `[0, 1]` (the first
/// midpoint alone can come close to 1.2), so scale and clamp them as needed. Random
/// values are taken from `rng` in a fixed order (the two ends, then each
/// level from left to right), so the same seed gives the same profile.
///
/// # Arguments
///
/// * `rng`: the random source; `2^levels + 1` values are taken from it.
/// * `levels`: number of subdivision levels, capped at 16 (65 537 values).
///   0 gives just the two end points.
/// * `roughness`: how much the offsets shrink from one level to the next.
///   Near 0.5 gives rolling hills, near 0.8 jagged peaks; 1 or more makes
///   the fine detail as strong as the coarse shape (or stronger), giving
///   noise.
///
/// # Examples
///
/// ```
/// use pixel_art::Rng;
/// use pixel_art::rng::midpoint_displacement;
///
/// let h = midpoint_displacement(&mut Rng::new(5), 8, 0.6);
/// assert_eq!(h.len(), 257); // 2⁸ + 1
/// assert!((0.3..0.7).contains(&h[0]));
/// assert_eq!(h, midpoint_displacement(&mut Rng::new(5), 8, 0.6)); // reproducible
/// ```
pub fn midpoint_displacement(rng: &mut Rng, levels: u32, roughness: f64) -> Vec<f64> {
    let n = (1usize << levels.min(16)) + 1;
    let mut h = vec![0.5; n];
    h[0] = rng.range(0.3, 0.7);
    h[n - 1] = rng.range(0.3, 0.7);
    let mut step = n - 1;
    let mut amp = 0.5;
    while step > 1 {
        let half = step / 2;
        let mut i = half;
        while i < n {
            h[i] = (h[i - half] + h[i + half]) / 2.0 + rng.range(-amp, amp);
            i += step;
        }
        amp *= roughness;
        step = half;
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rng_is_deterministic() {
        let mut a = Rng::new(42);
        let mut b = Rng::new(42);
        for _ in 0..100 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
        let r = Rng::new(1).rnd(6);
        assert!((1..=6).contains(&r));
    }

    #[test]
    fn noise_in_range() {
        let n = Noise::new(7);
        for i in 0..1000 {
            let v = n.fbm(i as f64 * 0.37, i as f64 * 0.11, 5);
            assert!((0.0..=1.0).contains(&v));
        }
    }
}
