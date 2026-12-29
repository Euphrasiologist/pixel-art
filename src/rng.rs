//! Deterministic randomness and smooth noise, so a seed always gives the
//! same picture.

/// A small, fast, seedable random number generator (xoshiro256**).
///
/// The same seed always produces the same sequence on every platform, so
/// generative pictures are reproducible.
#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

fn splitmix(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

impl Rng {
    /// A generator from a seed.
    pub fn new(seed: u64) -> Rng {
        let mut st = seed;
        Rng { s: [splitmix(&mut st), splitmix(&mut st), splitmix(&mut st), splitmix(&mut st)] }
    }

    /// The next 64 random bits.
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

    /// The next 32 random bits.
    pub fn next_u32(&mut self) -> u32 {
        (self.next_u64() >> 32) as u32
    }

    /// A float in `[0, 1)`.
    pub fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// A float in `[lo, hi)`.
    pub fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.f64()
    }

    /// An integer in `lo..=hi`.
    pub fn int(&mut self, lo: i64, hi: i64) -> i64 {
        if hi <= lo {
            return lo;
        }
        let span = (hi - lo) as u64 + 1;
        lo + (self.next_u64() % span) as i64
    }

    /// BBC BASIC's `RND(n)`: an integer from 1 to `n` inclusive.
    pub fn rnd(&mut self, n: u32) -> u32 {
        if n <= 1 {
            return 1;
        }
        1 + (self.next_u64() % n as u64) as u32
    }

    /// True with probability `p`.
    pub fn chance(&mut self, p: f64) -> bool {
        self.f64() < p
    }

    /// A random element of a non-empty slice.
    pub fn pick<'a, T>(&mut self, items: &'a [T]) -> &'a T {
        assert!(!items.is_empty(), "cannot pick from an empty slice");
        &items[(self.next_u64() % items.len() as u64) as usize]
    }

    /// A normally distributed value (mean 0, standard deviation 1).
    pub fn gauss(&mut self) -> f64 {
        let u1 = self.f64().max(1e-300);
        let u2 = self.f64();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }

    /// Shuffle a slice in place.
    pub fn shuffle<T>(&mut self, items: &mut [T]) {
        for i in (1..items.len()).rev() {
            let j = (self.next_u64() % (i as u64 + 1)) as usize;
            items.swap(i, j);
        }
    }
}

/// Seeded 2D gradient (Perlin-style) noise.
///
/// [`get`](Noise::get) returns smooth values in roughly `[0, 1]`;
/// [`fbm`](Noise::fbm) layers several octaves for clouds, nebulae and
/// terrain.
#[derive(Clone, Debug)]
pub struct Noise {
    perm: Vec<u8>,
}

impl Noise {
    /// Noise from a seed.
    pub fn new(seed: u64) -> Noise {
        let mut rng = Rng::new(seed ^ 0x5EE_D0F7_015E);
        let mut p: Vec<u8> = (0..=255).collect();
        rng.shuffle(&mut p);
        let mut perm = p.clone();
        perm.extend_from_slice(&p);
        Noise { perm }
    }

    fn grad(&self, ix: i64, iy: i64, x: f64, y: f64) -> f64 {
        let h = self.perm[(self.perm[(ix & 255) as usize] as i64 + (iy & 255)) as usize];
        let a = h as f64 * (std::f64::consts::TAU / 256.0);
        a.cos() * x + a.sin() * y
    }

    /// Smooth noise at `(x, y)`, roughly in `[0, 1]`, varying on a scale of
    /// about 1 unit.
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

    /// Fractal Brownian motion: `octaves` layers, each twice the frequency
    /// and half the amplitude of the last. Roughly in `[0, 1]`.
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

/// 1D midpoint displacement: `2^levels + 1` heights in `[0, 1]`-ish,
/// starting flat at 0.5. `roughness` near 0.5 gives rolling hills, near
/// 0.8 jagged peaks.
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
