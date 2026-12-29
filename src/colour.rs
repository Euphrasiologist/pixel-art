//! Colours, the BBC Micro's physical palette, and other retro palettes.
//!
//! The BBC Micro separates *logical* colours (the numbers you pass to `GCOL`
//! and `COLOUR`, limited by the screen mode) from *physical* colours (what
//! the video hardware actually shows). `VDU 19` maps one onto the other. This
//! crate keeps the same model: a [`Screen`](crate::Screen) stores logical
//! colour numbers per pixel and a palette that says what each one looks like.

/// A 24-bit RGB colour.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct Rgb(pub u8, pub u8, pub u8);

impl Rgb {
    /// Make a colour from its red, green and blue parts.
    pub const fn new(r: u8, g: u8, b: u8) -> Rgb {
        Rgb(r, g, b)
    }

    /// Make a colour from a `0xRRGGBB` number.
    pub const fn hex(v: u32) -> Rgb {
        Rgb((v >> 16) as u8, (v >> 8) as u8, v as u8)
    }

    /// Linear blend between two colours, `t` in `0..=1`.
    pub fn lerp(self, other: Rgb, t: f64) -> Rgb {
        let t = t.clamp(0.0, 1.0);
        let m = |a: u8, b: u8| (a as f64 + (b as f64 - a as f64) * t).round() as u8;
        Rgb(m(self.0, other.0), m(self.1, other.1), m(self.2, other.2))
    }

    /// Scale brightness by `k` (values above 1 brighten, clamped).
    pub fn scale(self, k: f64) -> Rgb {
        let m = |a: u8| (a as f64 * k).round().clamp(0.0, 255.0) as u8;
        Rgb(m(self.0), m(self.1), m(self.2))
    }

    /// Squared distance in RGB space, used for nearest-colour matching.
    pub fn dist2(self, other: Rgb) -> u32 {
        let d = |a: u8, b: u8| {
            let x = a as i32 - b as i32;
            (x * x) as u32
        };
        d(self.0, other.0) * 2 + d(self.1, other.1) * 4 + d(self.2, other.2) * 3
    }
}

/// What a logical colour actually looks like on screen.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum Physical {
    /// A steady colour.
    Solid(Rgb),
    /// A colour that alternates between two values (BBC colours 8–15).
    Flashing(Rgb, Rgb),
}

impl Physical {
    /// The colour shown in the given flash phase (`false` = first phase).
    pub fn rgb(self, phase: bool) -> Rgb {
        match self {
            Physical::Solid(c) => c,
            Physical::Flashing(a, b) => {
                if phase {
                    b
                } else {
                    a
                }
            }
        }
    }

    /// True for flashing colours.
    pub fn is_flashing(self) -> bool {
        matches!(self, Physical::Flashing(..))
    }
}

impl From<Rgb> for Physical {
    fn from(c: Rgb) -> Physical {
        Physical::Solid(c)
    }
}

/// The BBC Micro's colour numbers.
///
/// In MODE 2 (16 logical colours) the logical numbers equal the physical
/// ones by default, so these constants double as `GCOL` colours there. In
/// the 2 and 4 colour modes they are the *physical* colours used with
/// [`Screen::palette`](crate::Screen::palette) (`VDU 19`).
pub mod bbc {
    /// 0: black
    pub const BLACK: u8 = 0;
    /// 1: red
    pub const RED: u8 = 1;
    /// 2: green
    pub const GREEN: u8 = 2;
    /// 3: yellow
    pub const YELLOW: u8 = 3;
    /// 4: blue
    pub const BLUE: u8 = 4;
    /// 5: magenta
    pub const MAGENTA: u8 = 5;
    /// 6: cyan
    pub const CYAN: u8 = 6;
    /// 7: white
    pub const WHITE: u8 = 7;
    /// 8: flashing black/white
    pub const FLASH_BLACK_WHITE: u8 = 8;
    /// 9: flashing red/cyan
    pub const FLASH_RED_CYAN: u8 = 9;
    /// 10: flashing green/magenta
    pub const FLASH_GREEN_MAGENTA: u8 = 10;
    /// 11: flashing yellow/blue
    pub const FLASH_YELLOW_BLUE: u8 = 11;
    /// 12: flashing blue/yellow
    pub const FLASH_BLUE_YELLOW: u8 = 12;
    /// 13: flashing magenta/green
    pub const FLASH_MAGENTA_GREEN: u8 = 13;
    /// 14: flashing cyan/red
    pub const FLASH_CYAN_RED: u8 = 14;
    /// 15: flashing white/black
    pub const FLASH_WHITE_BLACK: u8 = 15;
}

/// RGB values of the eight steady BBC colours (full-intensity primaries,
/// as produced by the Micro's digital RGB output).
pub const BBC_RGB: [Rgb; 8] = [
    Rgb(0, 0, 0),
    Rgb(255, 0, 0),
    Rgb(0, 255, 0),
    Rgb(255, 255, 0),
    Rgb(0, 0, 255),
    Rgb(255, 0, 255),
    Rgb(0, 255, 255),
    Rgb(255, 255, 255),
];

/// The BBC's 16 physical colours: 0–7 steady, 8–15 flashing between a
/// colour and its complement.
pub fn bbc_physical(n: u8) -> Physical {
    let n = n & 15;
    if n < 8 {
        Physical::Solid(BBC_RGB[n as usize])
    } else {
        let a = (n - 8) as usize;
        Physical::Flashing(BBC_RGB[a], BBC_RGB[7 - a])
    }
}

/// All 16 BBC physical colours, in order.
pub fn bbc_physical_set() -> Vec<Physical> {
    (0..16).map(bbc_physical).collect()
}

/// Ready-made palettes for custom screen modes, from various 8-bit
/// machines and display technologies. Use them with
/// [`ModeSpec::with_palette`](crate::ModeSpec::with_palette).
pub mod palettes {
    use super::Rgb;

    /// The eight steady BBC Micro colours.
    pub const BBC: [Rgb; 8] = super::BBC_RGB;

    /// The 16-colour IBM CGA/EGA text palette.
    pub const CGA: [Rgb; 16] = [
        Rgb::hex(0x000000),
        Rgb::hex(0x0000AA),
        Rgb::hex(0x00AA00),
        Rgb::hex(0x00AAAA),
        Rgb::hex(0xAA0000),
        Rgb::hex(0xAA00AA),
        Rgb::hex(0xAA5500),
        Rgb::hex(0xAAAAAA),
        Rgb::hex(0x555555),
        Rgb::hex(0x5555FF),
        Rgb::hex(0x55FF55),
        Rgb::hex(0x55FFFF),
        Rgb::hex(0xFF5555),
        Rgb::hex(0xFF55FF),
        Rgb::hex(0xFFFF55),
        Rgb::hex(0xFFFFFF),
    ];

    /// The ZX Spectrum's 8 colours at normal then bright intensity.
    pub const ZX_SPECTRUM: [Rgb; 16] = [
        Rgb::hex(0x000000),
        Rgb::hex(0x0000D7),
        Rgb::hex(0xD70000),
        Rgb::hex(0xD700D7),
        Rgb::hex(0x00D700),
        Rgb::hex(0x00D7D7),
        Rgb::hex(0xD7D700),
        Rgb::hex(0xD7D7D7),
        Rgb::hex(0x000000),
        Rgb::hex(0x0000FF),
        Rgb::hex(0xFF0000),
        Rgb::hex(0xFF00FF),
        Rgb::hex(0x00FF00),
        Rgb::hex(0x00FFFF),
        Rgb::hex(0xFFFF00),
        Rgb::hex(0xFFFFFF),
    ];

    /// The Commodore 64's 16 colours (Pepto's measured values).
    pub const C64: [Rgb; 16] = [
        Rgb::hex(0x000000),
        Rgb::hex(0xFFFFFF),
        Rgb::hex(0x68372B),
        Rgb::hex(0x70A4B2),
        Rgb::hex(0x6F3D86),
        Rgb::hex(0x588D43),
        Rgb::hex(0x352879),
        Rgb::hex(0xB8C76F),
        Rgb::hex(0x6F4F25),
        Rgb::hex(0x433900),
        Rgb::hex(0x9A6759),
        Rgb::hex(0x444444),
        Rgb::hex(0x6C6C6C),
        Rgb::hex(0x9AD284),
        Rgb::hex(0x6C5EB5),
        Rgb::hex(0x959595),
    ];

    /// Four shades of a green monochrome LCD, darkest first.
    pub const GREEN_LCD: [Rgb; 4] = [
        Rgb::hex(0x0F380F),
        Rgb::hex(0x306230),
        Rgb::hex(0x8BAC0F),
        Rgb::hex(0x9BBC0F),
    ];

    /// Black plus three shades of amber phosphor.
    pub const AMBER: [Rgb; 4] = [
        Rgb::hex(0x000000),
        Rgb::hex(0x7A3D00),
        Rgb::hex(0xD98200),
        Rgb::hex(0xFFC34D),
    ];

    /// A night-sky palette (deep blues to warm light), handy for space art
    /// in custom modes.
    pub const NIGHT: [Rgb; 16] = [
        Rgb::hex(0x000000),
        Rgb::hex(0x0B0B2B),
        Rgb::hex(0x1B1B4B),
        Rgb::hex(0x2E2A6E),
        Rgb::hex(0x4B3A8C),
        Rgb::hex(0x7A4AA0),
        Rgb::hex(0xB0559A),
        Rgb::hex(0xE0698A),
        Rgb::hex(0xFF9070),
        Rgb::hex(0xFFC070),
        Rgb::hex(0xFFE9A0),
        Rgb::hex(0xFFFFFF),
        Rgb::hex(0x203A60),
        Rgb::hex(0x3A6EA0),
        Rgb::hex(0x70B0D0),
        Rgb::hex(0xB0E0F0),
    ];

    /// `n` evenly spaced greys from black to white.
    pub fn grayscale(n: usize) -> Vec<Rgb> {
        let n = n.max(2);
        (0..n)
            .map(|i| {
                let v = (i * 255 / (n - 1)) as u8;
                Rgb(v, v, v)
            })
            .collect()
    }

    /// `n` colours blended evenly through a list of key colours.
    pub fn ramp(keys: &[Rgb], n: usize) -> Vec<Rgb> {
        assert!(!keys.is_empty(), "ramp needs at least one key colour");
        if keys.len() == 1 || n < 2 {
            return vec![keys[0]; n.max(1)];
        }
        (0..n)
            .map(|i| {
                let t = i as f64 / (n - 1) as f64 * (keys.len() - 1) as f64;
                let k = (t.floor() as usize).min(keys.len() - 2);
                keys[k].lerp(keys[k + 1], t - k as f64)
            })
            .collect()
    }
}
