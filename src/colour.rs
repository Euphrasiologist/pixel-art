//! Colours, the BBC Micro's physical palette, and other retro palettes.
//!
//! The BBC Micro separates *logical* colours (the numbers you pass to `GCOL`
//! and `COLOUR`, limited by the screen mode) from *physical* colours (what
//! the video hardware actually shows). `VDU 19` maps one onto the other. This
//! crate keeps the same model: a [`Screen`](crate::Screen) stores logical
//! colour numbers per pixel and a palette that says what each one looks like.
//!
//! * A **logical colour** is a `u8` from 0 to the mode's colour count − 1 (2, 4
//!   or 16 colours in the BBC modes). Larger numbers are wrapped to that range.
//! * A **physical colour** is a [`Physical`]: a steady [`Rgb`] or a pair of
//!   colours that flash. In the BBC modes the choice is the 16 BBC colours below;
//!   [`Screen::palette_rgb`](crate::Screen::palette_rgb) can use any RGB value.
//! * The **palette** maps every logical colour to a physical one. Change it with
//!   [`Screen::palette`](crate::Screen::palette) (`VDU 19`), and every pixel of
//!   that logical colour changes appearance at once, without redrawing.
//!
//! # The BBC's 16 physical colours
//!
//! Colours 0–7 are steady. Their number is a 3-bit RGB value: bit 0 (1) is red,
//! bit 1 (2) green and bit 2 (4) blue, each either fully off or fully on. Colours
//! 8–15 flash between colour `n − 8` and its complement `7 − (n − 8)` (the colour
//! with every bit flipped). The constants are in [`bbc`].
//!
//! | No. | Constant              | Colour                 | RGB (first phase / second phase) |
//! |-----|-----------------------|------------------------|----------------------------------|
//! | 0   | `BLACK`               | black                  | `#000000`                        |
//! | 1   | `RED`                 | red                    | `#FF0000`                        |
//! | 2   | `GREEN`               | green                  | `#00FF00`                        |
//! | 3   | `YELLOW`              | yellow (red + green)   | `#FFFF00`                        |
//! | 4   | `BLUE`                | blue                   | `#0000FF`                        |
//! | 5   | `MAGENTA`             | magenta (red + blue)   | `#FF00FF`                        |
//! | 6   | `CYAN`                | cyan (green + blue)    | `#00FFFF`                        |
//! | 7   | `WHITE`               | white                  | `#FFFFFF`                        |
//! | 8   | `FLASH_BLACK_WHITE`   | flashing black/white   | `#000000` / `#FFFFFF`            |
//! | 9   | `FLASH_RED_CYAN`      | flashing red/cyan      | `#FF0000` / `#00FFFF`            |
//! | 10  | `FLASH_GREEN_MAGENTA` | flashing green/magenta | `#00FF00` / `#FF00FF`            |
//! | 11  | `FLASH_YELLOW_BLUE`   | flashing yellow/blue   | `#FFFF00` / `#0000FF`            |
//! | 12  | `FLASH_BLUE_YELLOW`   | flashing blue/yellow   | `#0000FF` / `#FFFF00`            |
//! | 13  | `FLASH_MAGENTA_GREEN` | flashing magenta/green | `#FF00FF` / `#00FF00`            |
//! | 14  | `FLASH_CYAN_RED`      | flashing cyan/red      | `#00FFFF` / `#FF0000`            |
//! | 15  | `FLASH_WHITE_BLACK`   | flashing white/black   | `#FFFFFF` / `#000000`            |
//!
//! A still image shows the first phase unless asked otherwise (see
//! [`Export::phase`](crate::Export::phase));
//! [`Screen::save_flashing_gif`](crate::Screen::save_flashing_gif) animates both.
//!
//! # Other palettes
//!
//! [`palettes`] has ready-made RGB palettes from other machines and displays for
//! custom screen modes ([`ModeSpec::with_palette`](crate::ModeSpec::with_palette)),
//! plus [`palettes::grayscale`] and [`palettes::ramp`] to build your own.
//!
//! # Examples
//!
//! ```
//! use pixel_art::prelude::*;
//! use pixel_art::colour::bbc_physical;
//!
//! assert_eq!(bbc_physical(YELLOW).rgb(false), Rgb(255, 255, 0));
//! assert_eq!(bbc_physical(FLASH_RED_CYAN).rgb(true), Rgb(0, 255, 255));
//!
//! let mut s = Screen::new(1);            // MODE 1: logical 1 starts as red
//! s.palette(1, BLUE);                    // VDU 19,1,4,0,0,0
//! assert_eq!(s.physical_colour(1).rgb(false), Rgb::hex(0x0000FF));
//! ```

/// A 24-bit RGB colour: `Rgb(red, green, blue)`, each channel 0–255.
///
/// The three public tuple fields are `.0` red, `.1` green and `.2` blue. They
/// are the plain 8-bit values written to PNG and GIF files; the crate does no
/// gamma correction, so blends and distances work directly on these numbers.
///
/// # Examples
///
/// ```
/// use pixel_art::Rgb;
///
/// let orange = Rgb::hex(0xFF8800);
/// assert_eq!(orange, Rgb(255, 136, 0));
/// assert_eq!(orange, Rgb::new(255, 136, 0));
/// assert_eq!(orange.1, 136); // green
/// ```
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct Rgb(pub u8, pub u8, pub u8);

impl Rgb {
    /// Make a colour from its red, green and blue parts (each 0–255).
    ///
    /// Same as writing `Rgb(r, g, b)`; usable in `const` contexts.
    pub const fn new(r: u8, g: u8, b: u8) -> Rgb {
        Rgb(r, g, b)
    }

    /// Make a colour from a `0xRRGGBB` number, as in CSS `#RRGGBB`.
    ///
    /// Bits 16–23 are red, 8–15 green and 0–7 blue; anything above bit 23 is
    /// ignored. Usable in `const` contexts.
    ///
    /// ```
    /// use pixel_art::Rgb;
    /// assert_eq!(Rgb::hex(0x3A6EA0), Rgb(0x3A, 0x6E, 0xA0));
    /// ```
    pub const fn hex(v: u32) -> Rgb {
        Rgb((v >> 16) as u8, (v >> 8) as u8, v as u8)
    }

    /// Linear blend between two colours, `t` in `0..=1`.
    ///
    /// Each channel is `round(a + (b − a) × t)`, where `a` is `self`'s channel and
    /// `b` is `other`'s. `t = 0` gives `self`, `t = 1` gives `other`, and `t` is
    /// clamped to `0..=1` first. The blend is in plain sRGB values (no gamma).
    ///
    /// ```
    /// use pixel_art::Rgb;
    /// let black = Rgb(0, 0, 0);
    /// let white = Rgb(255, 255, 255);
    /// assert_eq!(black.lerp(white, 0.5), Rgb(128, 128, 128)); // 127.5 rounds up
    /// assert_eq!(black.lerp(white, 2.0), white);              // clamped
    /// ```
    pub fn lerp(self, other: Rgb, t: f64) -> Rgb {
        let t = t.clamp(0.0, 1.0);
        let m = |a: u8, b: u8| (a as f64 + (b as f64 - a as f64) * t).round() as u8;
        Rgb(m(self.0, other.0), m(self.1, other.1), m(self.2, other.2))
    }

    /// Scale brightness by `k` (values above 1 brighten, clamped).
    ///
    /// Each channel becomes `round(channel × k)`, clamped to 0–255. `k = 0` gives
    /// black, `k = 1` leaves the colour unchanged, and negative `k` gives black.
    /// Brightening saturates channel by channel, so hues shift towards white or
    /// the primaries once a channel reaches 255.
    ///
    /// ```
    /// use pixel_art::Rgb;
    /// assert_eq!(Rgb(200, 100, 0).scale(0.5), Rgb(100, 50, 0));
    /// assert_eq!(Rgb(200, 100, 0).scale(2.0), Rgb(255, 200, 0));
    /// ```
    pub fn scale(self, k: f64) -> Rgb {
        let m = |a: u8| (a as f64 * k).round().clamp(0.0, 255.0) as u8;
        Rgb(m(self.0), m(self.1), m(self.2))
    }

    /// Squared distance in RGB space, used for nearest-colour matching.
    ///
    /// The channel differences are weighted to roughly follow how sensitive the
    /// eye is to each primary (green most, then blue, then red):
    ///
    /// `2 × Δr² + 4 × Δg² + 3 × Δb²`
    ///
    /// It is a cheap approximation of perceived difference, good enough for
    /// picking the closest palette entry, and is what
    /// [`Screen::paint_rgb`](crate::Screen::paint_rgb) and
    /// [`Screen::draw_image`](crate::Screen::draw_image) use. The result is 0 for
    /// equal colours and at most 9 × 255² = 585 225. It is symmetric, but as a
    /// squared distance it does not obey the triangle inequality.
    ///
    /// ```
    /// use pixel_art::Rgb;
    /// let black = Rgb(0, 0, 0);
    /// assert_eq!(black.dist2(Rgb(10, 0, 0)), 200); // 2 × 10²
    /// assert_eq!(black.dist2(Rgb(0, 10, 0)), 400); // 4 × 10²
    /// assert_eq!(black.dist2(Rgb(0, 0, 10)), 300); // 3 × 10²
    /// ```
    pub fn dist2(self, other: Rgb) -> u32 {
        let d = |a: u8, b: u8| {
            let x = a as i32 - b as i32;
            (x * x) as u32
        };
        d(self.0, other.0) * 2 + d(self.1, other.1) * 4 + d(self.2, other.2) * 3
    }
}

/// What a logical colour actually looks like on screen: a steady RGB colour or
/// one that flashes between two.
///
/// Each entry of a screen's palette is a `Physical` (see
/// [`Screen::palette_entries`](crate::Screen::palette_entries)), as is each colour
/// in [`ModeSpec::physical`](crate::ModeSpec::physical). The BBC's own 16 are
/// produced by [`bbc_physical`].
///
/// # Examples
///
/// ```
/// use pixel_art::{Physical, Rgb};
///
/// let f = Physical::Flashing(Rgb(255, 0, 0), Rgb(0, 255, 255));
/// assert_eq!(f.rgb(false), Rgb(255, 0, 0)); // first phase
/// assert_eq!(f.rgb(true), Rgb(0, 255, 255)); // second phase
/// assert!(f.is_flashing());
/// assert_eq!(Physical::from(Rgb(1, 2, 3)), Physical::Solid(Rgb(1, 2, 3)));
/// ```
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum Physical {
    /// A steady colour.
    Solid(Rgb),
    /// A colour that alternates between two values (BBC colours 8–15).
    ///
    /// The first `Rgb` is shown in flash phase `false`, the second in phase
    /// `true`. Still images show one phase (chosen by
    /// [`Export::phase`](crate::Export::phase), first by default);
    /// [`Screen::save_flashing_gif`](crate::Screen::save_flashing_gif) alternates
    /// them every half second, as the BBC does by default. Flashing colours are
    /// never chosen when a full-colour image is reduced to the palette.
    Flashing(Rgb, Rgb),
}

impl Physical {
    /// The colour shown in the given flash phase (`false` = first phase).
    ///
    /// A [`Solid`](Physical::Solid) colour is the same in both phases; a
    /// [`Flashing`](Physical::Flashing) one gives its first colour for `false` and
    /// its second for `true`.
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

    /// True for [`Flashing`](Physical::Flashing) colours, false for
    /// [`Solid`](Physical::Solid) ones.
    pub fn is_flashing(self) -> bool {
        matches!(self, Physical::Flashing(..))
    }
}

/// A steady colour: `Physical::from(rgb)` is `Physical::Solid(rgb)`.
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
///
/// | No. | Name    | No. | Name                  |
/// |-----|---------|-----|-----------------------|
/// | 0   | `BLACK`   | 8   | `FLASH_BLACK_WHITE`   |
/// | 1   | `RED`     | 9   | `FLASH_RED_CYAN`      |
/// | 2   | `GREEN`   | 10  | `FLASH_GREEN_MAGENTA` |
/// | 3   | `YELLOW`  | 11  | `FLASH_YELLOW_BLUE`   |
/// | 4   | `BLUE`    | 12  | `FLASH_BLUE_YELLOW`   |
/// | 5   | `MAGENTA` | 13  | `FLASH_MAGENTA_GREEN` |
/// | 6   | `CYAN`    | 14  | `FLASH_CYAN_RED`      |
/// | 7   | `WHITE`   | 15  | `FLASH_WHITE_BLACK`   |
///
/// For 0–7 the number is a 3-bit RGB value (1 = red, 2 = green, 4 = blue); 8–15
/// flash between colour `n − 8` and its complement. See the
/// [module documentation](crate::colour) for the RGB values.
///
/// **Beware in the 2- and 4-colour modes.** Used as a *drawing* colour there, a
/// constant is just a logical colour number, wrapped to the mode's range. With
/// the default palettes, in MODE 1 or 5 `RED` (1) draws red, `GREEN` (2) draws
/// *yellow* and `YELLOW` (3) draws *white*; in MODE 0 or 4 every odd constant
/// draws white and every even one black. Use them with `palette` to choose what
/// your logical colours look like:
///
/// ```
/// use pixel_art::prelude::*;
///
/// let mut s = Screen::new(1);       // logical colours 0–3
/// s.palette(2, GREEN);              // VDU 19,2,2,0,0,0: logical 2 shows green
/// s.gcol(0, 2).point(640, 512);     // draw in logical colour 2
/// assert_eq!(s.physical_colour(2).rgb(false), Rgb(0, 255, 0));
/// ```
pub mod bbc {
    /// 0: black. Physical `#000000`; logical colour 0 in every mode, the default
    /// background.
    pub const BLACK: u8 = 0;
    /// 1: red. Physical `#FF0000`. Logical 1 is red by default in 4- and 16-colour
    /// modes (white in 2-colour modes).
    pub const RED: u8 = 1;
    /// 2: green. Physical `#00FF00`. Only green as a drawing colour in MODE 2; in
    /// MODE 1/5, logical 2 is yellow by default.
    pub const GREEN: u8 = 2;
    /// 3: yellow (red + green). Physical `#FFFF00`. In MODE 1/5, logical 3 is
    /// white by default; logical 2 is yellow there.
    pub const YELLOW: u8 = 3;
    /// 4: blue. Physical `#0000FF`.
    pub const BLUE: u8 = 4;
    /// 5: magenta (red + blue). Physical `#FF00FF`.
    pub const MAGENTA: u8 = 5;
    /// 6: cyan (green + blue). Physical `#00FFFF`.
    pub const CYAN: u8 = 6;
    /// 7: white. Physical `#FFFFFF`; the default foreground in MODE 2.
    pub const WHITE: u8 = 7;
    /// 8: flashing black/white (black in the first phase, white in the second).
    pub const FLASH_BLACK_WHITE: u8 = 8;
    /// 9: flashing red/cyan (red first, then cyan).
    pub const FLASH_RED_CYAN: u8 = 9;
    /// 10: flashing green/magenta (green first, then magenta).
    pub const FLASH_GREEN_MAGENTA: u8 = 10;
    /// 11: flashing yellow/blue (yellow first, then blue).
    pub const FLASH_YELLOW_BLUE: u8 = 11;
    /// 12: flashing blue/yellow (blue first, then yellow).
    pub const FLASH_BLUE_YELLOW: u8 = 12;
    /// 13: flashing magenta/green (magenta first, then green).
    pub const FLASH_MAGENTA_GREEN: u8 = 13;
    /// 14: flashing cyan/red (cyan first, then red).
    pub const FLASH_CYAN_RED: u8 = 14;
    /// 15: flashing white/black (white first, then black).
    pub const FLASH_WHITE_BLACK: u8 = 15;
}

/// RGB values of the eight steady BBC colours (full-intensity primaries,
/// as produced by the Micro's digital RGB output).
///
/// Index `n` is BBC colour `n`: red is on when bit 0 of `n` is set, green for bit
/// 1 and blue for bit 2, each at 0 or 255. Also available as
/// [`palettes::BBC`]; MODE 7 teletext uses the same eight colours.
///
/// ```
/// use pixel_art::colour::BBC_RGB;
/// use pixel_art::Rgb;
/// assert_eq!(BBC_RGB[6], Rgb(0, 255, 255)); // cyan = green (2) + blue (4)
/// ```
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
///
/// Only the low four bits of `n` are used (`n AND 15`), so 16 is black again.
/// For `n` in 0–7 the result is [`Physical::Solid`] with [`BBC_RGB`]`[n]`; for 8–15
/// it is [`Physical::Flashing`] between `BBC_RGB[n − 8]` (first phase) and
/// `BBC_RGB[7 − (n − 8)]` (second phase). See the
/// [module documentation](crate::colour) for the full table.
///
/// ```
/// use pixel_art::colour::bbc_physical;
/// use pixel_art::{Physical, Rgb};
///
/// assert_eq!(bbc_physical(1), Physical::Solid(Rgb(255, 0, 0)));
/// assert_eq!(bbc_physical(9), Physical::Flashing(Rgb(255, 0, 0), Rgb(0, 255, 255)));
/// assert_eq!(bbc_physical(17), bbc_physical(1)); // low 4 bits only
/// ```
pub fn bbc_physical(n: u8) -> Physical {
    let n = n & 15;
    if n < 8 {
        Physical::Solid(BBC_RGB[n as usize])
    } else {
        let a = (n - 8) as usize;
        Physical::Flashing(BBC_RGB[a], BBC_RGB[7 - a])
    }
}

/// All 16 BBC physical colours, in order: `bbc_physical(0)` to
/// `bbc_physical(15)`.
///
/// This is the [`ModeSpec::physical`](crate::ModeSpec::physical) list of every
/// BBC mode, the set that [`Screen::palette`](crate::Screen::palette) chooses
/// from.
pub fn bbc_physical_set() -> Vec<Physical> {
    (0..16).map(bbc_physical).collect()
}

/// Ready-made palettes for custom screen modes, from various 8-bit
/// machines and display technologies. Use them with
/// [`ModeSpec::with_palette`](crate::ModeSpec::with_palette).
///
/// | Palette | Colours | What it is |
/// |---|---|---|
/// | [`BBC`](palettes::BBC) | 8 | the BBC Micro's steady colours |
/// | [`CGA`](palettes::CGA) | 16 | IBM PC CGA/EGA 16-colour text palette |
/// | [`ZX_SPECTRUM`](palettes::ZX_SPECTRUM) | 16 | Sinclair ZX Spectrum, normal then bright |
/// | [`C64`](palettes::C64) | 16 | Commodore 64 (Pepto's measured values) |
/// | [`GREEN_LCD`](palettes::GREEN_LCD) | 4 | green monochrome LCD (Game Boy style) |
/// | [`AMBER`](palettes::AMBER) | 4 | black plus amber phosphor shades |
/// | [`NIGHT`](palettes::NIGHT) | 16 | an original night-sky palette for space art |
/// | [`grayscale`](palettes::grayscale) | any | evenly spaced greys |
/// | [`ramp`](palettes::ramp) | any | colours blended through key colours |
///
/// The entries keep each machine's own colour numbering, so index `i` is that
/// machine's colour `i` and, with `with_palette`, logical colour `i`.
///
/// ```
/// use pixel_art::{palettes, ModeSpec, Screen};
///
/// let mut s = Screen::new(ModeSpec::new(256, 192, 16).with_palette(&palettes::ZX_SPECTRUM));
/// s.gcol(0, 2).rect_fill(0, 0, 256, 192); // Spectrum colour 2 is red
/// assert_eq!(s.physical_colour(2).rgb(false), palettes::ZX_SPECTRUM[2]);
/// ```
pub mod palettes {
    use super::Rgb;

    /// The eight steady BBC Micro colours: black, red, green, yellow, blue,
    /// magenta, cyan, white (the same array as
    /// [`BBC_RGB`](super::BBC_RGB)).
    pub const BBC: [Rgb; 8] = super::BBC_RGB;

    /// The 16-colour IBM CGA/EGA text palette.
    ///
    /// Indexed by the PC's IRGB colour number: 0 black, 1 blue, 2 green, 3 cyan,
    /// 4 red, 5 magenta, 6 brown (`#AA5500` rather than dark yellow), 7 light
    /// grey, then the bright versions 8–15: dark grey, light blue, light green,
    /// light cyan, light red, light magenta, yellow, white. Normal channels are
    /// `0xAA`; bright colours add `0x55` to every channel.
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
    ///
    /// Indexed by the Spectrum's colour number (green = 4, red = 2, blue = 1):
    /// 0 black, 1 blue, 2 red, 3 magenta, 4 green, 5 cyan, 6 yellow, 7 white at
    /// normal intensity (channels `0xD7`), then 8–15 the same at bright intensity
    /// (channels `0xFF`). Bright black (8) is still black.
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
    ///
    /// Indexed by the C64's colour number: 0 black, 1 white, 2 red, 3 cyan,
    /// 4 purple, 5 green, 6 blue, 7 yellow, 8 orange, 9 brown, 10 light red,
    /// 11 dark grey, 12 grey, 13 light green, 14 light blue, 15 light grey. The
    /// values are Pepto's widely used measurements of a real VIC-II video chip,
    /// and give the C64's muted, earthy look.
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
    ///
    /// `#0F380F`, `#306230`, `#8BAC0F`, `#9BBC0F`: the values widely used to
    /// imitate the original Game Boy's screen. Index 0 is the darkest (the "ink"),
    /// 3 the lightest (the "paper").
    pub const GREEN_LCD: [Rgb; 4] = [
        Rgb::hex(0x0F380F),
        Rgb::hex(0x306230),
        Rgb::hex(0x8BAC0F),
        Rgb::hex(0x9BBC0F),
    ];

    /// Black plus three shades of amber phosphor.
    ///
    /// `#000000`, `#7A3D00`, `#D98200`, `#FFC34D`, darkest first: the look of an
    /// amber monochrome monitor.
    pub const AMBER: [Rgb; 4] = [
        Rgb::hex(0x000000),
        Rgb::hex(0x7A3D00),
        Rgb::hex(0xD98200),
        Rgb::hex(0xFFC34D),
    ];

    /// A night-sky palette (deep blues to warm light), handy for space art
    /// in custom modes.
    ///
    /// This crate's own palette, in two ramps:
    ///
    /// * 0–11: black through deep navy, indigo, purple, pink, coral, orange and
    ///   pale yellow to white (a sunset or nebula ramp, darkest first);
    /// * 12–15: four cool blues from dark slate to pale sky blue (for water,
    ///   ice or twilight).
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
    ///
    /// Grey `i` has every channel equal to `i × 255 / (n − 1)`, rounded down, so
    /// the first is black and the last white. `n` is raised to at least 2 (so
    /// `grayscale(0)` and `grayscale(1)` both return black and white). This is
    /// the default palette of [`ModeSpec::new`](crate::ModeSpec::new).
    ///
    /// ```
    /// use pixel_art::{palettes, Rgb};
    /// assert_eq!(palettes::grayscale(4), vec![
    ///     Rgb(0, 0, 0), Rgb(85, 85, 85), Rgb(170, 170, 170), Rgb(255, 255, 255),
    /// ]);
    /// ```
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
    ///
    /// The first result is `keys[0]` and the last is the last key; the keys are
    /// spaced evenly along the ramp and the colours between them are
    /// [`Rgb::lerp`] blends. Precisely, colour `i` sits at position
    /// `t = i / (n − 1) × (keys.len() − 1)` and blends key `floor(t)` towards the
    /// next key by the fractional part of `t`.
    ///
    /// With a single key, or `n < 2`, the result is `keys[0]` repeated `n` times
    /// (at least once, so `n = 0` still gives one colour).
    ///
    /// # Panics
    ///
    /// If `keys` is empty.
    ///
    /// ```
    /// use pixel_art::{palettes, ModeSpec, Rgb};
    ///
    /// let fire = palettes::ramp(&[Rgb::hex(0x000000), Rgb::hex(0xFF0000), Rgb::hex(0xFFFF00)], 5);
    /// assert_eq!(fire[0], Rgb(0, 0, 0));
    /// assert_eq!(fire[2], Rgb(255, 0, 0)); // the middle key lands exactly
    /// assert_eq!(fire[4], Rgb(255, 255, 0));
    /// let spec = ModeSpec::new(160, 128, 5).with_palette(&fire);
    /// assert_eq!(spec.colours, 5);
    /// ```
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
