//! # pixel-art
//!
//! Retro pixel art in the style of the BBC Micro, rendered to PNG and GIF.
//!
//! The crate reproduces the BBC Micro's graphics model closely (screen
//! modes, logical and physical palettes, `GCOL` plotting actions, every
//! `PLOT` code including the Graphics Extension ROM's circles, ellipses and
//! flood fills, the `VDU` byte stream, 8×8 text) and builds a modern toolkit
//! on top: dithered shading, patterns, sprites, curves, 3D wireframes and
//! solids, fractals, attractors, L-systems, generative space, landscape and
//! city scenes, and MODE 7 teletext.
//!
//! ```
//! use pixel_art::prelude::*;
//!
//! let mut s = Screen::new(2);                        // MODE 2: 160×256 pixels, 16 colours
//! s.gradient(0, 0, 1280, 1024, &[BLUE, MAGENTA, RED, YELLOW], 90); // dithered sky
//! s.gcol(0, YELLOW).circle_fill(640, 600, 180);      // GCOL 0,3 then a filled circle
//! s.gcol(0, BLACK).polygon_fill(&[(0, 0), (300, 420), (560, 160), (900, 500), (1280, 0)]);
//! assert_eq!(s.pixel_at(640, 600), Some(YELLOW));    // POINT(640, 600)
//! // s.save_png("sunset.png")?;                      // 1280×1024 PNG
//! ```
//!
//! # Concepts
//!
//! The BBC Micro's graphics vocabulary is used throughout the API. If you
//! have never used one, these few ideas explain almost everything.
//!
//! ## The screen and its mode
//!
//! A [`Screen`] is a framebuffer plus all the drawing state the BBC kept:
//! colours, palette, cursor, windows and so on. Its size and number of
//! colours come from its *mode* ([`ModeSpec`]):
//!
//! | Mode | Pixels  | Colours | Logical units per pixel (x × y) | Text   |
//! |------|---------|---------|---------------------------------|--------|
//! | 0    | 640×256 | 2       | 2 × 4                           | 80×32  |
//! | 1    | 320×256 | 4       | 4 × 4                           | 40×32  |
//! | 2    | 160×256 | 16      | 8 × 4                           | 20×32  |
//! | 4    | 320×256 | 2       | 4 × 4                           | 40×32  |
//! | 5    | 160×256 | 4       | 8 × 4                           | 20×32  |
//! | 7    | teletext: use [`teletext::Teletext`] instead              |||
//!
//! Modes 3 and 6 (text-only on the BBC) are treated as 0 and 4.
//! [`ModeSpec::new`] makes a custom screen of any size with up to 256
//! colours. Change mode later with [`Screen::set_mode`] (BASIC `MODE n`),
//! which clears the screen and resets colours, palette, windows and cursors
//! (redefined characters are kept).
//!
//! ## Coordinates
//!
//! Drawing uses *logical* coordinates. In every BBC mode the screen is
//! 1280 × 1024 logical units with (0, 0) at the **bottom-left** and y going
//! **up**, whatever the real resolution, so a picture looks the same in any
//! mode and BBC BASIC programs port line for line. In MODE 2 one pixel is
//! 8 × 4 units; in MODE 0 it is 2 × 4.
//!
//! Logical coordinates are measured from the *graphics origin*, which is
//! the bottom-left corner unless you move it with [`Screen::origin`]
//! (BASIC `VDU 29,x;y;`). Methods that deal in real pixels say so and use
//! `px, py` counted from the **top-left**, y going down. Convert with
//! [`Screen::to_pixel`] and [`Screen::from_pixel`].
//!
//! Any number type works as a coordinate (`i32`, `f64`, `u8`, ...) through
//! the [`Coord`] trait, and points can be `(x, y)` tuples or `[x, y]` arrays
//! ([`Point`]).
//!
//! ## Colours: logical and physical
//!
//! You never draw with RGB values. You draw with a *logical colour*, a small
//! number from 0 to (colours − 1). The *palette* maps each logical colour to
//! a *physical colour*, which is what appears in the PNG:
//!
//! * one of the BBC's 16 physical colours: 0 black, 1 red, 2 green,
//!   3 yellow, 4 blue, 5 magenta, 6 cyan, 7 white, and 8–15, which flash
//!   between a colour and its complement (8 = black/white, 9 = red/cyan,
//!   ...). The constants in [`bbc`] name them, and the prelude exports them;
//! * or any RGB colour, as the Acorn Archimedes allowed.
//!
//! The default palettes are: 2 colours → black, white; 4 colours → black,
//! red, yellow, white; 16 colours → physical colour *n* for logical *n*.
//! Remap with [`Screen::palette`] (BASIC `VDU 19,l,p,0,0,0`) or
//! [`Screen::palette_rgb`]. Changing the palette recolours what is already on
//! screen, which is how palette-cycling animation works.
//!
//! Colour numbers above the mode's range wrap round (in a 4-colour mode,
//! colour 5 is colour 1), as on the BBC.
//!
//! ## The drawing colour and GCOL actions
//!
//! [`Screen::gcol`]`(action, colour)` (BASIC `GCOL a,c`) sets the colour that
//! shapes are drawn in and *how* it combines with what is already on screen:
//!
//! | Action | Name    | Result on screen        |
//! |--------|---------|-------------------------|
//! | 0      | set     | colour                  |
//! | 1      | OR      | screen OR colour        |
//! | 2      | AND     | screen AND colour       |
//! | 3      | EOR     | screen EOR colour       |
//! | 4      | invert  | NOT screen              |
//! | 5      | no-op   | screen (unchanged)      |
//! | 6      | AND NOT | screen AND (NOT colour) |
//! | 7      | OR NOT  | screen OR (NOT colour)  |
//!
//! EOR (exclusive OR) is the classic trick: drawing the same shape twice
//! restores the screen, and overlapping lines make moiré patterns. Add 128
//! to the colour to set the *background* colour instead (used by
//! [`Screen::clg`] and PLOT codes that draw in the background). An action of
//! 16 or more paints with one of four *ECF patterns* (Extended Colour Fill,
//! from the Graphics Extension ROM). You can also paint with any
//! [`Pattern`] through [`Screen::fg`].
//!
//! ## The graphics cursor and PLOT
//!
//! The BBC remembers the last points you visited. `MOVE x,y` goes to a point
//! without drawing, `DRAW x,y` draws a line from the cursor to the point,
//! and `PLOT 85,x,y` fills the triangle formed by the new point and the last
//! two. [`Screen::move_to`], [`Screen::draw`] and [`Screen::plot`] work
//! exactly the same way, and [`plot`] documents every PLOT code: points,
//! dotted lines, triangles, rectangles, parallelograms, circles, ellipses,
//! arcs, sectors, flood fills and block copies.
//!
//! The friendlier methods in [`draw`] ([`Screen::line`],
//! [`Screen::circle_fill`], [`Screen::polygon_fill`], ...) take all their
//! points as arguments, and you can mix them freely with `PLOT`.
//!
//! ## Windows
//!
//! All graphics are clipped to the *graphics window* (BASIC `VDU 24`,
//! [`Screen::graphics_window`]), which is the whole screen by default.
//! Text printed with [`Screen::print`] goes in the *text window* (`VDU 28`,
//! [`Screen::text_window`]) and scrolls inside it.
//!
//! ## Text
//!
//! Text uses an 8×8 pixel font. [`Screen::print`] prints at the text cursor
//! (move it with [`Screen::tab`], BASIC `PRINT TAB(x,y)`). After
//! [`Screen::vdu5`] it prints at the graphics cursor instead, in the
//! graphics colour with a transparent background, as BBC programs do for
//! captions. [`Screen::text`] and [`Screen::text_scaled`] draw text at any
//! logical position and size. Redefine characters with
//! [`Screen::define_char`] (BASIC `VDU 23,c,...`); [`font::udg`] has some
//! ready-made ones.
//!
//! ## The VDU stream
//!
//! On the BBC every screen operation is a sequence of bytes sent to the
//! *VDU driver*: `GCOL 0,1` is `VDU 18,0,1` and `MOVE 100,200` is
//! `VDU 25,4,100;200;`. [`Screen::vdu`] and the [`vdu!`] macro accept those
//! bytes directly, so byte sequences from BBC programs work unchanged.
//! The [`vdu`](mod@vdu) module has a table of every code.
//!
//! ## Shading and dithering
//!
//! With only 2 to 16 colours, smooth shading comes from *dithering*: mixing
//! two colours in a fine pattern. Shading functions take a *ramp*, a list
//! of logical colours from one end of the shade to the other, and a value
//! from 0 to 1 at each pixel; values between ramp entries are dithered with
//! the screen's [`Dither`] setting ([`Screen::set_dither`]). See [`shade`].
//!
//! ## Output
//!
//! [`Screen::save_png`] writes a 1280×1024 PNG for any BBC mode (each pixel
//! is scaled up to keep the mode's pixel shape). [`Export`] controls scale,
//! borders and CRT scanlines; [`Animation`] collects frames into a GIF;
//! [`Screen::save_flashing_gif`] animates flashing colours.
//!
//! # Porting BBC BASIC
//!
//! | BBC BASIC                  | pixel-art                                     |
//! |----------------------------|-----------------------------------------------|
//! | `MODE 1`                   | `let mut s = Screen::new(1);` or `s.set_mode(1)` |
//! | `CLS` / `CLG`              | `s.cls()` / `s.clg()`                         |
//! | `GCOL 3,2`                 | `s.gcol(3, 2)`                                |
//! | `COLOUR 129`               | `s.colour(129)`                               |
//! | `VDU 19,1,4,0,0,0`         | `s.palette(1, BLUE)` or `vdu!(s => 19,1,4,0,0,0)` |
//! | `MOVE x,y` / `DRAW x,y`    | `s.move_to(x, y)` / `s.draw(x, y)`            |
//! | `PLOT 85,x,y`              | `s.plot(85, x, y)`                            |
//! | `POINT(x,y)`               | `s.pixel_at(x, y)`                            |
//! | `VDU 29,x;y;` (origin)     | `s.origin(x, y)`                              |
//! | `VDU 24,l;b;r;t;`          | `s.graphics_window(l, b, r, t)`               |
//! | `VDU 28,l,b,r,t`           | `s.text_window(l, b, r, t)`                   |
//! | `VDU 23,c,b0,...,b7`       | `s.define_char(c, [b0, ..., b7])`             |
//! | `VDU 5` / `VDU 4`          | `s.vdu5()` / `s.vdu4()`                       |
//! | `PRINT TAB(x,y);"HI"`      | `s.tab(x, y).print("HI")`                     |
//! | `RND(6)`                   | `rng.rnd(6)` with a seeded [`Rng`]            |
//! | any `VDU a,b,c;...`        | `vdu!(s => a, b, c; ...)`                     |
//!
//! `examples/bbc_basic.rs` translates three complete programs.
//!
//! # Where to look
//!
//! | Module          | What it has                                                    |
//! |-----------------|----------------------------------------------------------------|
//! | [`screen`]      | [`Screen`]: state, colours, palette, windows, pixel access     |
//! | [`mode`]        | [`ModeSpec`]: BBC modes and custom screens                     |
//! | [`colour`]      | physical colours, [`Rgb`], [`bbc`] names, retro [`palettes`]   |
//! | [`draw`]        | lines, shapes, polygons, curves, flood fill                    |
//! | [`plot`]        | the `PLOT` code table                                          |
//! | [`vdu`](mod@vdu) | the `VDU` code table, text printing, the [`vdu!`] macro        |
//! | [`font`]        | the 8×8 font and user-defined graphics characters              |
//! | [`pattern`]     | [`Dither`] modes, [`Pattern`]s and [`Paint`]                   |
//! | [`shade`]       | gradients, lit spheres, stippling, density plots, images, [`Sprite`]s |
//! | [`maths`]       | graphs, curves, fractals, attractors, 3D surface plots         |
//! | [`three`]       | 3D meshes, cameras, wireframe, hidden-line and solid rendering |
//! | [`turtle`]      | turtle graphics and L-systems                                  |
//! | [`scene`]       | space, landscape and city building blocks                      |
//! | [`teletext`]    | MODE 7 teletext pages                                          |
//! | [`geom`]        | point-list geometry: curves, transforms, fitting               |
//! | [`rng`]         | seeded random numbers and gradient noise                       |
//! | [`export`]      | PNG and GIF output, [`Image`], [`Animation`]                   |
//!
//! Start with `use pixel_art::prelude::*;`, which brings in [`Screen`], the
//! colour names and the other everyday types (see [`prelude`]).

#![warn(missing_docs)]

pub mod colour;
pub mod draw;
pub mod export;
pub mod font;
pub mod geom;
pub mod maths;
pub mod mode;
pub mod pattern;
pub mod plot;
mod raster;
pub mod rng;
pub mod scene;
pub mod screen;
pub mod shade;
pub mod teletext;
pub mod three;
pub mod turtle;
pub mod vdu;

// Compile the README's examples as doctests so they stay correct.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;

pub use colour::{bbc, palettes, Physical, Rgb};
pub use draw::Point;
pub use export::{Animation, Error, Export, Image, Result};
pub use mode::ModeSpec;
pub use pattern::{Dither, Paint, Pattern};
pub use raster::FillRule;
pub use rng::{Noise, Rng};
pub use screen::{Action, Coord, Screen};
pub use shade::Sprite;

/// Everything you usually need: `use pixel_art::prelude::*;`
///
/// Brings in:
///
/// * [`Screen`], [`ModeSpec`] and [`Action`]: the screen and its settings;
/// * the BBC physical colour names (`BLACK`, `RED`, `GREEN`, `YELLOW`,
///   `BLUE`, `MAGENTA`, `CYAN`, `WHITE` and the `FLASH_*` colours) and the
///   [`bbc`] module itself;
/// * [`palettes`] and [`Rgb`] for custom colours;
/// * [`Dither`], [`Pattern`], [`Paint`] and [`FillRule`] for fills;
/// * [`Rng`] and [`Noise`] for seeded randomness;
/// * [`Sprite`], [`Image`], [`Export`] and [`Animation`];
/// * the [`vdu!`](crate::vdu!) macro.
///
/// ```
/// use pixel_art::prelude::*;
/// let mut s = Screen::new(1);
/// s.palette(1, BLUE).gcol(0, 1).rect_fill(0, 0, 640, 512);
/// assert_eq!(s.pixel_at(100, 100), Some(1));
/// ```
pub mod prelude {
    pub use crate::colour::bbc;
    pub use crate::colour::bbc::*;
    pub use crate::colour::{palettes, Rgb};
    pub use crate::export::{Animation, Export, Image};
    pub use crate::mode::ModeSpec;
    pub use crate::pattern::{Dither, Paint, Pattern};
    pub use crate::raster::FillRule;
    pub use crate::rng::{Noise, Rng};
    pub use crate::screen::{Action, Screen};
    pub use crate::shade::Sprite;
    pub use crate::vdu;
}
