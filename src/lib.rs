//! # pixel-art
//!
//! Retro pixel art in the style of the BBC Micro, rendered to PNG and GIF.
//!
//! The crate reproduces the BBC Micro's graphics model faithfully — screen
//! modes, logical/physical palettes, `GCOL` plotting actions, every `PLOT`
//! code including the Graphics Extension ROM's circles, ellipses and flood
//! fills, the `VDU` byte stream and 8×8 text — and builds a modern toolkit
//! on top: dithered shading, patterns, sprites, curves, 3D wireframes and
//! solids, fractals, attractors, L-systems, generative space, landscape and
//! city scenes, and MODE 7 teletext.
//!
//! ```no_run
//! use pixel_art::prelude::*;
//!
//! let mut s = Screen::new(2);                        // MODE 2: 160×256, 16 colours
//! s.gradient(0, 0, 1280, 1024, &[BLUE, MAGENTA, RED, YELLOW], 90);
//! s.gcol(0, YELLOW).circle_fill(640, 600, 180);      // a sun
//! s.gcol(0, BLACK).polygon_fill(&[(0, 0), (300, 420), (560, 160), (900, 500), (1280, 0)]);
//! s.save_png("sunset.png").unwrap();
//! ```
//!
//! ## Coordinates
//!
//! Drawing uses *logical* coordinates: in the BBC modes a 1280×1024 space
//! with (0, 0) at the bottom-left, whatever the real resolution. That makes
//! pictures resolution-independent (draw once, render in any mode) and lets
//! BBC BASIC programs be ported line for line. Methods that deal in actual
//! pixels say so and use `px, py` measured down from the top-left.
//!
//! ## Where to look
//!
//! * [`Screen`] — the framebuffer and all drawing.
//! * [`plot`] — the `PLOT` code table.
//! * [`shade`] — dithered gradients, lit spheres, stippling, density plots,
//!   image import and sprites.
//! * [`maths`] — graphs, curves, fractals, attractors, surfaces.
//! * [`three`] — 3D meshes, cameras, wireframe and solid rendering.
//! * [`turtle`] — turtle graphics and L-systems.
//! * [`scene`] — generative building blocks for space, landscapes and cities.
//! * [`teletext`] — MODE 7.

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
