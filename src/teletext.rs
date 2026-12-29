//! MODE 7: the BBC's teletext display.
//!
//! MODE 7 is a 40×25 grid of characters rendered by a teletext chip.
//! There is no pixel graphics; instead, *control codes* (bytes 128–159)
//! placed in the grid change the colour and style of everything after them
//! on the same row, and in *graphics* mode most characters become 2×3
//! block mosaics ("sixels"). Each control code occupies a cell, shown as a
//! space. Many BBC Micro Bot posts are MODE 7 art.
//!
//! ```no_run
//! use pixel_art::teletext::{codes, Teletext};
//!
//! let mut t = Teletext::new();
//! t.put(0, 0, &[codes::ALPHA_YELLOW, codes::DOUBLE_HEIGHT]);
//! t.print_at(2, 0, "HELLO TELETEXT");
//! t.put(0, 1, &[codes::ALPHA_YELLOW, codes::DOUBLE_HEIGHT]);
//! t.print_at(2, 1, "HELLO TELETEXT");
//! for row in 3..25 {
//!     t.put(0, row, &[codes::GRAPHICS_CYAN]);
//! }
//! t.sixel_line(2, 9, 79, 74);
//! t.save_png("teletext.png").unwrap();
//! ```

use crate::colour::{Rgb, BBC_RGB};
use crate::export::{Animation, Export, Image, Result};
use crate::font::Font;
use std::path::Path;

/// Teletext control codes. Most take effect from the *next* cell
/// ("set-after"); some take effect in their own cell ("set-at").
pub mod codes {
    /// Alphanumeric red (set-after).
    pub const ALPHA_RED: u8 = 129;
    /// Alphanumeric green.
    pub const ALPHA_GREEN: u8 = 130;
    /// Alphanumeric yellow.
    pub const ALPHA_YELLOW: u8 = 131;
    /// Alphanumeric blue.
    pub const ALPHA_BLUE: u8 = 132;
    /// Alphanumeric magenta.
    pub const ALPHA_MAGENTA: u8 = 133;
    /// Alphanumeric cyan.
    pub const ALPHA_CYAN: u8 = 134;
    /// Alphanumeric white.
    pub const ALPHA_WHITE: u8 = 135;
    /// Start flashing (set-after).
    pub const FLASH: u8 = 136;
    /// Stop flashing (set-at).
    pub const STEADY: u8 = 137;
    /// Normal height (set-at).
    pub const NORMAL_HEIGHT: u8 = 140;
    /// Double height (set-after). Repeat the row's text on the next row.
    pub const DOUBLE_HEIGHT: u8 = 141;
    /// Graphics red (set-after).
    pub const GRAPHICS_RED: u8 = 145;
    /// Graphics green.
    pub const GRAPHICS_GREEN: u8 = 146;
    /// Graphics yellow.
    pub const GRAPHICS_YELLOW: u8 = 147;
    /// Graphics blue.
    pub const GRAPHICS_BLUE: u8 = 148;
    /// Graphics magenta.
    pub const GRAPHICS_MAGENTA: u8 = 149;
    /// Graphics cyan.
    pub const GRAPHICS_CYAN: u8 = 150;
    /// Graphics white.
    pub const GRAPHICS_WHITE: u8 = 151;
    /// Conceal (set-at).
    pub const CONCEAL: u8 = 152;
    /// Contiguous graphics (set-at).
    pub const CONTIGUOUS: u8 = 153;
    /// Separated graphics (set-at).
    pub const SEPARATED: u8 = 154;
    /// Black background (set-at).
    pub const BLACK_BACKGROUND: u8 = 156;
    /// New background: the current foreground colour (set-at).
    pub const NEW_BACKGROUND: u8 = 157;
    /// Hold graphics: control cells repeat the last mosaic (set-at).
    pub const HOLD: u8 = 158;
    /// Release graphics (set-after).
    pub const RELEASE: u8 = 159;

    /// The alphanumeric colour code for colour 1–7.
    pub const fn alpha(colour: u8) -> u8 {
        128 + (colour & 7)
    }

    /// The graphics colour code for colour 1–7.
    pub const fn graphics(colour: u8) -> u8 {
        144 + (colour & 7)
    }
}

/// Columns on a teletext screen.
pub const COLS: usize = 40;
/// Rows on a teletext screen.
pub const ROWS: usize = 25;
/// Rendered cell width in pixels at scale 1.
pub const CELL_W: u32 = 16;
/// Rendered cell height in pixels at scale 1.
pub const CELL_H: u32 = 20;

/// A MODE 7 teletext screen.
#[derive(Clone)]
pub struct Teletext {
    cells: [[u8; COLS]; ROWS],
    font: Font,
    cursor: (usize, usize),
}

impl Default for Teletext {
    fn default() -> Teletext {
        Teletext::new()
    }
}

impl std::fmt::Debug for Teletext {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Teletext").field("cursor", &self.cursor).finish_non_exhaustive()
    }
}

impl Teletext {
    /// A blank screen (all spaces).
    pub fn new() -> Teletext {
        Teletext { cells: [[32; COLS]; ROWS], font: Font::default(), cursor: (0, 0) }
    }

    /// Clear to spaces and home the cursor.
    pub fn clear(&mut self) -> &mut Self {
        self.cells = [[32; COLS]; ROWS];
        self.cursor = (0, 0);
        self
    }

    /// The byte in a cell.
    pub fn get(&self, col: usize, row: usize) -> u8 {
        self.cells[row % ROWS][col % COLS]
    }

    /// Set one cell.
    pub fn set(&mut self, col: usize, row: usize, byte: u8) -> &mut Self {
        if col < COLS && row < ROWS {
            self.cells[row][col] = byte;
        }
        self
    }

    /// Write raw bytes (characters or control codes) from a cell rightwards.
    pub fn put(&mut self, col: usize, row: usize, bytes: &[u8]) -> &mut Self {
        for (i, &b) in bytes.iter().enumerate() {
            self.set(col + i, row, b);
        }
        self
    }

    /// Write text from a cell rightwards (no wrapping). Characters
    /// U+0080–U+00FF write those bytes, so control codes can be embedded
    /// as `'\u{83}'` etc.
    pub fn print_at(&mut self, col: usize, row: usize, text: &str) -> &mut Self {
        let bytes: Vec<u8> = text.chars().map(crate::vdu::char_code).collect();
        self.put(col, row, &bytes)
    }

    /// Print at the cursor with wrapping; `'\n'` starts a new line.
    pub fn print(&mut self, text: &str) -> &mut Self {
        for c in text.chars() {
            if c == '\n' {
                self.cursor = (0, (self.cursor.1 + 1) % ROWS);
                continue;
            }
            let (col, row) = self.cursor;
            self.set(col, row, crate::vdu::char_code(c));
            self.cursor.0 += 1;
            if self.cursor.0 >= COLS {
                self.cursor = (0, (row + 1) % ROWS);
            }
        }
        self
    }

    /// Move the print cursor.
    pub fn tab(&mut self, col: usize, row: usize) -> &mut Self {
        self.cursor = (col.min(COLS - 1), row.min(ROWS - 1));
        self
    }

    /// Put a control code at the start of every row in `rows`.
    pub fn fill_column(&mut self, col: usize, rows: std::ops::Range<usize>, code: u8) -> &mut Self {
        for r in rows {
            self.set(col, r, code);
        }
        self
    }

    // ------------------------------------------------------------------
    // Mosaic graphics
    // ------------------------------------------------------------------

    /// Turn a sixel on or off. The sixel grid is 80×75: each cell holds
    /// 2×3 sixels. The cell must be on a row in graphics mode (a graphics
    /// colour code earlier in the row) to show as blocks, and remember
    /// that cells holding control codes cannot also hold sixels.
    pub fn sixel(&mut self, x: i32, y: i32, on: bool) -> &mut Self {
        if x < 0 || y < 0 || x >= (COLS * 2) as i32 || y >= (ROWS * 3) as i32 {
            return self;
        }
        let (col, row) = (x as usize / 2, y as usize / 3);
        let bit = match (x % 2, y % 3) {
            (0, 0) => 1,
            (1, 0) => 2,
            (0, 1) => 4,
            (1, 1) => 8,
            (0, 2) => 16,
            _ => 64,
        };
        let mut v = self.cells[row][col];
        if v & 0x7F < 32 {
            // A control code: leave it alone.
            return self;
        }
        if !is_mosaic(v) {
            v = 0x20;
        }
        v = if on { v | bit } else { v & !bit };
        self.cells[row][col] = v | 0x20;
        self
    }

    /// Whether a sixel is set.
    pub fn sixel_at(&self, x: i32, y: i32) -> bool {
        if x < 0 || y < 0 || x >= (COLS * 2) as i32 || y >= (ROWS * 3) as i32 {
            return false;
        }
        let v = self.cells[y as usize / 3][x as usize / 2];
        if !is_mosaic(v) {
            return false;
        }
        let bit = match (x % 2, y % 3) {
            (0, 0) => 1,
            (1, 0) => 2,
            (0, 1) => 4,
            (1, 1) => 8,
            (0, 2) => 16,
            _ => 64,
        };
        v & bit != 0
    }

    /// A line of sixels.
    pub fn sixel_line(&mut self, x0: i32, y0: i32, x1: i32, y1: i32) -> &mut Self {
        crate::raster::line(x0, y0, x1, y1, |x, y| {
            self.sixel(x, y, true);
        });
        self
    }

    /// A filled rectangle of sixels (inclusive).
    pub fn sixel_rect(&mut self, x0: i32, y0: i32, x1: i32, y1: i32) -> &mut Self {
        for y in y0.min(y1)..=y0.max(y1) {
            for x in x0.min(x1)..=x0.max(x1) {
                self.sixel(x, y, true);
            }
        }
        self
    }

    /// Set every sixel for which `f(x, y)` is true, within columns
    /// `cols` (in cells) so you can keep control-code columns free.
    pub fn sixels_where(&mut self, cols: std::ops::Range<usize>, f: impl Fn(i32, i32) -> bool) -> &mut Self {
        for y in 0..(ROWS * 3) as i32 {
            for x in (cols.start * 2) as i32..(cols.end.min(COLS) * 2) as i32 {
                if f(x, y) {
                    self.sixel(x, y, true);
                }
            }
        }
        self
    }

    // ------------------------------------------------------------------
    // Rendering
    // ------------------------------------------------------------------

    /// Render to an image: 640×500 at scale 1. `phase` chooses the flash
    /// phase (flashing text disappears in phase `true`).
    pub fn render(&self, scale: u32, phase: bool) -> Image {
        let s = scale.max(1);
        let (cw, ch) = (CELL_W * s, CELL_H * s);
        let mut img = Image::new(COLS as u32 * cw, ROWS as u32 * ch);
        let mut prev_had_double = false;
        let mut prev_was_bottom = false;
        for row in 0..ROWS {
            let bottom_row = prev_had_double && !prev_was_bottom;
            let mut had_double = false;
            let mut st = RowState::default();
            for col in 0..COLS {
                let raw = self.cells[row][col];
                let b = raw & 0x7F;
                // Set-at codes.
                if b < 32 {
                    match b {
                        0x09 => st.flash = false,
                        0x0C => {
                            if st.double {
                                st.held = 0x20;
                            }
                            st.double = false
                        }
                        0x18 => st.conceal = true,
                        0x19 => st.separated = false,
                        0x1A => st.separated = true,
                        0x1C => st.bg = 0,
                        0x1D => st.bg = st.fg,
                        0x1E => st.hold = true,
                        _ => {}
                    }
                }
                // What this cell shows.
                let shown = if b < 32 {
                    if st.hold && st.graphics {
                        Glyph::Mosaic(st.held, st.held_sep)
                    } else {
                        Glyph::Blank
                    }
                } else if st.graphics && is_mosaic(b) {
                    st.held = b;
                    st.held_sep = st.separated;
                    Glyph::Mosaic(b, st.separated)
                } else {
                    Glyph::Char(b)
                };
                let visible = !(st.conceal || (st.flash && phase));
                let (fg, bg) = (BBC_RGB[st.fg as usize], BBC_RGB[st.bg as usize]);
                let half = if st.double {
                    if bottom_row {
                        Half::Bottom
                    } else {
                        Half::Top
                    }
                } else if bottom_row {
                    Half::Hidden
                } else {
                    Half::Normal
                };
                self.draw_cell(&mut img, col, row, s, if visible { shown } else { Glyph::Blank }, fg, bg, half);
                // Set-after codes.
                if b < 32 {
                    match b {
                        0x01..=0x07 => {
                            st.fg = b;
                            if st.graphics {
                                st.held = 0x20;
                            }
                            st.graphics = false;
                            st.conceal = false;
                        }
                        0x11..=0x17 => {
                            st.fg = b - 0x10;
                            if !st.graphics {
                                st.held = 0x20;
                            }
                            st.graphics = true;
                            st.conceal = false;
                        }
                        0x08 => st.flash = true,
                        0x0D => {
                            if !st.double {
                                st.held = 0x20;
                            }
                            st.double = true;
                            had_double = true;
                        }
                        0x1F => st.hold = false,
                        _ => {}
                    }
                }
            }
            prev_was_bottom = bottom_row;
            prev_had_double = had_double;
        }
        img
    }

    #[allow(clippy::too_many_arguments)]
    fn draw_cell(&self, img: &mut Image, col: usize, row: usize, s: u32, g: Glyph, fg: Rgb, bg: Rgb, half: Half) {
        let (cw, ch) = (CELL_W * s, CELL_H * s);
        let (x0, y0) = (col as u32 * cw, row as u32 * ch);
        for y in 0..ch {
            for x in 0..cw {
                // Coordinates within an unscaled 16×20 cell, or a 16×40
                // double-height cell.
                let (ux, uy) = (x / s, y / s);
                let on = match half {
                    Half::Hidden => false,
                    Half::Normal => pixel_on(&self.font, g, ux, uy, false),
                    Half::Top => pixel_on(&self.font, g, ux, uy, true),
                    Half::Bottom => pixel_on(&self.font, g, ux, uy + CELL_H, true),
                };
                img.set(x0 + x, y0 + y, if on { fg } else { bg });
            }
        }
    }

    /// Save as PNG at scale 2 (1280×1000).
    pub fn save_png(&self, path: impl AsRef<Path>) -> Result<()> {
        self.render(2, false).save_png(path)
    }

    /// Save as PNG at a chosen scale.
    pub fn save_png_scaled(&self, path: impl AsRef<Path>, scale: u32) -> Result<()> {
        self.render(scale, false).save_png(path)
    }

    /// Save an animated GIF showing flashing text.
    pub fn save_flashing_gif(&self, path: impl AsRef<Path>, scale: u32) -> Result<()> {
        let mut anim = Animation::new(Export::native());
        for phase in [false, true] {
            let img = self.render(scale, phase);
            anim.push_image(&img, 50);
        }
        anim.save_gif(path)
    }
}

#[derive(Copy, Clone)]
enum Glyph {
    Blank,
    Char(u8),
    Mosaic(u8, bool),
}

#[derive(Copy, Clone)]
enum Half {
    Normal,
    Top,
    Bottom,
    Hidden,
}

struct RowState {
    fg: u8,
    bg: u8,
    graphics: bool,
    separated: bool,
    flash: bool,
    double: bool,
    hold: bool,
    conceal: bool,
    held: u8,
    held_sep: bool,
}

impl Default for RowState {
    fn default() -> RowState {
        RowState {
            fg: 7,
            bg: 0,
            graphics: false,
            separated: false,
            flash: false,
            double: false,
            hold: false,
            conceal: false,
            held: 0x20,
            held_sep: false,
        }
    }
}

fn is_mosaic(b: u8) -> bool {
    let b = b & 0x7F;
    (0x20..0x40).contains(&b) || (0x60..0x80).contains(&b)
}

/// Is pixel `(x, y)` lit in a 16×20 cell (or 16×40 when `tall`)?
fn pixel_on(font: &Font, g: Glyph, x: u32, y: u32, tall: bool) -> bool {
    let vs = if tall { 2 } else { 1 };
    match g {
        Glyph::Blank => false,
        Glyph::Char(c) => {
            // The 8×8 glyph scaled 2× across and 2× (or 4×) down, with a
            // 2-pixel (or 4-pixel) margin above.
            let top = 2 * vs;
            if y < top {
                return false;
            }
            let gy = (y - top) / (2 * vs);
            let gx = x / 2;
            gy < 8 && font.glyph(c)[gy as usize] & (0x80 >> gx) != 0
        }
        Glyph::Mosaic(b, sep) => {
            let b = b & 0x7F;
            let y = y / vs;
            let col = (x / 8) as u8;
            let (band, top, h) = if y < 6 {
                (0, 0, 6)
            } else if y < 14 {
                (1, 6, 8)
            } else {
                (2, 14, 6)
            };
            let bit = match (col, band) {
                (0, 0) => 1,
                (1, 0) => 2,
                (0, 1) => 4,
                (1, 1) => 8,
                (0, 2) => 16,
                _ => 64,
            };
            if b & bit == 0 {
                return false;
            }
            if sep {
                let lx = x % 8;
                let ly = y - top;
                lx >= 2 && ly < h - 2
            } else {
                true
            }
        }
    }
}

impl Animation {
    /// Capture a ready-made RGB image as a frame (colours are reduced to at
    /// most 256 distinct values).
    pub fn push_image(&mut self, img: &Image, delay_cs: u16) -> &mut Self {
        let mut palette: Vec<Rgb> = Vec::new();
        let mut pix = Vec::with_capacity((img.width * img.height) as usize);
        for y in 0..img.height {
            for x in 0..img.width {
                let c = img.get(x, y);
                let i = match palette.iter().position(|&p| p == c) {
                    Some(i) => i,
                    None if palette.len() < 256 => {
                        palette.push(c);
                        palette.len() - 1
                    }
                    None => palette.iter().enumerate().min_by_key(|(_, p)| p.dist2(c)).map(|(i, _)| i).unwrap(),
                };
                pix.push(i as u8);
            }
        }
        self.push_raw(img.width, img.height, (1, 1), pix, palette, delay_cs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sixels_round_trip() {
        let mut t = Teletext::new();
        t.set(0, 0, codes::GRAPHICS_WHITE);
        t.sixel(3, 1, true);
        assert!(t.sixel_at(3, 1));
        assert!(!t.sixel_at(2, 1));
        assert_eq!(t.get(1, 0), 0x20 | 8);
        // Control cells are protected.
        t.sixel(0, 0, true);
        assert_eq!(t.get(0, 0), codes::GRAPHICS_WHITE);
    }

    #[test]
    fn renders_colours() {
        let mut t = Teletext::new();
        t.put(0, 0, &[codes::GRAPHICS_RED, 0x7F]);
        let img = t.render(1, false);
        assert_eq!(img.get(CELL_W + 4, 4), Rgb(255, 0, 0));
        assert_eq!(img.get(4, 4), Rgb(0, 0, 0));
    }
}
