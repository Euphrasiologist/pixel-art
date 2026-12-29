//! The VDU driver: the BBC's byte-stream interface to the screen, plus
//! text output.
//!
//! Everything a BBC program displays passes through `VDU`: `PRINT` sends
//! character codes, `PLOT` sends `VDU 25,...`, `GCOL` sends `VDU 18,...`.
//! [`Screen::vdu`] accepts those same bytes, so sequences copied from BBC
//! programs (or BBC Micro Bot posts) work directly. The [`vdu!`](crate::vdu!)
//! macro supports BBC BASIC's `;` suffix for 16-bit values.

use crate::colour::Rgb;
use crate::pattern::Pattern;
use crate::screen::{Coord, Ink, Screen};

/// Parameter bytes that follow each VDU control code.
fn param_count(code: u8) -> usize {
    match code {
        1 | 17 => 1,
        18 | 31 => 2,
        19 => 5,
        22 => 1,
        23 => 9,
        24 => 8,
        25 => 5,
        28 | 29 => 4,
        _ => 0,
    }
}

fn word(lo: u8, hi: u8) -> f64 {
    i16::from_le_bytes([lo, hi]) as f64
}

/// Encode text for the VDU stream: characters up to U+00FF map to their
/// byte value (so `'\u{80}'`–`'\u{FF}'` print user-defined characters),
/// `'£'` maps to 96 as on the BBC, anything else to `?`.
pub(crate) fn char_code(c: char) -> u8 {
    match c {
        '£' => 96,
        c if (c as u32) < 256 => c as u32 as u8,
        _ => b'?',
    }
}

impl Screen {
    /// Send bytes to the VDU driver, exactly like BBC BASIC's `VDU`
    /// statement. Multi-byte commands may be split across calls.
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(2);
    /// s.vdu(&[19, 1, 4, 0, 0, 0]);          // logical 1 -> blue
    /// s.vdu(&[18, 0, 1]);                   // GCOL 0,1
    /// s.vdu(&[25, 4, 0, 0, 0, 0]);          // MOVE 0,0
    /// s.vdu(&[25, 5, 0, 5, 0, 4]);          // DRAW 1280,1024
    /// ```
    pub fn vdu(&mut self, bytes: &[u8]) -> &mut Self {
        for &b in bytes {
            self.vdu_byte(b);
        }
        self
    }

    /// Print text through the VDU driver at the text cursor (or the
    /// graphics cursor after [`vdu5`](Screen::vdu5)). `'\n'` starts a new
    /// line; other control characters act as VDU codes.
    pub fn print(&mut self, text: &str) -> &mut Self {
        for c in text.chars() {
            if c == '\n' {
                self.vdu_byte(10);
                self.vdu_byte(13);
            } else {
                self.vdu_byte(char_code(c));
            }
        }
        self
    }

    /// `VDU 4`: print text at the text cursor (the default).
    pub fn vdu4(&mut self) -> &mut Self {
        self.vdu5 = false;
        self
    }

    /// `VDU 5`: print text at the graphics cursor, drawn in the graphics
    /// foreground colour and action with a transparent background.
    pub fn vdu5(&mut self) -> &mut Self {
        self.vdu5 = true;
        self
    }

    /// `PRINT TAB(x, y)` / `VDU 31,x,y`: move the text cursor within the
    /// text window.
    pub fn tab(&mut self, x: u8, y: u8) -> &mut Self {
        let (l, t, r, b) = self.twin;
        let (cx, cy) = (l + x as i32, t + y as i32);
        if cx <= r && cy <= b {
            self.tcur = (cx, cy);
        }
        self
    }

    /// The text cursor position within the text window.
    pub fn text_cursor(&self) -> (i32, i32) {
        (self.tcur.0 - self.twin.0, self.tcur.1 - self.twin.1)
    }

    fn vdu_byte(&mut self, b: u8) {
        if self.vneed > 0 {
            self.vq.push(b);
            self.vneed -= 1;
            if self.vneed == 0 {
                let q = std::mem::take(&mut self.vq);
                self.vdu_exec(q[0], &q[1..]);
            }
            return;
        }
        let need = param_count(b);
        if need > 0 {
            self.vq.clear();
            self.vq.push(b);
            self.vneed = need;
        } else {
            self.vdu_exec(b, &[]);
        }
    }

    fn vdu_exec(&mut self, code: u8, p: &[u8]) {
        if self.vdisabled && code != 6 {
            return;
        }
        match code {
            4 => self.vdu5 = false,
            5 => self.vdu5 = true,
            6 => self.vdisabled = false,
            8 => self.cursor_left(),
            9 => self.cursor_right(),
            10 => self.cursor_down(),
            11 => self.cursor_up(),
            12 => {
                if self.vdu5 {
                    self.clg();
                    let (x, y) = self.centre_abs(self.gwin.x0, self.gwin.y0);
                    self.push_point(x, y);
                } else {
                    self.cls();
                }
            }
            13 => {
                if self.vdu5 {
                    let x = self.centre_abs(self.gwin.x0, 0).0 - self.units().0 / 2.0;
                    let y = self.pts[0].1;
                    self.pts[0] = (x, y);
                } else {
                    self.tcur.0 = self.twin.0;
                }
            }
            16 => {
                self.clg();
            }
            17 => {
                self.colour(p[0]);
            }
            18 => {
                self.gcol(p[0], p[1]);
            }
            19 => {
                if p[1] == 16 {
                    self.palette_rgb(p[0], Rgb(p[2], p[3], p[4]));
                } else {
                    self.palette(p[0], p[1]);
                }
            }
            20 => {
                self.reset_palette();
            }
            21 => self.vdisabled = true,
            22 => {
                let m = p[0] & 7;
                if m != 7 {
                    self.set_mode(m);
                }
            }
            23 => self.vdu23(p),
            24 => {
                let (l, b, r, t) = (word(p[0], p[1]), word(p[2], p[3]), word(p[4], p[5]), word(p[6], p[7]));
                self.graphics_window(l, b, r, t);
            }
            25 => {
                self.plot(p[0], word(p[1], p[2]), word(p[3], p[4]));
            }
            26 => {
                self.reset_windows();
            }
            28 => {
                self.text_window(p[0], p[1], p[2], p[3]);
            }
            29 => {
                self.origin(word(p[0], p[1]), word(p[2], p[3]));
            }
            30 => {
                if self.vdu5 {
                    let (xu, yu) = self.units();
                    let x = self.gwin.x0 as f64 * xu;
                    let y = (self.spec.height as i32 - self.gwin.y0) as f64 * yu - 1.0;
                    self.push_point(x, y);
                } else {
                    self.tcur = (self.twin.0, self.twin.1);
                }
            }
            31 => {
                self.tab(p[0], p[1]);
            }
            127 => self.delete_char(),
            32..=126 | 128..=255 => self.put_char(code),
            _ => {}
        }
    }

    fn vdu23(&mut self, p: &[u8]) {
        let data: [u8; 8] = p[1..9].try_into().unwrap();
        match p[0] {
            2..=5 => {
                let pat = self.decode_pattern_bytes(&data);
                self.ecf[(p[0] - 2) as usize] = pat;
            }
            6 => {
                self.set_dot_pattern(data[0]);
            }
            11 => {
                let c = self.spec.colours;
                self.ecf = crate::screen::default_ecf(c);
            }
            12..=15 => {
                let cells = data.iter().map(|&c| self.spec.wrap_colour(c as u32)).collect();
                self.ecf[(p[0] - 12) as usize] = Pattern::new(2, 4, cells);
            }
            32..=255 => self.font.define(p[0], data),
            _ => {}
        }
    }

    /// Decode 8 bytes in BBC screen-memory format into a pattern, the
    /// format `VDU 23,2..5` uses.
    fn decode_pattern_bytes(&self, data: &[u8; 8]) -> Pattern {
        let ppb = self.spec.pixels_per_byte();
        let mut cells = Vec::with_capacity(8 * ppb as usize);
        for &b in data {
            for i in 0..ppb {
                let c = match ppb {
                    8 => (b >> (7 - i)) & 1,
                    4 => (((b >> (7 - i)) & 1) << 1) | ((b >> (3 - i)) & 1),
                    2 => {
                        let s = 1 - i; // pixel 0 uses bits 7,5,3,1; pixel 1 uses 6,4,2,0
                        (((b >> (6 + s)) & 1) << 3)
                            | (((b >> (4 + s)) & 1) << 2)
                            | (((b >> (2 + s)) & 1) << 1)
                            | ((b >> s) & 1)
                    }
                    _ => b,
                };
                cells.push(self.spec.wrap_colour(c as u32));
            }
        }
        Pattern::new(ppb, 8, cells)
    }

    // ------------------------------------------------------------------
    // Character output
    // ------------------------------------------------------------------

    fn put_char(&mut self, code: u8) {
        let glyph = *self.font.glyph(code);
        if self.vdu5 {
            let (px, py) = self.px_of(self.pts[0].0, self.pts[0].1);
            for (r, row) in glyph.iter().enumerate() {
                for c in 0..8 {
                    if row & (0x80 >> c) != 0 {
                        self.put(px + c, py + r as i32, Ink::Fg);
                    }
                }
            }
            self.cursor_right();
        } else {
            let (col, row) = self.tcur;
            let (fg, bg) = (self.tfg, self.tbg);
            for (r, bits) in glyph.iter().enumerate() {
                for c in 0..8 {
                    let on = bits & (0x80 >> c) != 0;
                    self.set_px(col * 8 + c, row * 8 + r as i32, if on { fg } else { bg });
                }
            }
            self.cursor_right();
        }
    }

    fn delete_char(&mut self) {
        self.cursor_left();
        if self.vdu5 {
            let (px, py) = self.px_of(self.pts[0].0, self.pts[0].1);
            self.px_rect_fill(px, py, px + 7, py + 7, Ink::Bg);
        } else {
            let (col, row) = self.tcur;
            let bg = self.tbg;
            for r in 0..8 {
                for c in 0..8 {
                    self.set_px(col * 8 + c, row * 8 + r, bg);
                }
            }
        }
    }

    fn char_step(&self) -> (f64, f64) {
        let (xu, yu) = self.units();
        (8.0 * xu, 8.0 * yu)
    }

    fn cursor_right(&mut self) {
        if self.vdu5 {
            let (dx, dy) = self.char_step();
            let (mut x, mut y) = self.pts[0];
            x += dx;
            let (right, _) = self.centre_abs(self.gwin.x1, 0);
            if x > right {
                x = self.gwin.x0 as f64 * self.units().0;
                y -= dy;
            }
            self.pts[0] = (x, y);
        } else {
            let (l, _, r, _) = self.twin;
            self.tcur.0 += 1;
            if self.tcur.0 > r {
                self.tcur.0 = l;
                self.cursor_down();
            }
        }
    }

    fn cursor_left(&mut self) {
        if self.vdu5 {
            let (dx, _) = self.char_step();
            self.pts[0].0 -= dx;
        } else {
            let (l, _, r, _) = self.twin;
            self.tcur.0 -= 1;
            if self.tcur.0 < l {
                self.tcur.0 = r;
                self.cursor_up();
            }
        }
    }

    fn cursor_down(&mut self) {
        if self.vdu5 {
            let (_, dy) = self.char_step();
            self.pts[0].1 -= dy;
        } else {
            self.tcur.1 += 1;
            if self.tcur.1 > self.twin.3 {
                self.tcur.1 = self.twin.3;
                self.scroll_text(1);
            }
        }
    }

    fn cursor_up(&mut self) {
        if self.vdu5 {
            let (_, dy) = self.char_step();
            self.pts[0].1 += dy;
        } else {
            self.tcur.1 -= 1;
            if self.tcur.1 < self.twin.1 {
                self.tcur.1 = self.twin.1;
                self.scroll_text(-1);
            }
        }
    }

    /// Scroll the text window up (`dir` = 1) or down (`dir` = -1) one line.
    fn scroll_text(&mut self, dir: i32) {
        let (l, t, r, b) = self.twin;
        let (x0, x1) = (l * 8, (r + 1) * 8 - 1);
        let (y0, y1) = (t * 8, (b + 1) * 8 - 1);
        let rows: Vec<i32> = if dir > 0 { (y0..=y1).collect() } else { (y0..=y1).rev().collect() };
        for &y in &rows {
            let src = y + 8 * dir;
            for x in x0..=x1 {
                let v = if (y0..=y1).contains(&src) { self.raw(x, src) } else { self.tbg };
                self.set_px(x, y, v);
            }
        }
    }

    // ------------------------------------------------------------------
    // Graphics text
    // ------------------------------------------------------------------

    /// Draw text with its top-left corner at `(x, y)`, in the graphics
    /// foreground colour and action, with a transparent background (as in
    /// `VDU 5` mode). `'\n'` starts a new line.
    pub fn text(&mut self, x: impl Coord, y: impl Coord, s: &str) -> &mut Self {
        self.text_scaled(x, y, s, 1, 1)
    }

    /// Draw text magnified: each font pixel becomes `sx` × `sy` screen
    /// pixels.
    pub fn text_scaled(&mut self, x: impl Coord, y: impl Coord, s: &str, sx: u32, sy: u32) -> &mut Self {
        let (sx, sy) = (sx.max(1) as i32, sy.max(1) as i32);
        let (ax, ay) = self.abs(x.f(), y.f());
        let (px0, py0) = self.px_of(ax, ay);
        let (mut px, mut py) = (px0, py0);
        for c in s.chars() {
            if c == '\n' {
                px = px0;
                py += 8 * sy;
                continue;
            }
            let glyph = *self.font.glyph(char_code(c));
            for (r, bits) in glyph.iter().enumerate() {
                for col in 0..8 {
                    if bits & (0x80 >> col) != 0 {
                        let bx = px + col * sx;
                        let by = py + r as i32 * sy;
                        for yy in 0..sy {
                            for xx in 0..sx {
                                self.put(bx + xx, by + yy, Ink::Fg);
                            }
                        }
                    }
                }
            }
            px += 8 * sx;
        }
        let (cx, cy) = self.centre_abs(px, py);
        let (xu, yu) = self.units();
        self.push_point(cx - xu / 2.0, cy + yu / 2.0);
        self
    }

    /// Draw text horizontally centred on `cx`, top edge at `y`.
    pub fn text_centred(&mut self, cx: impl Coord, y: impl Coord, s: &str, sx: u32, sy: u32) -> &mut Self {
        let (w, _) = self.text_size(s, sx, sy);
        self.text_scaled(cx.f() - w / 2.0, y, s, sx, sy)
    }

    /// The logical width and height text would occupy.
    pub fn text_size(&self, s: &str, sx: u32, sy: u32) -> (f64, f64) {
        let (xu, yu) = self.units();
        let lines: Vec<&str> = s.split('\n').collect();
        let cols = lines.iter().map(|l| l.chars().count()).max().unwrap_or(0);
        (
            cols as f64 * 8.0 * sx.max(1) as f64 * xu,
            lines.len() as f64 * 8.0 * sy.max(1) as f64 * yu,
        )
    }
}

/// BBC BASIC's `VDU` statement as a macro: values are sent as bytes, and a
/// value followed by `;` is sent as a 16-bit little-endian word.
///
/// ```
/// use pixel_art::{vdu, Screen};
/// let mut s = Screen::new(1);
/// vdu!(s => 19, 1, 2, 0, 0, 0);     // VDU 19,1,2,0,0,0
/// vdu!(s => 25, 4, 100; 200;);      // VDU 25,4,100;200;  (MOVE 100,200)
/// vdu!(s => 25, 85, 640; 900;);     // triangle fill
/// ```
#[macro_export]
macro_rules! vdu {
    ($s:expr => $($rest:tt)*) => {{
        let mut __bytes: ::std::vec::Vec<u8> = ::std::vec::Vec::new();
        $crate::__vdu_bytes!(__bytes; $($rest)*);
        $s.vdu(&__bytes)
    }};
}

#[doc(hidden)]
#[macro_export]
macro_rules! __vdu_bytes {
    ($b:ident;) => {};
    ($b:ident; $e:expr ; $($rest:tt)*) => {
        { let __w = (($e) as i64 as i32) as u16; $b.push(__w as u8); $b.push((__w >> 8) as u8); }
        $crate::__vdu_bytes!($b; $($rest)*);
    };
    ($b:ident; $e:expr , $($rest:tt)*) => {
        $b.push((($e) as i64) as u8);
        $crate::__vdu_bytes!($b; $($rest)*);
    };
    ($b:ident; $e:expr) => {
        $b.push((($e) as i64) as u8);
    };
}
