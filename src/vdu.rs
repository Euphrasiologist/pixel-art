//! The VDU driver: the BBC Micro's byte-stream interface to the screen,
//! and text output.
//!
//! On a BBC Micro everything that reaches the screen passes through one
//! operating-system routine, the *VDU driver*. It reads a stream of bytes:
//!
//! * **Printable bytes** (32–126 and 128–255) draw that character.
//! * **Control codes** (0–31 and 127) change some state or draw graphics.
//!   Many take a fixed number of *parameter bytes*, which follow the code.
//!
//! BBC BASIC's text and graphics statements are thin wrappers that send
//! these bytes: `PRINT "HI";` sends 72, 73; `COLOUR 1` sends `VDU 17,1`;
//! `GCOL 0,3` sends `VDU 18,0,3`; `PLOT 85,640,512` sends
//! `VDU 25,85,640;512;`. BASIC's `VDU` statement sends any bytes you like.
//!
//! This module gives [`Screen`] the same driver, so byte sequences copied
//! from BBC programs (or BBC Micro Bot posts) work unchanged:
//!
//! * [`Screen::vdu`]: send raw bytes, like BASIC's `VDU` statement.
//! * [`vdu!`](crate::vdu!): BASIC's `VDU` statement as a macro, including
//!   the `;` suffix that sends a 16-bit word.
//! * [`Screen::print`]: send a string, like `PRINT` (control characters in
//!   it act as VDU codes).
//! * [`Screen::vdu4`] and [`Screen::vdu5`]: print at the text cursor or at
//!   the graphics cursor.
//! * [`Screen::tab`] and [`Screen::text_cursor`]: BASIC's `PRINT TAB(x,y)`
//!   and `POS`/`VPOS`.
//! * [`Screen::text`], [`Screen::text_scaled`], [`Screen::text_centred`]
//!   and [`Screen::text_size`]: draw text at any logical point, magnified
//!   if you like, without going through the byte stream.
//!
//! # How bytes are parsed
//!
//! The driver is a small state machine whose state lives in the
//! [`Screen`]:
//!
//! 1. With no command pending, a control code that takes parameters (see
//!    the *Bytes* column below) becomes the pending command, a control code
//!    that takes none acts at once, and any other byte prints a character.
//! 2. While a command is pending, **every** byte is taken as its next
//!    parameter, even a control code or a printable character. When the
//!    last parameter arrives, the command acts.
//!
//! So one command may be split across several [`Screen::vdu`] or
//! [`Screen::print`] calls, and a command sent with too few parameters
//! swallows whatever bytes come next. [`Screen::set_mode`] throws away a
//! half-received command.
//!
//! **Bytes and words.** Most parameters are single bytes (0–255).
//! Coordinates are 16-bit *words*: two bytes, low byte first
//! (little-endian), read as a signed number from −32768 to 32767. In BBC
//! BASIC a value followed by `;` is sent as a word, so `VDU 25,4,1280;-8;`
//! sends the bytes 25, 4, 0, 5, 248, 255 (1280 = &0500 and −8 = &FFF8).
//! The [`vdu!`](crate::vdu!) macro uses the same `;` syntax.
//!
//! # VDU codes
//!
//! *Bytes* is the number of parameter bytes after the code; a *word* is a
//! 16-bit little-endian pair. Links go to the method that does the work.
//! See [Details](#details) below for exactly what each code does.
//!
//! | Code | BBC BASIC         | Bytes | Parameters   | In this crate                          |
//! |-----:|-------------------|------:|--------------|----------------------------------------|
//! |    0 | `VDU 0`           |     0 |              | does nothing                           |
//! |    1 | `VDU 1,c`         |     1 | `c`          | byte for the printer: ignored          |
//! |    2 | `VDU 2`           |     0 |              | printer on: ignored                    |
//! |    3 | `VDU 3`           |     0 |              | printer off: ignored                   |
//! |    4 | `VDU 4`           |     0 |              | text at the text cursor ([`vdu4`])     |
//! |    5 | `VDU 5`           |     0 |              | text at the graphics cursor ([`vdu5`]) |
//! |    6 | `VDU 6`           |     0 |              | enable the driver (undoes `VDU 21`)    |
//! |    7 | `VDU 7`           |     0 |              | bell: ignored                          |
//! |    8 | `VDU 8`           |     0 |              | cursor back one character              |
//! |    9 | `VDU 9`           |     0 |              | cursor forward one character           |
//! |   10 | `VDU 10`          |     0 |              | cursor down one line (line feed)       |
//! |   11 | `VDU 11`          |     0 |              | cursor up one line                     |
//! |   12 | `CLS`             |     0 |              | clear the text window ([`cls`])        |
//! |   13 | `VDU 13`          |     0 |              | carriage return                        |
//! |   14 | `VDU 14`          |     0 |              | paged mode on: ignored                 |
//! |   15 | `VDU 15`          |     0 |              | paged mode off: ignored                |
//! |   16 | `CLG`             |     0 |              | clear the graphics window ([`clg`])    |
//! |   17 | `COLOUR c`        |     1 | `c`          | text colour ([`colour`])               |
//! |   18 | `GCOL a,c`        |     2 | `a`, `c`     | graphics action and colour ([`gcol`])  |
//! |   19 | `VDU 19,l,p,r,g,b`|     5 | `l p r g b`  | logical → physical colour ([`palette`])|
//! |   20 | `VDU 20`          |     0 |              | default colours ([`reset_palette`])    |
//! |   21 | `VDU 21`          |     0 |              | disable the driver until `VDU 6`       |
//! |   22 | `MODE m`          |     1 | `m`          | change mode ([`set_mode`])             |
//! |   23 | `VDU 23,n,…`      |     9 | `n`, 8 bytes | define a character, or a sub-command   |
//! |   24 | `VDU 24,l;b;r;t;` |     8 | 4 words      | graphics window ([`graphics_window`])  |
//! |   25 | `PLOT k,x,y`      |     5 | `k`, 2 words | plot ([`plot`])                        |
//! |   26 | `VDU 26`          |     0 |              | default windows ([`reset_windows`])    |
//! |   27 | `VDU 27`          |     0 |              | escape: does nothing                   |
//! |   28 | `VDU 28,l,b,r,t`  |     4 | 4 bytes      | text window ([`text_window`])          |
//! |   29 | `VDU 29,x;y;`     |     4 | 2 words      | graphics origin ([`origin`])           |
//! |   30 | `VDU 30`          |     0 |              | cursor home                            |
//! |   31 | `PRINT TAB(x,y)`  |     2 | `x`, `y`     | move the text cursor ([`tab`])         |
//! |  127 | `VDU 127`         |     0 |              | delete: back one, blank that cell      |
//!
//! ## Details
//!
//! Several codes act on the text cursor in VDU 4 mode (the default) and on
//! the graphics cursor in VDU 5 mode; see [VDU 4 and VDU 5](#vdu-4-and-vdu-5).
//! "One character" is one 8×8-pixel character cell.
//!
//! * **0, 2, 3, 7, 14, 15, 27**: accepted and ignored (there is no printer,
//!   no speaker and no paged scrolling). **1** also swallows its parameter.
//! * **4, 5**: choose VDU 4 or VDU 5 mode ([`Screen::vdu4`],
//!   [`Screen::vdu5`]). A mode change goes back to VDU 4.
//! * **21, 6**: `VDU 21` disables the driver. Later bytes are still parsed,
//!   so parameters are counted correctly, but nothing happens until a
//!   `VDU 6`. Methods you call directly (such as [`Screen::cls`]) still
//!   work. A mode change also re-enables the driver.
//! * **8** (back): VDU 4: left one column; from the text window's left edge,
//!   to its right edge one row up (scrolling the window down if already on
//!   the top row). VDU 5: graphics cursor 8 pixels left; no wrapping.
//! * **9** (forward): VDU 4: right one column; past the right edge, to the
//!   left edge one row down (scrolling the window up if already on the
//!   bottom row). VDU 5: graphics cursor 8 pixels right; if that passes the
//!   graphics window's right edge, back to its left edge and 8 pixels down.
//!   Printing a character moves the cursor on in the same way.
//! * **10** (line feed): VDU 4: down one row, scrolling the text window up
//!   if already on the bottom row. VDU 5: graphics cursor 8 pixels down; it
//!   never scrolls.
//! * **11** (up): VDU 4: up one row, scrolling the text window down if
//!   already on the top row. VDU 5: graphics cursor 8 pixels up.
//! * **12** (`CLS`): VDU 4: [`Screen::cls`]: fill the text window with the
//!   text background colour and home the text cursor. VDU 5:
//!   [`Screen::clg`], then move the graphics cursor to the centre of the
//!   graphics window's top-left pixel.
//! * **13** (carriage return): VDU 4: text cursor to the text window's left
//!   column. VDU 5: graphics cursor to the graphics window's left edge, at
//!   the same height.
//! * **16** (`CLG`): [`Screen::clg`]: fill the graphics window with the
//!   graphics background colour or pattern, using the background GCOL
//!   action. The graphics cursor does not move.
//! * **17** (`COLOUR c`): [`Screen::colour`]: `c` below 128 sets the text
//!   foreground colour, 128 and above sets the text background to `c − 128`.
//!   Colours wrap to the mode's number of colours.
//! * **18** (`GCOL a,c`): [`Screen::gcol`]: `c` below 128 sets the graphics
//!   foreground, 128 and above the background. `a` is the action: 0 set,
//!   1 OR, 2 AND, 3 EOR, 4 invert, 5 no change, 6 AND NOT, 7 OR NOT; add 16,
//!   32, 48 or 64 to paint with ECF pattern 1–4 instead of colour `c`.
//! * **19** (palette): `VDU 19,l,p,0,0,0` makes logical colour `l` show as
//!   physical colour `p` ([`Screen::palette`]; on BBC modes 0–7 are steady
//!   colours and 8–15 flash). `r`, `g` and `b` are ignored, except that if
//!   `p` is 16, `l` shows as the RGB colour (`r`, `g`, `b`) instead
//!   ([`Screen::palette_rgb`], the Archimedes form). Other values of `p`
//!   wrap round the mode's number of physical colours.
//! * **20**: [`Screen::reset_palette`]: the mode's default palette, and the
//!   default text and graphics colours with action 0. ECF patterns and the
//!   dot pattern are kept.
//! * **22** (`MODE m`): [`Screen::set_mode`] with BBC mode `m AND 7`, even
//!   on a screen made from a custom [`ModeSpec`](crate::ModeSpec). It clears
//!   the screen and resets colours, palette, windows, origin, cursors, ECF
//!   and dot patterns, and VDU 4/5; character definitions are kept. Modes 3
//!   and 6 get the pixels of modes 0 and 4. `MODE 7` (teletext) is ignored:
//!   use [`Teletext`](crate::teletext::Teletext) for that.
//! * **23**: see [VDU 23](#vdu-23) below.
//! * **24** (graphics window): `VDU 24,l;b;r;t;` is
//!   [`Screen::graphics_window`]: left, bottom, right and top edges in
//!   logical coordinates relative to the graphics origin, inclusive. The
//!   corners may come in either order; a window entirely off screen is
//!   ignored. All graphics are clipped to it.
//! * **25** (`PLOT k,x,y`): [`Screen::plot`] with `x` and `y` read as
//!   signed words. `MOVE x,y` is `VDU 25,4,x;y;` and `DRAW x,y` is
//!   `VDU 25,5,x;y;`. See [`plot`](crate::plot) for every value of `k`.
//! * **26**: [`Screen::reset_windows`]: text and graphics windows back to
//!   the whole screen, graphics origin to (0, 0), text cursor to the top
//!   left. The graphics cursor does not move.
//! * **28** (text window): `VDU 28,l,b,r,t` is [`Screen::text_window`]:
//!   left column, bottom row, right column and top row, in character cells
//!   counted from (0, 0) at the top left of the screen, inclusive. If
//!   `l ≤ r`, `t ≤ b` and the window fits on the screen, it is set and the
//!   text cursor moves to its top-left; otherwise the command is ignored.
//! * **29** (origin): `VDU 29,x;y;` is [`Screen::origin`]: later graphics
//!   coordinates are measured from logical point (`x`, `y`), which is
//!   absolute (not relative to the old origin).
//! * **30** (home): VDU 4: text cursor to the text window's top-left. VDU 5:
//!   graphics cursor to the graphics window's top-left corner.
//! * **31** (`TAB(x,y)`): [`Screen::tab`]: text cursor to column `x`, row
//!   `y` of the text window; ignored if that is outside the window.
//! * **127** (delete): moves back one character as code 8 does, then blanks
//!   that character. VDU 4: fills the cell with the text background colour.
//!   VDU 5: fills the 8×8 pixels whose top-left is at the graphics cursor
//!   with the graphics background (and its action), within the graphics
//!   window.
//!
//! # VDU 23
//!
//! `VDU 23` always takes 9 parameter bytes: a sub-code `n` and 8 data
//! bytes `b0`…`b7`. BASIC programs often write the data as four words, as
//! in `VDU 23,1,0;0;0;0;`.
//!
//! | `n`    | Data bytes              | Effect in this crate                               |
//! |--------|-------------------------|----------------------------------------------------|
//! | 0, 1   | any                     | ignored (BBC: 6845 CRTC register, cursor on/off)   |
//! | 2–5    | 8 rows of screen bytes  | define ECF pattern 1–4 (GXR); see below            |
//! | 6      | `b0`: dot pattern       | dotted-line pattern ([`set_dot_pattern`])          |
//! | 7–10   | any                     | ignored                                            |
//! | 11     | ignored                 | ECF patterns 1–4 back to the mode's defaults (GXR) |
//! | 12–15  | 8 logical colours       | simple ECF pattern 1–4: a 2×4 tile (GXR)           |
//! | 16–31  | any                     | ignored                                            |
//! | 32–255 | 8 rows, top row first   | redefine character `n` ([`define_char`])           |
//!
//! * **Characters** (`n` = 32–255): `b0` is the top row of the glyph, and in
//!   each byte bit 7 (&80) is the leftmost pixel; see [`font`](crate::font)
//!   for a worked example. `VDU 23,n,b0,…,b7` is the same as
//!   `define_char(n, [b0, …, b7])`. Every code from 32 to 255 can be
//!   redefined, and the new shape is used for everything printed afterwards.
//! * **ECF patterns** (`n` = 2–5): the Graphics Extension ROM's *extended
//!   colour fills*. Pattern 1–4 is what `GCOL 16,c` … `GCOL 64,c` (plus the
//!   action) paint with; see also [`Screen::set_ecf`] and
//!   [`Paint::Ecf`](crate::Paint::Ecf). The 8 bytes are rows, top first, in
//!   the screen-memory format of the current mode
//!   ([below](#pattern-bytes)), decoded when the command arrives.
//!   The tile repeats across the screen from its top-left pixel.
//! * **Dot pattern** (`n` = 6): `b0` is the pattern for dotted lines (PLOT
//!   codes 16–31 and 48–63): each set bit, most significant first, is a
//!   plotted pixel. The default is &AA (every other pixel). Restarts the
//!   pattern; `b1`–`b7` are ignored.
//! * **Default patterns** (`n` = 11): ECF patterns 1–4 return to the defaults
//!   for the mode's number of colours. The data bytes are ignored.
//! * **Simple ECF patterns** (`n` = 12–15): pattern `n − 11` becomes a tile 2
//!   pixels wide and 4 high whose rows are `b0 b1`, `b2 b3`, `b4 b5`,
//!   `b6 b7`. Each byte is a logical colour, wrapped to the mode's number of
//!   colours.
//!
//! ## Pattern bytes
//!
//! For `VDU 23,2`–`5`, each data byte is one row of the tile, top row first. How a byte splits
//! into pixels depends on the mode's number of colours, just as in BBC
//! screen memory. Pixel 0 is the leftmost; bits are numbered from 7 (&80)
//! down to 0 (&01), and colour bits are listed most significant first.
//!
//! | Colours (modes) | Pixels per byte | Tile | Pixel *i* takes its colour from        |
//! |-----------------|----------------:|------|----------------------------------------|
//! | 2 (0, 4)        |               8 | 8×8  | bit 7−*i*                              |
//! | 4 (1, 5)        |               4 | 4×8  | bits 7−*i*, 3−*i*                      |
//! | 16 (2)          |               2 | 2×8  | pixel 0: bits 7,5,3,1; pixel 1: 6,4,2,0|
//! | any other       |               1 | 1×8  | the whole byte                         |
//!
//! Colours are wrapped to the mode's number of colours. Some examples:
//!
//! | Byte | MODE 0, 4       | MODE 1, 5 | MODE 2 |
//! |------|-----------------|-----------|--------|
//! | &AA  | 1 0 1 0 1 0 1 0 | 3 0 3 0   | 15 0   |
//! | &F0  | 1 1 1 1 0 0 0 0 | 2 2 2 2   | 12 12  |
//! | &0F  | 0 0 0 0 1 1 1 1 | 1 1 1 1   | 3 3    |
//! | &A5  | 1 0 1 0 0 1 0 1 | 2 1 2 1   | 12 3   |
//! | &03  | 0 0 0 0 0 0 1 1 | 0 0 1 1   | 1 1    |
//!
//! ```
//! use pixel_art::{vdu, Screen};
//! let mut s = Screen::new(1);
//! // ECF pattern 1: rows of &A5 (colours 2 1 2 1) and &5A (1 2 1 2): a checkerboard.
//! vdu!(s => 23, 2, 0xA5, 0x5A, 0xA5, 0x5A, 0xA5, 0x5A, 0xA5, 0x5A);
//! vdu!(s => 18, 16, 0);                          // GCOL 16,0: paint with pattern 1
//! vdu!(s => 25, 4, 0; 0;  25, 101, 1279; 1023;); // MOVE 0,0: PLOT 101 (rectangle)
//! assert_eq!(s.get_px(0, 0), Some(2));           // top-left pixel
//! assert_eq!(s.get_px(1, 0), Some(1));
//! assert_eq!(s.get_px(0, 1), Some(1));
//! ```
//!
//! # Text
//!
//! Characters are drawn from the screen's 8×8 font; see [`font`](crate::font)
//! for the glyph format. The default font has printable ASCII for codes
//! 32–126, and codes 128–255 are blank until you define them with `VDU 23`
//! or [`Screen::define_char`]. A character covers 8×8 *pixels*, so its size
//! in logical units depends on the mode: 16×32 in MODE 0, 32×32 in MODEs 1
//! and 4, 64×32 in MODEs 2 and 5 (in general 8 × `x_units` by 8 ×
//! `y_units`). The BBC modes have 80, 40 or 20 columns of 32 rows.
//!
//! ## From `char` to byte
//!
//! [`Screen::print`] and the `text` methods turn each Rust `char` into a
//! character code:
//!
//! | `char`                       | Code           | Example                               |
//! |------------------------------|----------------|---------------------------------------|
//! | `'£'` (U+00A3)               | 96             | the BBC keeps its £ sign at 96        |
//! | any other up to U+00FF       | the same value | `'A'` → 65, `'\u{F0}'` → 240          |
//! | anything above U+00FF        | 63             | `'€'` → `?`                           |
//!
//! So `'\u{80}'` to `'\u{FF}'` print user-defined characters 128–255. In
//! [`Screen::print`], `'\n'` sends 10 then 13 (line feed, carriage return),
//! and other characters below U+0020, and U+007F, act as VDU control codes.
//! The `text` methods treat only `'\n'` specially and draw every other code
//! as a glyph.
//!
//! The default font draws code 96 as a £ sign, as on the BBC:
//!
//! ```
//! use pixel_art::Screen;
//! let mut s = Screen::new(1);
//! s.print("£5");
//! assert_eq!(s.get_px(1, 3), Some(3)); // row 3 of the £ glyph is .#####..
//! assert_eq!(s.text_cursor(), (2, 0));
//! ```
//!
//! ## VDU 4 and VDU 5
//!
//! Printed characters, and the cursor codes 8–13, 30 and 127, work in one
//! of two ways:
//!
//! * **VDU 4** ([`Screen::vdu4`], the default): the character goes in the
//!   character cell at the text cursor, on a fixed grid of 8×8-pixel cells
//!   inside the text window ([`Screen::text_window`]). Its set pixels take
//!   the text foreground colour and the rest of the cell the text
//!   background ([`Screen::colour`]); the graphics window, origin and GCOL
//!   action do not apply. The cursor then moves right; past the window's
//!   right edge it goes to the start of the next row, and from the bottom
//!   row the window scrolls up.
//! * **VDU 5** ([`Screen::vdu5`]): the character is drawn with its top-left
//!   pixel at the graphics cursor (the pixel containing the cursor point),
//!   so it can go anywhere. Its set pixels are plotted like graphics, in the
//!   graphics foreground colour or pattern with the foreground GCOL action,
//!   clipped to the graphics window; its other pixels are left alone (a
//!   transparent background). The cursor then moves 8 pixels right; past
//!   the graphics window's right edge it returns to the left edge 8 pixels
//!   lower. VDU 5 text never scrolls. This is how BBC programs label
//!   graphics.
//!
//! [`Screen::text`] and friends draw like VDU 5 at any point you give,
//! whichever mode is set.
//!
//! [`vdu4`]: Screen::vdu4
//! [`vdu5`]: Screen::vdu5
//! [`cls`]: Screen::cls
//! [`clg`]: Screen::clg
//! [`colour`]: Screen::colour
//! [`gcol`]: Screen::gcol
//! [`palette`]: Screen::palette
//! [`reset_palette`]: Screen::reset_palette
//! [`set_mode`]: Screen::set_mode
//! [`graphics_window`]: Screen::graphics_window
//! [`plot`]: Screen::plot
//! [`reset_windows`]: Screen::reset_windows
//! [`text_window`]: Screen::text_window
//! [`origin`]: Screen::origin
//! [`tab`]: Screen::tab
//! [`set_dot_pattern`]: Screen::set_dot_pattern
//! [`define_char`]: Screen::define_char

use crate::colour::Rgb;
use crate::pattern::Pattern;
use crate::screen::{Coord, Ink, Screen};

/// How many parameter bytes follow VDU code `code` before it can act.
///
/// 1 for 1, 17 and 22; 2 for 18 and 31; 4 for 28 and 29; 5 for 19 and 25;
/// 8 for 24; 9 for 23; 0 for every other byte (other control codes act at
/// once, and printable bytes are characters).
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

/// A 16-bit VDU parameter word from its two bytes (low byte first), read
/// as signed (−32768..=32767), as an `f64` coordinate.
fn word(lo: u8, hi: u8) -> f64 {
    i16::from_le_bytes([lo, hi]) as f64
}

/// The character code (font index / VDU byte) for a Rust `char`.
///
/// * `'£'` → 96, where the BBC keeps its pound sign.
/// * Any other `char` up to U+00FF → its own value (Latin-1), so control
///   characters become VDU control codes and `'\u{80}'`–`'\u{FF}'` are the
///   user-defined characters 128–255.
/// * Anything above U+00FF → `b'?'` (63).
///
/// Used by [`Screen::print`], the `text` methods and the teletext module.
pub(crate) fn char_code(c: char) -> u8 {
    match c {
        '£' => 96,
        c if (c as u32) < 256 => c as u32 as u8,
        _ => b'?',
    }
}

impl Screen {
    /// Send bytes to the VDU driver, exactly like BBC BASIC's `VDU`
    /// statement.
    ///
    /// Each byte is a character to print, a control code, or a parameter of
    /// the control code before it. A command may be split across calls: the
    /// screen remembers how many parameter bytes it is still waiting for,
    /// and takes the next bytes as those parameters whatever they are.
    /// Coordinates are 16-bit words sent low byte first and read as signed,
    /// so 1280 is `0, 5` and −1 is `255, 255`; the [`vdu!`](crate::vdu!)
    /// macro builds these for you from BASIC's `;` syntax. While `VDU 21`
    /// has disabled the driver, everything but `VDU 6` is parsed and ignored.
    ///
    /// | Code      | Bytes | Meaning                                              |
    /// |----------:|------:|------------------------------------------------------|
    /// |         0 |     0 | nothing                                              |
    /// |         1 |     1 | next byte to the printer (ignored)                   |
    /// |      2, 3 |     0 | printer on, off (ignored)                            |
    /// |         4 |     0 | `VDU 4`: text at the text cursor ([`vdu4`])          |
    /// |         5 |     0 | `VDU 5`: text at the graphics cursor ([`vdu5`])      |
    /// |         6 |     0 | enable the driver after `VDU 21`                     |
    /// |         7 |     0 | bell (ignored)                                       |
    /// |      8–11 |     0 | cursor left, right, down, up one character           |
    /// |        12 |     0 | `CLS` ([`cls`]); in VDU 5 mode `CLG` and home        |
    /// |        13 |     0 | carriage return                                      |
    /// |    14, 15 |     0 | paged mode on, off (ignored)                         |
    /// |        16 |     0 | `CLG` ([`clg`])                                      |
    /// |        17 |     1 | `COLOUR c` ([`colour`])                              |
    /// |        18 |     2 | `GCOL a,c` ([`gcol`])                                |
    /// |        19 |     5 | palette `l,p,0,0,0` or `l,16,r,g,b` ([`palette`])    |
    /// |        20 |     0 | default palette and colours ([`reset_palette`])      |
    /// |        21 |     0 | disable the driver until `VDU 6`                     |
    /// |        22 |     1 | `MODE m` ([`set_mode`]; 7 is ignored)                |
    /// |        23 |     9 | `n`, 8 bytes: define character `n` or sub-command    |
    /// |        24 |     8 | graphics window `l;b;r;t;` ([`graphics_window`])     |
    /// |        25 |     5 | `PLOT k,x;y;`: `k`, then two words ([`plot`])        |
    /// |        26 |     0 | default windows and origin ([`reset_windows`])       |
    /// |        27 |     0 | nothing                                              |
    /// |        28 |     4 | text window `l,b,r,t` in cells ([`text_window`])     |
    /// |        29 |     4 | graphics origin `x;y;` ([`origin`])                  |
    /// |        30 |     0 | cursor home                                          |
    /// |        31 |     2 | `TAB(x,y)` ([`tab`])                                 |
    /// |       127 |     0 | delete the character before the cursor               |
    /// | 32–126, 128–255 | 0 | print that character                               |
    ///
    /// `VDU 23,n` sub-codes: 2–5 define ECF pattern 1–4 from screen bytes, 6
    /// sets the dot pattern, 11 restores the default ECF patterns, 12–15
    /// define a simple 2×4 ECF pattern of colours, and 32–255 define a
    /// character; the rest are ignored. The [module docs](mod@crate::vdu) have
    /// the full details of every code.
    ///
    /// # BBC BASIC
    ///
    /// `VDU 19,1,4,0,0,0` is `s.vdu(&[19, 1, 4, 0, 0, 0])`, and
    /// `VDU 25,4,100;200;` is `s.vdu(&[25, 4, 100, 0, 200, 0])`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.vdu(&[19, 1, 4, 0, 0, 0]);          // VDU 19,1,4,0,0,0: logical 1 shows as blue
    /// s.vdu(&[18, 0, 1]);                   // GCOL 0,1
    /// s.vdu(&[25, 4, 100, 0, 244, 1]);      // MOVE 100,500  (500 = 1 × 256 + 244)
    /// s.vdu(&[25, 5, 76, 4, 244, 1]);       // DRAW 1100,500 (1100 = 4 × 256 + 76)
    /// assert_eq!(s.pixel_at(640, 500), Some(1));
    ///
    /// // One command split across three calls: VDU 31,5,3 = PRINT TAB(5,3);
    /// s.vdu(&[31]).vdu(&[5]).vdu(&[3]);
    /// assert_eq!(s.text_cursor(), (5, 3));
    /// ```
    ///
    /// [`vdu4`]: Screen::vdu4
    /// [`vdu5`]: Screen::vdu5
    /// [`cls`]: Screen::cls
    /// [`clg`]: Screen::clg
    /// [`colour`]: Screen::colour
    /// [`gcol`]: Screen::gcol
    /// [`palette`]: Screen::palette
    /// [`reset_palette`]: Screen::reset_palette
    /// [`set_mode`]: Screen::set_mode
    /// [`graphics_window`]: Screen::graphics_window
    /// [`plot`]: Screen::plot
    /// [`reset_windows`]: Screen::reset_windows
    /// [`text_window`]: Screen::text_window
    /// [`origin`]: Screen::origin
    /// [`tab`]: Screen::tab
    pub fn vdu(&mut self, bytes: &[u8]) -> &mut Self {
        for &b in bytes {
            self.vdu_byte(b);
        }
        self
    }

    /// Print a string through the VDU driver, like BBC BASIC's `PRINT`
    /// (with no automatic new line at the end).
    ///
    /// Each `char` is sent to [`vdu`](Screen::vdu) as one byte:
    ///
    /// * `'\n'` sends 10 then 13 (line feed, carriage return): a new line.
    /// * `'£'` sends 96, the BBC's code for £, which the default font draws
    ///   as a £ sign. (A backquote is also 96, so it prints as £ too.)
    /// * Any other `char` up to U+00FF sends its own value. So `'\u{80}'` to
    ///   `'\u{FF}'` print user-defined characters 128–255, and control
    ///   characters (U+0000–U+001F and U+007F) act as VDU codes, taking any
    ///   parameters from the characters that follow.
    /// * Anything above U+00FF sends `?`.
    ///
    /// Where the text goes depends on the VDU 4/5 setting. After
    /// [`vdu4`](Screen::vdu4) (the default) it goes at the text cursor in the
    /// text colours, wrapping and scrolling within the text window; after
    /// [`vdu5`](Screen::vdu5) it is drawn at the graphics cursor in the
    /// graphics colour and action with a transparent background. Nothing
    /// is printed while `VDU 21` has disabled the driver.
    ///
    /// # BBC BASIC
    ///
    /// `PRINT "HI";` is `s.print("HI")`, `PRINT "HI"` is `s.print("HI\n")`,
    /// and `PRINT TAB(5,3);"HI";` is `s.tab(5, 3).print("HI")`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);                  // MODE 1: 40 × 32 characters
    /// s.print("HELLO\nWORLD");
    /// assert_eq!(s.text_cursor(), (5, 1));         // just after "WORLD" on row 1
    ///
    /// // Control characters are VDU codes: 17,1 is COLOUR 1.
    /// s.print("\n\x11\x01A");
    /// // 'A' is in the cell at column 0, row 2 (pixels 0–7, 16–23);
    /// // the glyph's row 1 is .##..##., so pixel (1, 17) is in colour 1.
    /// assert_eq!(s.get_px(1, 17), Some(1));
    /// ```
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
    ///
    /// Characters then go into the character cell at the text cursor, on the
    /// grid of 8×8-pixel cells, in the text foreground and background colours
    /// set by [`colour`](Screen::colour). The graphics window, origin and GCOL
    /// action do not apply. The cursor wraps at the edges of the text window
    /// ([`text_window`](Screen::text_window)), and the window scrolls up when
    /// the cursor runs off its bottom row. The cursor codes (8–11, 13, 30,
    /// 127) and `VDU 12` act on the text cursor and text window. See
    /// [VDU 4 and VDU 5](mod@crate::vdu#vdu-4-and-vdu-5).
    ///
    /// # BBC BASIC
    ///
    /// `VDU 4`, which is also `s.vdu(&[4])`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.vdu5().vdu4().tab(2, 1).print("X");
    /// assert_eq!(s.text_cursor(), (3, 1));
    /// ```
    pub fn vdu4(&mut self) -> &mut Self {
        self.vdu5 = false;
        self
    }

    /// `VDU 5`: print text at the graphics cursor, drawn in the graphics
    /// foreground colour and action with a transparent background.
    ///
    /// Each character is drawn with its top-left pixel at the graphics
    /// cursor (the pixel containing the cursor point), so text can go
    /// anywhere, not just on the character grid. Its set pixels are plotted
    /// with the graphics foreground colour or pattern and the foreground GCOL
    /// action, clipped to the graphics window; its clear pixels are left
    /// alone. After each character the cursor moves 8 pixels right, and past
    /// the graphics window's right edge returns to the left edge 8 pixels
    /// lower. This moves the cursor point in place: the earlier points that
    /// [`plot`](Screen::plot) remembers are not changed. VDU 5 text never
    /// scrolls. The cursor codes (8–11, 13, 30, 127) and `VDU 12` act on the
    /// graphics cursor and graphics window.
    ///
    /// The setting lasts until [`vdu4`](Screen::vdu4), `VDU 4` or a mode
    /// change. See [VDU 4 and VDU 5](mod@crate::vdu#vdu-4-and-vdu-5).
    ///
    /// # BBC BASIC
    ///
    /// `VDU 5`, which is also `s.vdu(&[5])`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);                  // MODE 1: a character is 32×32 units
    /// s.vdu5().gcol(0, 2).move_to(0, 1023).print("A");
    /// assert_eq!(s.get_px(1, 1), Some(2));         // the glyph's row 1 is .##..##.
    /// assert_eq!(s.get_px(0, 1), Some(0));         // background left untouched
    /// assert_eq!(s.cursor(), (32.0, 1023.0));      // moved one character right
    /// ```
    pub fn vdu5(&mut self) -> &mut Self {
        self.vdu5 = true;
        self
    }

    /// `PRINT TAB(x, y)` / `VDU 31,x,y`: move the text cursor within the
    /// text window.
    ///
    /// # Arguments
    ///
    /// * `x`: column, counted from 0 at the text window's left edge.
    /// * `y`: row, counted from 0 at the text window's top edge.
    ///
    /// If that position is outside the text window the cursor does not move.
    /// Only the text cursor moves, even in VDU 5 mode.
    ///
    /// # BBC BASIC
    ///
    /// `PRINT TAB(x,y);` or `VDU 31,x,y`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.text_window(10, 20, 30, 5);    // columns 10–30, rows 5–20
    /// s.tab(2, 3);
    /// assert_eq!(s.text_cursor(), (2, 3));
    /// s.tab(25, 0);                    // column 35 is outside the window
    /// assert_eq!(s.text_cursor(), (2, 3));
    /// ```
    pub fn tab(&mut self, x: u8, y: u8) -> &mut Self {
        let (l, t, r, b) = self.twin;
        let (cx, cy) = (l + x as i32, t + y as i32);
        if cx <= r && cy <= b {
            self.tcur = (cx, cy);
        }
        self
    }

    /// The text cursor position as (column, row) within the text window,
    /// counted from (0, 0) at its top-left: BBC BASIC's `POS` and `VPOS`.
    ///
    /// The text cursor is where the next character goes in VDU 4 mode. It is
    /// moved by printing, [`tab`](Screen::tab), the cursor codes and
    /// [`cls`](Screen::cls); [`text_window`](Screen::text_window) and
    /// [`reset_windows`](Screen::reset_windows) put it at the window's
    /// top-left.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// assert_eq!(s.text_cursor(), (0, 0));
    /// s.print("ABC");
    /// assert_eq!(s.text_cursor(), (3, 0));
    /// ```
    pub fn text_cursor(&self) -> (i32, i32) {
        (self.tcur.0 - self.twin.0, self.tcur.1 - self.twin.1)
    }

    /// Feed one byte to the driver: either the next parameter of the
    /// pending command (running it once complete) or the start of a new
    /// command or character.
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

    /// Carry out VDU code `code` with its complete parameter bytes `p`
    /// (empty for codes without parameters, and for characters).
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

    /// `VDU 23`: `p[0]` is the sub-code, `p[1..9]` the 8 data bytes.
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
    ///
    /// Each byte is a row, top first. With 2 colours a byte holds 8 pixels
    /// (bit 7 leftmost), with 4 colours 4 pixels (pixel `i` = bits `7-i`,
    /// `3-i`), with 16 colours 2 pixels (bits 7,5,3,1 and 6,4,2,0); for any
    /// other colour count each byte is one pixel's colour. The tile is
    /// (pixels per byte) × 8, colours wrapped to the mode.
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

    /// Print character `code` at the text cursor (VDU 4: text colours, whole
    /// cell) or at the graphics cursor (VDU 5: graphics foreground and
    /// action, transparent), then advance the cursor.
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

    /// `VDU 127`: move back one character and blank it (text background in
    /// VDU 4, graphics background in VDU 5).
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

    /// The size of one 8×8-pixel character cell in logical units.
    fn char_step(&self) -> (f64, f64) {
        let (xu, yu) = self.units();
        (8.0 * xu, 8.0 * yu)
    }

    /// `VDU 9`: forward one character, wrapping to the next line (and
    /// scrolling the text window in VDU 4 mode).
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

    /// `VDU 8`: back one character (VDU 4 wraps to the previous line).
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

    /// `VDU 10`: down one line, scrolling the text window up at the bottom
    /// in VDU 4 mode.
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

    /// `VDU 11`: up one line, scrolling the text window down at the top in
    /// VDU 4 mode.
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
    /// The line uncovered is filled with the text background colour.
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
    ///
    /// This draws directly, without the VDU byte stream, so it works whatever
    /// the VDU 4/5 setting and even while `VDU 21` has disabled the driver.
    ///
    /// # Arguments
    ///
    /// * `x`, `y`: logical coordinates, relative to the graphics origin. The
    ///   pixel containing this point becomes the top-left pixel of the first
    ///   character.
    /// * `s`: the text. `'\n'` starts a new line 8 pixels lower, back at `x`.
    ///   Other characters become character codes as in
    ///   [`print`](Screen::print) (`'£'` → 96, U+0080–U+00FF → user-defined
    ///   characters 128–255, anything above U+00FF → `?`), but control
    ///   characters are drawn as glyphs rather than obeyed (codes 0–31 are
    ///   blank unless defined with [`define_char`](Screen::define_char)).
    ///
    /// Each character is 8×8 pixels (32×32 logical units in MODE 1). Its set
    /// pixels are plotted with the graphics foreground colour or pattern and
    /// action, clipped to the graphics window; its clear pixels are left
    /// alone. Afterwards the graphics cursor moves (like a `MOVE`, adding to
    /// the point history) to the top-left corner of where the next character
    /// would go on the last line.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 2).text(0, 1023, "HI");    // top-left at the screen's top-left
    /// assert_eq!(s.get_px(1, 0), Some(2)); // the top row of 'H' is .##..##.
    /// assert_eq!(s.get_px(0, 0), Some(0)); // transparent background
    /// ```
    pub fn text(&mut self, x: impl Coord, y: impl Coord, s: &str) -> &mut Self {
        self.text_scaled(x, y, s, 1, 1)
    }

    /// Draw text magnified: each font pixel becomes `sx` × `sy` screen
    /// pixels.
    ///
    /// Otherwise exactly like [`text`](Screen::text), which is
    /// `text_scaled(x, y, s, 1, 1)`: top-left at (`x`, `y`), graphics
    /// foreground colour and action, transparent background, clipped to the
    /// graphics window, and the graphics cursor left where the next
    /// character would go.
    ///
    /// # Arguments
    ///
    /// * `x`, `y`: top-left corner, in logical coordinates relative to the
    ///   graphics origin.
    /// * `s`: the text; `'\n'` starts a new line `8 * sy` pixels lower.
    /// * `sx`, `sy`: horizontal and vertical magnification in whole pixels
    ///   (0 counts as 1). Each character advances `8 * sx` pixels.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 3).text_scaled(0, 1023, "H", 2, 3); // a 16×24-pixel 'H'
    /// // The top row of 'H' is .##..##.; doubled, pixels 2–5 and 10–13 are set.
    /// assert_eq!(s.get_px(1, 0), Some(0));
    /// assert_eq!(s.get_px(2, 0), Some(3));
    /// assert_eq!(s.get_px(2, 2), Some(3));          // rows 0–2 all repeat font row 0
    /// ```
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
        // Leave the cursor at the top-left of the next character cell: the
        // left edge of pixel `px`, and the highest logical y still inside
        // pixel row `py` (its top edge belongs to the row above).
        let (cx, cy) = self.centre_abs(px, py);
        let (xu, yu) = self.units();
        self.push_point(cx - xu / 2.0, cy + yu / 2.0 - 1f64.min(yu / 2.0));
        self
    }

    /// Draw text horizontally centred on `cx`, top edge at `y`.
    ///
    /// The width is that of the longest line, from
    /// [`text_size`](Screen::text_size); the text is drawn with
    /// [`text_scaled`](Screen::text_scaled) starting half that width left of
    /// `cx`. Every line starts at that same x, so the lines of a multi-line
    /// string are left-aligned within the centred block.
    ///
    /// # Arguments
    ///
    /// * `cx`: logical x of the centre line, relative to the graphics origin.
    /// * `y`: logical y of the top edge.
    /// * `s`, `sx`, `sy`: the text and magnification, as for
    ///   [`text_scaled`](Screen::text_scaled).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 1).text_centred(640, 1023, "AB", 1, 1); // 64 units wide: starts at x = 608
    /// assert_eq!(s.to_pixel(608, 1023), (152, 0));
    /// // The top row of 'A' is ..####.., so pixels 154–157 are set.
    /// assert_eq!(s.get_px(153, 0), Some(0));
    /// assert_eq!(s.get_px(154, 0), Some(1));
    /// ```
    pub fn text_centred(&mut self, cx: impl Coord, y: impl Coord, s: &str, sx: u32, sy: u32) -> &mut Self {
        let (w, _) = self.text_size(s, sx, sy);
        self.text_scaled(cx.f() - w / 2.0, y, s, sx, sy)
    }

    /// The logical width and height text would occupy when drawn with
    /// [`text_scaled`](Screen::text_scaled) at magnification `sx` × `sy`.
    ///
    /// Width = characters in the longest line × 8 × `sx` × the mode's logical
    /// units per pixel across; height = number of lines × 8 × `sy` × units
    /// per pixel down. Lines are separated by `'\n'`, characters are counted
    /// as Rust `char`s, and `sx` or `sy` of 0 counts as 1. Nothing is drawn.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::Screen;
    /// let s = Screen::new(1);                                // 4 × 4 units per pixel
    /// assert_eq!(s.text_size("HELLO", 1, 1), (160.0, 32.0));  // 5 × 8 pixels × 4
    /// assert_eq!(s.text_size("HELLO\nAB", 2, 1), (320.0, 64.0));
    /// ```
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
/// ```text
/// vdu!(screen => value, value, value; value; ...)
/// ```
///
/// * `screen` is a `Screen` variable (declared `mut`) or a `&mut Screen`.
///   The bytes are sent with [`Screen::vdu`], and the macro's value is the
///   `&mut Screen` that returns, so you can chain more calls.
/// * A value followed by `,`, or the last value with nothing after it, is
///   sent as **one byte**: its low 8 bits (`256` sends 0, `-1` sends 255).
/// * A value followed by `;` is sent as a **16-bit word**: two bytes, low
///   byte first, from its low 16 bits (`1280;` sends 0, 5 and `-1;` sends
///   255, 255). This is exactly what `;` means in BBC BASIC, and is how
///   coordinates are sent.
/// * A value can be any Rust expression that casts with `as i64`: an
///   integer, a float (truncated towards zero), a `bool` or a `char`.
/// * A trailing `,` is allowed, and one call can hold several commands.
///
/// So BASIC's `VDU 25,4,100;200;` is `vdu!(s => 25, 4, 100; 200;)`, which
/// sends the six bytes 25, 4, 100, 0, 200, 0.
///
/// # VDU codes
///
/// | Code   | Bytes sent after the code    | BBC BASIC / meaning                       |
/// |-------:|------------------------------|-------------------------------------------|
/// | 0      |                              | nothing                                   |
/// | 1      | `c`                          | byte for the printer (ignored)            |
/// | 2, 3   |                              | printer on, off (ignored)                 |
/// | 4      |                              | `VDU 4`: text at the text cursor          |
/// | 5      |                              | `VDU 5`: text at the graphics cursor      |
/// | 6      |                              | enable the driver after `VDU 21`          |
/// | 7      |                              | bell (ignored)                            |
/// | 8–11   |                              | cursor left, right, down, up              |
/// | 12     |                              | `CLS` (in VDU 5 mode, `CLG` and home)     |
/// | 13     |                              | carriage return                           |
/// | 14, 15 |                              | paged mode on, off (ignored)              |
/// | 16     |                              | `CLG`                                     |
/// | 17     | `c`                          | `COLOUR c`                                |
/// | 18     | `a, c`                       | `GCOL a,c`                                |
/// | 19     | `l, p, 0, 0, 0`              | logical colour `l` shows as physical `p`  |
/// | 19     | `l, 16, r, g, b`             | logical colour `l` shows as RGB           |
/// | 20     |                              | default palette and colours               |
/// | 21     |                              | disable the driver until `VDU 6`          |
/// | 22     | `m`                          | `MODE m` (7 is ignored)                   |
/// | 23     | `n, b0, b1, …, b7`           | define character `n`, or a sub-command    |
/// | 24     | `l; b; r; t;`                | graphics window                           |
/// | 25     | `k, x; y;`                   | `PLOT k,x,y`                              |
/// | 26     |                              | default windows and origin                |
/// | 27     |                              | nothing                                   |
/// | 28     | `l, b, r, t`                 | text window, in character cells           |
/// | 29     | `x; y;`                      | graphics origin                           |
/// | 30     |                              | cursor home                               |
/// | 31     | `x, y`                       | `PRINT TAB(x,y)`                          |
/// | 127    |                              | delete the character before the cursor    |
///
/// Any other byte prints that character. See the [`vdu` module](mod@crate::vdu)
/// for full details of every code and of the `VDU 23` sub-commands.
///
/// # Examples
///
/// ```
/// use pixel_art::{vdu, Physical, Rgb, Screen};
/// let mut s = Screen::new(1);
/// vdu!(s => 19, 1, 2, 0, 0, 0);          // VDU 19,1,2,0,0,0: logical 1 shows as green
/// assert_eq!(s.physical_colour(1), Physical::Solid(Rgb(0, 255, 0)));
/// vdu!(s => 18, 0, 1);                   // GCOL 0,1
/// vdu!(s => 25, 4, 100; 200;);           // VDU 25,4,100;200; = MOVE 100,200
/// assert_eq!(s.cursor(), (100.0, 200.0));
///
/// // Several commands in one call, with negative words:
/// vdu!(s => 29, 640; 512;  25, 69, -100; 0;);  // origin to the centre; PLOT 69,-100,0
/// assert_eq!(s.pixel_at(-100, 0), Some(1));
///
/// // The macro sends exactly these bytes:
/// let (mut a, mut b) = (Screen::new(1), Screen::new(1));
/// vdu!(a => 25, 4, 1280; -1;);
/// b.vdu(&[25, 4, 0, 5, 255, 255]);
/// assert_eq!(a.cursor(), (1280.0, -1.0));
/// assert_eq!(a.cursor(), b.cursor());
///
/// // Values can be any expressions.
/// let (x, y) = (300.0_f64, 400);
/// vdu!(b => 25, 4, x * 2.0; y + 24;);    // MOVE 600,424
/// assert_eq!(b.cursor(), (600.0, 424.0));
/// ```
#[macro_export]
macro_rules! vdu {
    ($s:expr => $($rest:tt)*) => {{
        let mut __bytes: ::std::vec::Vec<u8> = ::std::vec::Vec::new();
        $crate::__vdu_bytes!(__bytes; $($rest)*);
        $s.vdu(&__bytes)
    }};
}

// Internal helper for `vdu!`: pushes each value onto the byte vector `$b`,
// as a byte (value followed by `,` or last) or a little-endian word (value
// followed by `;`).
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

#[cfg(test)]
mod tests {
    use crate::prelude::*;

    #[test]
    fn text_leaves_cursor_in_the_same_pixel_row() {
        let mut s = Screen::new(2);
        s.text(16, 1008, "AB");
        let (x, y) = s.cursor();
        assert_eq!(s.to_pixel(x, y), (2 + 16, 3));
        s.text(0, 1023, "A");
        let (x, y) = s.cursor();
        assert_eq!(s.to_pixel(x, y), (8, 0));
        assert!(y < 1024.0);
    }
}
