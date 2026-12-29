//! MODE 7: the BBC Micro's teletext display.
//!
//! MODE 7 has no pixels you can plot. The screen is a grid of [`COLS`] ×
//! [`ROWS`] (40 × 25) character cells, each holding one byte, and a
//! teletext chip (the SAA5050 on the BBC) turns those bytes into a picture
//! as it scans each row from left to right. Most bytes are characters;
//! some are *control codes*, which change the colour or style of the cells
//! after them on the same row. In *graphics* mode most characters become
//! 2 × 3 block mosaics ("sixels"), which is how teletext pictures are
//! drawn. Many BBC Micro Bot posts are MODE 7 art.
//!
//! [`Teletext`] holds the 1000 bytes, gives you ways to write text, codes
//! and sixels into them, and renders them to an [`Image`], a PNG or a
//! flashing GIF following the rules below.
//!
//! # Rows and control codes
//!
//! * **Every row starts afresh**: white alphanumeric text on a black
//!   background, contiguous graphics, steady, normal height, hold off,
//!   nothing concealed. Nothing carries over from one row to the next
//!   (apart from the double height pairing described below), so every row
//!   that wants colour needs its own codes, usually in column 0.
//! * **A control code takes up a cell.** That cell shows as a space in the
//!   current background colour or, when hold graphics is on in graphics
//!   mode, as the held mosaic. So every change of style costs one cell of
//!   the picture.
//! * **Set-at or set-after.** *Set-at* codes take effect in their own cell
//!   (which is then drawn in the new style); *set-after* codes take effect
//!   from the next cell (their own cell is drawn in the old style). It
//!   matters for the background colour, which fills the code's own cell,
//!   and for hold graphics.
//! * **Values.** The codes are bytes 128–159 (`0x80`–`0x9F`). This crate
//!   looks only at the low seven bits of each byte, so bytes 0–31 act
//!   exactly like 128–159, and 160–255 like 32–127.
//!
//! All the codes this crate understands, with their constants in
//! [`codes`]:
//!
//! | Hex | Dec | Constant | Effect | Takes effect |
//! |---|---|---|---|---|
//! | `0x81`–`0x87` | 129–135 | [`ALPHA_RED`] … [`ALPHA_WHITE`] | text in colour 1–7 | after |
//! | `0x88` | 136 | [`FLASH`] | flashing on | after |
//! | `0x89` | 137 | [`STEADY`] | flashing off | at |
//! | `0x8C` | 140 | [`NORMAL_HEIGHT`] | normal height | at |
//! | `0x8D` | 141 | [`DOUBLE_HEIGHT`] | double height | after |
//! | `0x91`–`0x97` | 145–151 | [`GRAPHICS_RED`] … [`GRAPHICS_WHITE`] | mosaics in 1–7 | after |
//! | `0x98` | 152 | [`CONCEAL`] | hide cells until the next colour code | at |
//! | `0x99` | 153 | [`CONTIGUOUS`] | solid mosaic blocks | at |
//! | `0x9A` | 154 | [`SEPARATED`] | mosaic blocks with gaps between them | at |
//! | `0x9C` | 156 | [`BLACK_BACKGROUND`] | background black | at |
//! | `0x9D` | 157 | [`NEW_BACKGROUND`] | background = current foreground colour | at |
//! | `0x9E` | 158 | [`HOLD`] | hold graphics on | at |
//! | `0x9F` | 159 | [`RELEASE`] | hold graphics off | after |
//!
//! [`ALPHA_RED`]: codes::ALPHA_RED
//! [`ALPHA_WHITE`]: codes::ALPHA_WHITE
//! [`FLASH`]: codes::FLASH
//! [`STEADY`]: codes::STEADY
//! [`NORMAL_HEIGHT`]: codes::NORMAL_HEIGHT
//! [`DOUBLE_HEIGHT`]: codes::DOUBLE_HEIGHT
//! [`GRAPHICS_RED`]: codes::GRAPHICS_RED
//! [`GRAPHICS_WHITE`]: codes::GRAPHICS_WHITE
//! [`CONCEAL`]: codes::CONCEAL
//! [`CONTIGUOUS`]: codes::CONTIGUOUS
//! [`SEPARATED`]: codes::SEPARATED
//! [`BLACK_BACKGROUND`]: codes::BLACK_BACKGROUND
//! [`NEW_BACKGROUND`]: codes::NEW_BACKGROUND
//! [`HOLD`]: codes::HOLD
//! [`RELEASE`]: codes::RELEASE
//!
//! The `ALPHA_*` codes switch to alphanumeric mode and the `GRAPHICS_*`
//! codes to graphics mode (see below); both kinds also end conceal. The
//! colour codes run in BBC colour order: `0x81`/`0x91` red, then
//! green, yellow, blue, magenta, cyan and `0x87`/`0x97` white. The other
//! bytes in the range (`0x80`, `0x8A`, `0x8B`, `0x8E`, `0x8F`, `0x90` and
//! `0x9B`) do nothing here: they show as blank cells (or the held mosaic)
//! and change nothing. Colours are the BBC's full-intensity primaries;
//! black is available only as a background.
//!
//! # Alphanumeric and graphics modes
//!
//! In *alphanumeric* mode (the default, or after an `ALPHA_*` code) bytes
//! 32–126 show as characters. They are drawn with this crate's 8×8 font,
//! the same one [`Screen`](crate::Screen) uses, so they are plain ASCII
//! glyphs rather than the SAA5050's own character shapes; 127 is blank.
//!
//! In *graphics* mode (after a `GRAPHICS_*` code) bytes 32–63
//! (`0x20`–`0x3F`) and 96–127 (`0x60`–`0x7F`) are drawn as mosaics. Bytes
//! 64–95 (`0x40`–`0x5F`: `@`, `A`–`Z`, `[`, `\`, `]`, `^` and `_`) still
//! show as characters ("blast-through" text), so capitals can be mixed with
//! graphics without changing mode.
//!
//! # Sixels
//!
//! A mosaic character splits its cell into 2 columns × 3 rows of blocks,
//! called sixels. Each block has its own bit in the byte:
//!
//! ```text
//!  +-----+-----+
//!  |   1 |   2 |     bit 0 (1)    bit 1 (2)
//!  +-----+-----+
//!  |   4 |   8 |     bit 2 (4)    bit 3 (8)
//!  +-----+-----+
//!  |  16 |  64 |     bit 4 (16)   bit 6 (64)
//!  +-----+-----+
//! ```
//!
//! The byte is 32 plus the values of the blocks that are on: bit 5 (32) is
//! always set in a graphics character, which keeps it in the mosaic
//! ranges. So 32 (a space) is an empty cell, 35 (32 + 1 + 2) the top two
//! blocks, 53 (32 + 1 + 4 + 16) the left column and 127 (`0x7F`) a solid
//! block. At scale 1 a cell is 16 × 20 pixels; its blocks are 8 pixels
//! wide, and the three rows are 6, 8 and 6 pixels tall.
//!
//! The sixel methods ([`Teletext::sixel`], [`sixel_at`](Teletext::sixel_at),
//! [`sixel_line`](Teletext::sixel_line), [`sixel_rect`](Teletext::sixel_rect)
//! and [`sixels_where`](Teletext::sixels_where)) treat the whole screen as
//! one grid of 80 × 75 sixels, with (0, 0) at the **top-left** and y
//! increasing **downwards** (unlike the graphics modes, whose origin is at
//! the bottom-left). Sixel `(x, y)` is block `(x % 2, y % 3)` of cell
//! `(x / 2, y / 3)`. The methods work out the bytes for you, but they don't
//! add graphics codes: a row only shows blocks after a graphics colour code
//! earlier in that row, and a cell holding a control code can't also hold
//! sixels. Keep the code columns (usually column 0) clear; see
//! [`fill_column`](Teletext::fill_column) and the `cols` argument of
//! [`sixels_where`](Teletext::sixels_where).
//!
//! # Separated graphics
//!
//! After [`SEPARATED`](codes::SEPARATED) each block is drawn smaller,
//! leaving a gap (2 pixels at scale 1) along its left and bottom edges, so
//! the background shows between the blocks like grout between tiles.
//! [`CONTIGUOUS`](codes::CONTIGUOUS) returns to solid blocks.
//!
//! # Hold graphics
//!
//! Normally a control code's cell is blank, which leaves a gap wherever a
//! picture changes colour. After [`HOLD`](codes::HOLD), control-code cells
//! in graphics mode instead repeat the *held* mosaic: the most recent
//! mosaic shown on the row, drawn with the separated setting it had. The
//! held mosaic goes back to a space whenever the row switches between
//! alphanumeric and graphics mode or between normal and double height.
//! [`RELEASE`](codes::RELEASE) turns hold off again from the next cell.
//!
//! # Double height
//!
//! Text and mosaics after [`DOUBLE_HEIGHT`](codes::DOUBLE_HEIGHT) are drawn
//! twice as tall, across two rows. Put the *same* bytes on two
//! neighbouring rows: the upper row shows the top halves and the lower row
//! the bottom halves.
//!
//! A row is rendered as such a *lower row* when the row above it contains
//! a `DOUBLE_HEIGHT` code and was not itself a lower row. On a lower row,
//! double-height cells show the bottom halves of **that row's own** bytes
//! (which is why they must be repeated), and normal-height cells show only
//! their background colour. [`NORMAL_HEIGHT`](codes::NORMAL_HEIGHT) goes
//! back to normal height (set-at).
//!
//! # Flash and conceal
//!
//! After [`FLASH`](codes::FLASH) the foreground of each cell (text or
//! mosaic) blinks: it is shown in flash phase `false` and replaced by the
//! background in phase `true`. [`STEADY`](codes::STEADY) stops it.
//! [`Teletext::render`] takes the phase as an argument and
//! [`Teletext::save_flashing_gif`] animates both.
//!
//! After [`CONCEAL`](codes::CONCEAL), cells show only their background
//! until the next alphanumeric or graphics colour code. (A real teletext
//! set has a "reveal" button that shows concealed text; this crate has no
//! reveal.)
//!
//! # Background colour
//!
//! The background starts black on every row.
//! [`NEW_BACKGROUND`](codes::NEW_BACKGROUND) sets it to the current
//! *foreground* colour, so the usual recipe is a colour code for the
//! background, then `NEW_BACKGROUND`, then a colour code for the text:
//! `[ALPHA_BLUE, NEW_BACKGROUND, ALPHA_YELLOW]` gives yellow on blue at the
//! cost of three cells. [`BLACK_BACKGROUND`](codes::BLACK_BACKGROUND)
//! goes back to black. Both are set-at, so the code's own cell is filled
//! with the new background.
//!
//! # Rendering size
//!
//! [`Teletext::render`] draws each cell as [`CELL_W`] × [`CELL_H`] (16 ×
//! 20) pixels times `scale`, so the image is 640 × 500 at scale 1 and
//! 1280 × 1000 at scale 2, which is what [`Teletext::save_png`] uses.
//! Characters are the 8×8 font scaled up 2 times across and 2 times down
//! (4 times for double height), below a blank margin of 2 pixels (4 for
//! double height), at scale 1.
//!
//! # Example
//!
//! ```
//! use pixel_art::teletext::{codes, Teletext};
//! use pixel_art::Rgb;
//!
//! let mut t = Teletext::new();
//! // A double-height yellow title on rows 0 and 1 (the same bytes on both).
//! for row in 0..2 {
//!     t.put(0, row, &[codes::ALPHA_YELLOW, codes::DOUBLE_HEIGHT]);
//!     t.print_at(2, row, "HELLO TELETEXT");
//! }
//! // Rows 3–24 in cyan graphics, then a diagonal line of sixels.
//! t.fill_column(0, 3..25, codes::GRAPHICS_CYAN);
//! t.sixel_line(2, 9, 79, 74);
//! assert!(t.sixel_at(79, 74));
//!
//! let img = t.render(1, false);
//! assert_eq!((img.width, img.height), (640, 500));
//! // The bottom-right sixel is the bottom-right block of the last cell.
//! assert_eq!(img.get(639, 498), Rgb(0, 255, 255));
//! ```
//!
//! Saving it: `t.save_png("teletext.png")?` writes a 1280 × 1000 PNG.

use crate::colour::{Rgb, BBC_RGB};
use crate::export::{Animation, Export, Image, Result};
use crate::font::Font;
use std::path::Path;

/// The teletext control codes: bytes 128–159 that change the colour or
/// style of a row from the cell they are in.
///
/// Store them in cells with [`Teletext::set`], [`Teletext::put`] or
/// [`Teletext::fill_column`], or embed them in strings for
/// [`Teletext::print_at`] and [`Teletext::print`] as `'\u{81}'` and so on.
/// Each code occupies one cell, which shows as a space in the current
/// background colour (or as the held mosaic when [`HOLD`](codes::HOLD) is
/// on in graphics mode).
///
/// * *Set-at* codes take effect in their own cell, which is drawn in the
///   new style.
/// * *Set-after* codes take effect from the next cell; their own cell is
///   drawn in the old style.
///
/// Every row starts as white alphanumeric text on black, contiguous,
/// steady, normal height, with hold off and nothing concealed. The
/// renderer looks only at the low seven bits of a byte, so 1–31 work as
/// well as 129–159. See the [module documentation](self) for a table of
/// every code and a full explanation of each effect.
///
/// # Examples
///
/// ```
/// use pixel_art::teletext::{codes::*, Teletext};
///
/// let mut t = Teletext::new();
/// // Yellow text on a blue background, starting in column 3.
/// t.put(0, 0, &[ALPHA_BLUE, NEW_BACKGROUND, ALPHA_YELLOW]);
/// t.print_at(3, 0, "NEWS");
/// assert_eq!(alpha(3), ALPHA_YELLOW);
/// assert_eq!(graphics(6), GRAPHICS_CYAN);
/// ```
pub mod codes {
    /// `0x81` (129), alphanumeric red: the following cells show text in
    /// red (set-after).
    ///
    /// Like every `ALPHA_*` code it also switches the row to alphanumeric
    /// mode, so mosaic bytes show as characters again (resetting the held
    /// mosaic if the row was in graphics mode), and it ends [`CONCEAL`].
    /// Same as [`alpha(1)`](alpha).
    pub const ALPHA_RED: u8 = 129;
    /// `0x82` (130), alphanumeric green: the following cells show text in
    /// green (set-after).
    ///
    /// Like every `ALPHA_*` code it also switches the row to alphanumeric
    /// mode, so mosaic bytes show as characters again (resetting the held
    /// mosaic if the row was in graphics mode), and it ends [`CONCEAL`].
    /// Same as [`alpha(2)`](alpha).
    pub const ALPHA_GREEN: u8 = 130;
    /// `0x83` (131), alphanumeric yellow: the following cells show text in
    /// yellow (set-after).
    ///
    /// Like every `ALPHA_*` code it also switches the row to alphanumeric
    /// mode, so mosaic bytes show as characters again (resetting the held
    /// mosaic if the row was in graphics mode), and it ends [`CONCEAL`].
    /// Same as [`alpha(3)`](alpha).
    pub const ALPHA_YELLOW: u8 = 131;
    /// `0x84` (132), alphanumeric blue: the following cells show text in
    /// blue (set-after).
    ///
    /// Like every `ALPHA_*` code it also switches the row to alphanumeric
    /// mode, so mosaic bytes show as characters again (resetting the held
    /// mosaic if the row was in graphics mode), and it ends [`CONCEAL`].
    /// Same as [`alpha(4)`](alpha).
    pub const ALPHA_BLUE: u8 = 132;
    /// `0x85` (133), alphanumeric magenta: the following cells show text in
    /// magenta (set-after).
    ///
    /// Like every `ALPHA_*` code it also switches the row to alphanumeric
    /// mode, so mosaic bytes show as characters again (resetting the held
    /// mosaic if the row was in graphics mode), and it ends [`CONCEAL`].
    /// Same as [`alpha(5)`](alpha).
    pub const ALPHA_MAGENTA: u8 = 133;
    /// `0x86` (134), alphanumeric cyan: the following cells show text in
    /// cyan (set-after).
    ///
    /// Like every `ALPHA_*` code it also switches the row to alphanumeric
    /// mode, so mosaic bytes show as characters again (resetting the held
    /// mosaic if the row was in graphics mode), and it ends [`CONCEAL`].
    /// Same as [`alpha(6)`](alpha).
    pub const ALPHA_CYAN: u8 = 134;
    /// `0x87` (135), alphanumeric white: the following cells show text in
    /// white (set-after).
    ///
    /// Like every `ALPHA_*` code it also switches the row to alphanumeric
    /// mode, so mosaic bytes show as characters again (resetting the held
    /// mosaic if the row was in graphics mode), and it ends [`CONCEAL`].
    /// Same as [`alpha(7)`](alpha).
    pub const ALPHA_WHITE: u8 = 135;
    /// `0x88` (136), flash: the following cells blink (set-after).
    ///
    /// A flashing cell's text or mosaic is drawn in flash phase `false` and
    /// replaced by the background colour in phase `true`; see
    /// [`Teletext::render`](super::Teletext::render) and
    /// [`Teletext::save_flashing_gif`](super::Teletext::save_flashing_gif).
    /// Lasts until [`STEADY`] or the end of the row.
    pub const FLASH: u8 = 136;
    /// `0x89` (137), steady: stop flashing, from this cell on (set-at).
    ///
    /// Undoes [`FLASH`]. Rows start steady.
    pub const STEADY: u8 = 137;
    /// `0x8C` (140), normal height: from this cell on, text and mosaics are
    /// one row tall again (set-at).
    ///
    /// Undoes [`DOUBLE_HEIGHT`] (resetting the held mosaic if double height
    /// was on). Rows start at normal height.
    pub const NORMAL_HEIGHT: u8 = 140;
    /// `0x8D` (141), double height: the following text and mosaics are
    /// drawn twice as tall, across this row and the next (set-after).
    ///
    /// Put the same bytes, including this code, on the row below: the upper
    /// row shows the top halves and the lower row the bottom halves of its
    /// own bytes. A row is treated as a lower row when the row above has a
    /// `DOUBLE_HEIGHT` code and was not itself a lower row; on it,
    /// normal-height cells show only their background colour. Resets the
    /// held mosaic if the row was at normal height. Lasts until
    /// [`NORMAL_HEIGHT`] or the end of the row.
    pub const DOUBLE_HEIGHT: u8 = 141;
    /// `0x91` (145), graphics red: the following cells show mosaics in
    /// red (set-after).
    ///
    /// Like every `GRAPHICS_*` code it switches the row to graphics mode:
    /// bytes `0x20`–`0x3F` and `0x60`–`0x7F` become 2 × 3 blocks of sixels,
    /// while `0x40`–`0x5F` (`@`, capitals and `[\]^_`) still show as
    /// characters. It also ends [`CONCEAL`], and resets the held mosaic if
    /// the row was in alphanumeric mode. Same as
    /// [`graphics(1)`](graphics).
    pub const GRAPHICS_RED: u8 = 145;
    /// `0x92` (146), graphics green: the following cells show mosaics in
    /// green (set-after).
    ///
    /// Like every `GRAPHICS_*` code it switches the row to graphics mode:
    /// bytes `0x20`–`0x3F` and `0x60`–`0x7F` become 2 × 3 blocks of sixels,
    /// while `0x40`–`0x5F` (`@`, capitals and `[\]^_`) still show as
    /// characters. It also ends [`CONCEAL`], and resets the held mosaic if
    /// the row was in alphanumeric mode. Same as
    /// [`graphics(2)`](graphics).
    pub const GRAPHICS_GREEN: u8 = 146;
    /// `0x93` (147), graphics yellow: the following cells show mosaics in
    /// yellow (set-after).
    ///
    /// Like every `GRAPHICS_*` code it switches the row to graphics mode:
    /// bytes `0x20`–`0x3F` and `0x60`–`0x7F` become 2 × 3 blocks of sixels,
    /// while `0x40`–`0x5F` (`@`, capitals and `[\]^_`) still show as
    /// characters. It also ends [`CONCEAL`], and resets the held mosaic if
    /// the row was in alphanumeric mode. Same as
    /// [`graphics(3)`](graphics).
    pub const GRAPHICS_YELLOW: u8 = 147;
    /// `0x94` (148), graphics blue: the following cells show mosaics in
    /// blue (set-after).
    ///
    /// Like every `GRAPHICS_*` code it switches the row to graphics mode:
    /// bytes `0x20`–`0x3F` and `0x60`–`0x7F` become 2 × 3 blocks of sixels,
    /// while `0x40`–`0x5F` (`@`, capitals and `[\]^_`) still show as
    /// characters. It also ends [`CONCEAL`], and resets the held mosaic if
    /// the row was in alphanumeric mode. Same as
    /// [`graphics(4)`](graphics).
    pub const GRAPHICS_BLUE: u8 = 148;
    /// `0x95` (149), graphics magenta: the following cells show mosaics in
    /// magenta (set-after).
    ///
    /// Like every `GRAPHICS_*` code it switches the row to graphics mode:
    /// bytes `0x20`–`0x3F` and `0x60`–`0x7F` become 2 × 3 blocks of sixels,
    /// while `0x40`–`0x5F` (`@`, capitals and `[\]^_`) still show as
    /// characters. It also ends [`CONCEAL`], and resets the held mosaic if
    /// the row was in alphanumeric mode. Same as
    /// [`graphics(5)`](graphics).
    pub const GRAPHICS_MAGENTA: u8 = 149;
    /// `0x96` (150), graphics cyan: the following cells show mosaics in
    /// cyan (set-after).
    ///
    /// Like every `GRAPHICS_*` code it switches the row to graphics mode:
    /// bytes `0x20`–`0x3F` and `0x60`–`0x7F` become 2 × 3 blocks of sixels,
    /// while `0x40`–`0x5F` (`@`, capitals and `[\]^_`) still show as
    /// characters. It also ends [`CONCEAL`], and resets the held mosaic if
    /// the row was in alphanumeric mode. Same as
    /// [`graphics(6)`](graphics).
    pub const GRAPHICS_CYAN: u8 = 150;
    /// `0x97` (151), graphics white: the following cells show mosaics in
    /// white (set-after).
    ///
    /// Like every `GRAPHICS_*` code it switches the row to graphics mode:
    /// bytes `0x20`–`0x3F` and `0x60`–`0x7F` become 2 × 3 blocks of sixels,
    /// while `0x40`–`0x5F` (`@`, capitals and `[\]^_`) still show as
    /// characters. It also ends [`CONCEAL`], and resets the held mosaic if
    /// the row was in alphanumeric mode. Same as
    /// [`graphics(7)`](graphics).
    pub const GRAPHICS_WHITE: u8 = 151;
    /// `0x98` (152), conceal: from this cell on, cells show only their
    /// background colour (set-at).
    ///
    /// Lasts until the next alphanumeric or graphics colour code (or the
    /// end of the row). A real teletext set can reveal concealed text; this
    /// crate never does.
    pub const CONCEAL: u8 = 152;
    /// `0x99` (153), contiguous graphics: from this cell on, mosaic blocks
    /// fill their whole area and touch their neighbours (set-at).
    ///
    /// Undoes [`SEPARATED`]. Rows start contiguous.
    pub const CONTIGUOUS: u8 = 153;
    /// `0x9A` (154), separated graphics: from this cell on, each mosaic
    /// block is drawn smaller, with a gap along its left and bottom edges
    /// (2 pixels at scale 1), so the blocks look like separate tiles
    /// (set-at).
    ///
    /// Lasts until [`CONTIGUOUS`] or the end of the row.
    pub const SEPARATED: u8 = 154;
    /// `0x9C` (156), black background: the background becomes black, from
    /// this cell on (set-at).
    ///
    /// Undoes [`NEW_BACKGROUND`]. Rows start with a black background.
    pub const BLACK_BACKGROUND: u8 = 156;
    /// `0x9D` (157), new background: the background becomes the current
    /// *foreground* colour, from this cell on (set-at).
    ///
    /// Put a colour code before it to choose the background and another
    /// after it to choose the text colour: `[ALPHA_BLUE, NEW_BACKGROUND,
    /// ALPHA_YELLOW]` gives yellow on blue. As it is set-at, its own cell
    /// is filled with the new background. Lasts until [`BLACK_BACKGROUND`],
    /// another `NEW_BACKGROUND` or the end of the row.
    pub const NEW_BACKGROUND: u8 = 157;
    /// `0x9E` (158), hold graphics: from this cell on, control-code cells in
    /// graphics mode show the held mosaic instead of a blank (set-at).
    ///
    /// The held mosaic is the most recent mosaic shown on the row, drawn
    /// with the separated setting it had, so a picture can change colour
    /// without a gap. It goes back to a space when the row switches between
    /// alphanumeric and graphics mode or between normal and double height.
    /// Lasts until [`RELEASE`] or the end of the row.
    pub const HOLD: u8 = 158;
    /// `0x9F` (159), release graphics: turn [`HOLD`] off from the next cell
    /// (set-after). Its own cell may still show the held mosaic.
    pub const RELEASE: u8 = 159;

    /// The alphanumeric colour code for BBC colour number `colour`:
    /// `128 + (colour & 7)`.
    ///
    /// `alpha(1)` is [`ALPHA_RED`], `alpha(2)` [`ALPHA_GREEN`], and so on to
    /// `alpha(7)`, [`ALPHA_WHITE`]. Only the low three bits are used, so 9
    /// gives red again; 0 (or 8) gives 128, which this crate ignores (a
    /// blank cell that changes nothing).
    pub const fn alpha(colour: u8) -> u8 {
        128 + (colour & 7)
    }

    /// The graphics colour code for BBC colour number `colour`:
    /// `144 + (colour & 7)`.
    ///
    /// `graphics(1)` is [`GRAPHICS_RED`], `graphics(2)` [`GRAPHICS_GREEN`],
    /// and so on to `graphics(7)`, [`GRAPHICS_WHITE`]. Only the low three
    /// bits are used, so 9 gives red again; 0 (or 8) gives 144, which this
    /// crate ignores (a blank cell that changes nothing).
    pub const fn graphics(colour: u8) -> u8 {
        144 + (colour & 7)
    }
}

/// The number of character columns on a teletext screen: 40.
///
/// Columns are numbered `0..COLS` from the left. Each holds two sixels
/// across, so the sixel grid is `2 × COLS` = 80 wide.
pub const COLS: usize = 40;
/// The number of character rows on a teletext screen: 25.
///
/// Rows are numbered `0..ROWS` from the top. Each holds three sixels
/// down, so the sixel grid is `3 × ROWS` = 75 tall.
pub const ROWS: usize = 25;
/// The width of one rendered cell in pixels at scale 1: 16.
///
/// [`Teletext::render`] multiplies it by `scale`, so the image is
/// `COLS × CELL_W × scale` = 640 × `scale` pixels wide. Each half of a
/// mosaic (one sixel) is 8 pixels wide; a character is its 8×8 glyph
/// doubled across.
pub const CELL_W: u32 = 16;
/// The height of one rendered cell in pixels at scale 1: 20.
///
/// [`Teletext::render`] multiplies it by `scale`, so the image is
/// `ROWS × CELL_H × scale` = 500 × `scale` pixels tall. The three sixel
/// rows of a mosaic are 6, 8 and 6 pixels tall; a character is its 8×8
/// glyph doubled down, below a 2-pixel margin.
pub const CELL_H: u32 = 20;

/// A MODE 7 teletext screen: a 40 × 25 grid of bytes and a text cursor.
///
/// Each cell holds one byte, a character or a [control code](codes), and
/// every cell starts as a space (32). Cells are addressed `(col, row)`
/// with `(0, 0)` at the top-left, `col` in `0..40` ([`COLS`]) and `row` in
/// `0..25` ([`ROWS`]). The bytes are only interpreted when rendering; see
/// the [module documentation](crate::teletext) for how they are displayed.
///
/// * Store bytes at a position: [`set`](Teletext::set),
///   [`put`](Teletext::put), [`fill_column`](Teletext::fill_column).
/// * Write text at a position: [`print_at`](Teletext::print_at).
/// * Write text at the cursor: [`tab`](Teletext::tab),
///   [`print`](Teletext::print).
/// * Draw block graphics: [`sixel`](Teletext::sixel),
///   [`sixel_line`](Teletext::sixel_line),
///   [`sixel_rect`](Teletext::sixel_rect),
///   [`sixels_where`](Teletext::sixels_where).
/// * Read back: [`get`](Teletext::get), [`sixel_at`](Teletext::sixel_at).
/// * Make pictures: [`render`](Teletext::render),
///   [`save_png`](Teletext::save_png),
///   [`save_png_scaled`](Teletext::save_png_scaled),
///   [`save_flashing_gif`](Teletext::save_flashing_gif).
///
/// The cursor is used only by [`print`](Teletext::print) and moved only by
/// `print`, [`tab`](Teletext::tab) and [`clear`](Teletext::clear); every
/// other method writes at the position you give it. `Debug` output shows
/// only the cursor, not the 1000 cells.
///
/// # Examples
///
/// ```
/// use pixel_art::teletext::{codes::*, Teletext};
///
/// let mut t = Teletext::new();
/// t.put(0, 0, &[ALPHA_RED]).print_at(1, 0, "RED TEXT");
/// t.set(0, 2, GRAPHICS_GREEN).sixel_rect(2, 6, 79, 8); // a green bar on row 2
/// assert_eq!(t.get(1, 0), b'R');
/// assert_eq!(t.get(5, 2), 127);                        // a solid block
/// ```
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
    /// A blank screen: every cell a space (32) and the cursor at `(0, 0)`.
    ///
    /// The same as `Teletext::default()`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::Teletext;
    ///
    /// let t = Teletext::new();
    /// assert_eq!(t.get(0, 0), b' ');
    /// assert_eq!(t.get(39, 24), b' ');
    /// ```
    pub fn new() -> Teletext {
        Teletext { cells: [[32; COLS]; ROWS], font: Font::default(), cursor: (0, 0) }
    }

    /// Clear every cell to a space (32) and move the cursor to `(0, 0)`, like
    /// `CLS` in MODE 7.
    pub fn clear(&mut self) -> &mut Self {
        self.cells = [[32; COLS]; ROWS];
        self.cursor = (0, 0);
        self
    }

    /// The byte stored in cell `(col, row)`.
    ///
    /// Positions wrap round rather than failing: `col` is taken modulo 40
    /// and `row` modulo 25, so `get(40, 0)` reads `(0, 0)` and this never
    /// panics. (Writing methods such as [`set`](Teletext::set) ignore
    /// out-of-range positions instead.)
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes, Teletext};
    ///
    /// let mut t = Teletext::new();
    /// t.set(0, 3, codes::GRAPHICS_RED);
    /// assert_eq!(t.get(0, 3), 145);
    /// assert_eq!(t.get(1, 3), b' ');
    /// ```
    pub fn get(&self, col: usize, row: usize) -> u8 {
        self.cells[row % ROWS][col % COLS]
    }

    /// Store one byte, a character or a control code, in cell `(col, row)`.
    ///
    /// Positions outside the screen (`col` ≥ 40 or `row` ≥ 25) are ignored.
    /// Doesn't move the cursor. Returns `self` so calls chain.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes, Teletext};
    ///
    /// let mut t = Teletext::new();
    /// t.set(0, 0, codes::ALPHA_CYAN).set(1, 0, b'A');
    /// t.set(40, 0, b'B');                 // off the screen: ignored
    /// assert_eq!(t.get(1, 0), b'A');
    /// ```
    pub fn set(&mut self, col: usize, row: usize, byte: u8) -> &mut Self {
        if col < COLS && row < ROWS {
            self.cells[row][col] = byte;
        }
        self
    }

    /// Store `bytes` (characters or control codes) in consecutive cells of
    /// row `row`, starting at column `col` and going right.
    ///
    /// Bytes that would fall beyond column 39 are dropped: there is no
    /// wrapping onto the next row. Doesn't move the cursor. This is the
    /// usual way to place a row's control codes, e.g.
    /// `t.put(0, row, &[ALPHA_BLUE, NEW_BACKGROUND, ALPHA_YELLOW])`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes::*, Teletext};
    ///
    /// let mut t = Teletext::new();
    /// t.put(0, 5, &[GRAPHICS_WHITE, SEPARATED, 127, 127]);
    /// assert_eq!(t.get(2, 5), 127);
    /// t.put(38, 6, b"ABCD");              // only "AB" fits
    /// assert_eq!((t.get(38, 6), t.get(39, 6), t.get(0, 7)), (b'A', b'B', b' '));
    /// ```
    pub fn put(&mut self, col: usize, row: usize, bytes: &[u8]) -> &mut Self {
        for (i, &b) in bytes.iter().enumerate() {
            self.set(col + i, row, b);
        }
        self
    }

    /// Write `text` into row `row` from column `col` rightwards, without
    /// wrapping and without moving the cursor.
    ///
    /// Each `char` becomes one byte:
    ///
    /// * U+0000 to U+00FF become that byte, so control codes can be embedded
    ///   in a string: `"\u{83}YELLOW \u{81}RED"` (`0x83` is
    ///   [`ALPHA_YELLOW`](codes::ALPHA_YELLOW), `0x81`
    ///   [`ALPHA_RED`](codes::ALPHA_RED)).
    /// * The exception is `'£'` (U+00A3), which becomes 96, the BBC's
    ///   character code for £, drawn as a £ sign. (A backquote, also 96,
    ///   is drawn as £ too.)
    /// * Anything else becomes `?`.
    ///
    /// Characters that would fall beyond column 39 are dropped. A `'\n'` is
    /// stored as byte 10 like any other character; use [`print`](Teletext::print)
    /// for line breaks.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes, Teletext};
    ///
    /// let mut t = Teletext::new();
    /// t.print_at(0, 0, "\u{83}HELLO");    // yellow text, starting in column 1
    /// assert_eq!(t.get(0, 0), codes::ALPHA_YELLOW);
    /// assert_eq!(t.get(1, 0), b'H');
    /// ```
    pub fn print_at(&mut self, col: usize, row: usize, text: &str) -> &mut Self {
        let bytes: Vec<u8> = text.chars().map(crate::vdu::char_code).collect();
        self.put(col, row, &bytes)
    }

    /// Write `text` at the cursor, moving the cursor along, like `PRINT`.
    ///
    /// Characters are converted to bytes as in
    /// [`print_at`](Teletext::print_at). After column 39 the cursor wraps
    /// to the start of the next row, and `'\n'` moves it to the start of
    /// the next row without writing anything. After the bottom row it wraps
    /// to the top row: there is no scrolling. Other control characters are
    /// stored like any byte, and bytes below 32 act as teletext control
    /// codes (`'\r'`, byte 13, behaves like
    /// [`DOUBLE_HEIGHT`](codes::DOUBLE_HEIGHT)), so avoid them.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::Teletext;
    ///
    /// let mut t = Teletext::new();
    /// t.tab(38, 0).print("ABC\nD");
    /// assert_eq!((t.get(38, 0), t.get(39, 0)), (b'A', b'B'));
    /// assert_eq!(t.get(0, 1), b'C');      // wrapped onto row 1
    /// assert_eq!(t.get(0, 2), b'D');      // after the newline
    /// ```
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

    /// Move the cursor used by [`print`](Teletext::print) to `(col, row)`,
    /// like `PRINT TAB(col, row);`.
    ///
    /// Values past the edge are clamped to column 39 and row 24. Only
    /// [`print`](Teletext::print) uses the cursor.
    pub fn tab(&mut self, col: usize, row: usize) -> &mut Self {
        self.cursor = (col.min(COLS - 1), row.min(ROWS - 1));
        self
    }

    /// Store the same byte, usually a control code, in column `col` of
    /// every row in `rows`.
    ///
    /// `rows` is half-open: `3..20` means rows 3 to 19. Rows from 25 on and
    /// columns from 40 on are ignored. The typical use is putting a block of
    /// rows into graphics mode: `t.fill_column(0, 3..20, GRAPHICS_GREEN)`
    /// makes columns 1–39 of rows 3–19 show green mosaics. Doesn't move the
    /// cursor.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes, Teletext};
    ///
    /// let mut t = Teletext::new();
    /// t.fill_column(0, 3..20, codes::GRAPHICS_GREEN);
    /// assert_eq!(t.get(0, 3), codes::GRAPHICS_GREEN);
    /// assert_eq!(t.get(0, 19), codes::GRAPHICS_GREEN);
    /// assert_eq!(t.get(0, 20), b' ');
    /// ```
    pub fn fill_column(&mut self, col: usize, rows: std::ops::Range<usize>, code: u8) -> &mut Self {
        for r in rows {
            self.set(col, r, code);
        }
        self
    }

    // ------------------------------------------------------------------
    // Mosaic graphics
    // ------------------------------------------------------------------

    /// Turn the sixel at `(x, y)` on (`on = true`) or off, by editing the
    /// byte of the cell it belongs to.
    ///
    /// The sixel grid covers the screen with 80 × 75 sixels, `(0, 0)` at the
    /// top-left and y increasing downwards: sixel `(x, y)` is block
    /// `(x % 2, y % 3)` of cell `(x / 2, y / 3)`, with these bit values:
    ///
    /// ```text
    ///  x % 2:   0    1
    ///         +----+----+
    ///  y % 3 0|  1 |  2 |
    ///        1|  4 |  8 |
    ///        2| 16 | 64 |
    ///         +----+----+
    /// ```
    ///
    /// The cell's byte becomes a mosaic code: its other blocks are kept and
    /// bit 5 (32) is always set (see the
    /// [module documentation](crate::teletext#sixels)). In detail:
    ///
    /// * Positions outside the grid are ignored.
    /// * Cells holding a control code (low seven bits below 32) are left
    ///   alone: the sixel is silently not set.
    /// * A cell holding `@`, a capital letter or `[\]^_` (`0x40`–`0x5F`) is
    ///   first cleared to an empty mosaic (32), losing the character.
    /// * Any other byte (space, digits, punctuation, lower-case letters and
    ///   existing mosaics) is treated as a mosaic and its other blocks kept.
    ///
    /// The blocks only show as graphics if the row is in graphics mode at
    /// that cell, i.e. after a graphics colour code earlier in the row;
    /// otherwise the byte shows as a character. Doesn't move the cursor.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes, Teletext};
    ///
    /// let mut t = Teletext::new();
    /// t.set(0, 0, codes::GRAPHICS_WHITE);
    /// t.sixel(3, 1, true);            // cell (1, 0): right column, middle row
    /// assert_eq!(t.get(1, 0), 32 + 8);
    /// assert!(t.sixel_at(3, 1));
    /// t.sixel(0, 0, true);            // cell (0, 0) holds a control code
    /// assert_eq!(t.get(0, 0), codes::GRAPHICS_WHITE);
    /// t.sixel(3, 1, false);
    /// assert_eq!(t.get(1, 0), 32);
    /// ```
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

    /// Whether the sixel at `(x, y)` is on, in the 80 × 75 sixel grid
    /// (`(0, 0)` at the top-left, y down; see [`sixel`](Teletext::sixel)).
    ///
    /// True when the cell's byte (ignoring its top bit) is in a mosaic
    /// range, `0x20`–`0x3F` or `0x60`–`0x7F`, and has that block's bit
    /// set. Positions outside the grid, and cells holding control codes or
    /// `0x40`–`0x5F` characters, give false. It reads the stored byte only:
    /// it doesn't check that the row is in graphics mode, so a digit or
    /// lower-case letter in a text row reports the blocks its bit pattern
    /// would show.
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

    /// Turn on every sixel along a straight line from `(x0, y0)` to
    /// `(x1, y1)`, both ends included, in sixel coordinates (80 × 75,
    /// `(0, 0)` at the top-left, y down).
    ///
    /// Uses Bresenham's algorithm, so the line is one sixel thick. Parts
    /// outside the grid and cells holding control codes are skipped, as in
    /// [`sixel`](Teletext::sixel).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes, Teletext};
    ///
    /// let mut t = Teletext::new();
    /// t.set(0, 0, codes::GRAPHICS_YELLOW);
    /// t.sixel_line(2, 0, 9, 0);          // along the top of cells 1 to 4
    /// assert!(t.sixel_at(2, 0) && t.sixel_at(9, 0));
    /// assert_eq!(t.get(1, 0), 32 + 1 + 2);
    /// ```
    pub fn sixel_line(&mut self, x0: i32, y0: i32, x1: i32, y1: i32) -> &mut Self {
        crate::raster::line(x0, y0, x1, y1, |x, y| {
            self.sixel(x, y, true);
        });
        self
    }

    /// Turn on every sixel in the rectangle with opposite corners `(x0, y0)`
    /// and `(x1, y1)`, both included, in sixel coordinates (80 × 75,
    /// `(0, 0)` at the top-left, y down).
    ///
    /// The corners may be given in any order. `sixel_rect(2, 0, 3, 2)` fills
    /// exactly cell `(1, 0)`. Sixels outside the grid and cells holding
    /// control codes are skipped, as in [`sixel`](Teletext::sixel).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes, Teletext};
    ///
    /// let mut t = Teletext::new();
    /// t.set(0, 0, codes::GRAPHICS_BLUE);
    /// t.sixel_rect(3, 2, 2, 0);          // corners in either order
    /// assert_eq!(t.get(1, 0), 127);      // all six blocks: a solid cell
    /// ```
    pub fn sixel_rect(&mut self, x0: i32, y0: i32, x1: i32, y1: i32) -> &mut Self {
        for y in y0.min(y1)..=y0.max(y1) {
            for x in x0.min(x1)..=x0.max(x1) {
                self.sixel(x, y, true);
            }
        }
        self
    }

    /// Turn on every sixel for which `f(x, y)` returns true, over the whole
    /// height of the screen but only in the character columns `cols`.
    ///
    /// `f` is called with sixel coordinates (`(0, 0)` at the top-left,
    /// y down): `x` from `2 × cols.start` up to but not including
    /// `2 × min(cols.end, 40)`, and `y` from 0 to 74. Sixels for which `f`
    /// returns false are left as they are (never turned off). Pass `1..COLS`
    /// (or start further right) to keep column 0 free for colour codes;
    /// cells holding control codes are skipped anyway, as in
    /// [`sixel`](Teletext::sixel).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes, Teletext, COLS};
    ///
    /// let mut t = Teletext::new();
    /// t.fill_column(0, 0..25, codes::GRAPHICS_WHITE);
    /// // A filled circle of radius 20 sixels, centred on the screen.
    /// t.sixels_where(1..COLS, |x, y| (x - 40).pow(2) + (y - 37).pow(2) < 400);
    /// assert!(t.sixel_at(40, 37));
    /// assert!(!t.sixel_at(2, 2));
    /// assert_eq!(t.get(0, 12), codes::GRAPHICS_WHITE); // column 0 untouched
    /// ```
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

    /// Render the screen to an RGB [`Image`] of `640 × scale` by
    /// `500 × scale` pixels.
    ///
    /// Each cell becomes a block of [`CELL_W`] × [`CELL_H`] (16 × 20) pixels
    /// times `scale`; a `scale` of 0 is treated as 1. The rows are
    /// interpreted as described in the
    /// [module documentation](crate::teletext): control codes, alphanumeric
    /// and graphics modes, separated and held graphics, double height,
    /// concealed text and backgrounds. Colours are the BBC's full-intensity
    /// primaries (red is `Rgb(255, 0, 0)`).
    ///
    /// `phase` selects the flash phase: in phase `false` flashing cells are
    /// drawn normally; in phase `true` their text or mosaic disappears,
    /// leaving only the background.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::{codes::*, Teletext, CELL_H, CELL_W};
    /// use pixel_art::Rgb;
    ///
    /// let mut t = Teletext::new();
    /// t.put(0, 0, &[GRAPHICS_RED, 127]);        // a solid red block in column 1
    /// t.put(0, 2, &[GRAPHICS_WHITE, FLASH, 127]); // a flashing white block
    /// let on = t.render(1, false);
    /// assert_eq!((on.width, on.height), (640, 500));
    /// assert_eq!(on.get(CELL_W + 4, 4), Rgb(255, 0, 0));
    /// assert_eq!(on.get(4, 4), Rgb(0, 0, 0));   // the code's own cell is blank
    /// let (fx, fy) = (2 * CELL_W + 4, 2 * CELL_H + 4);
    /// assert_eq!(on.get(fx, fy), Rgb(255, 255, 255));
    /// let off = t.render(1, true);              // the other flash phase
    /// assert_eq!(off.get(fx, fy), Rgb(0, 0, 0));
    /// assert_eq!(t.render(2, false).width, 1280);
    /// ```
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

    /// Render at scale 2 (1280 × 1000 pixels, flash phase `false`) and save
    /// as a PNG file, creating or replacing it.
    ///
    /// # Errors
    ///
    /// [`Error::Io`](crate::Error::Io) if the file can't be created (for
    /// example because its directory doesn't exist), or
    /// [`Error::PngEncode`](crate::Error::PngEncode) if writing the PNG
    /// fails.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use pixel_art::teletext::Teletext;
    ///
    /// let mut t = Teletext::new();
    /// t.print_at(0, 0, "HELLO");
    /// t.save_png("page.png")?;
    /// # Ok::<(), pixel_art::Error>(())
    /// ```
    pub fn save_png(&self, path: impl AsRef<Path>) -> Result<()> {
        self.render(2, false).save_png(path)
    }

    /// Render at `scale` (`640 × scale` by `500 × scale` pixels, flash phase
    /// `false`; 0 counts as 1) and save as a PNG file, creating or replacing
    /// it.
    ///
    /// # Errors
    ///
    /// As [`save_png`](Teletext::save_png): [`Error::Io`](crate::Error::Io)
    /// or [`Error::PngEncode`](crate::Error::PngEncode).
    pub fn save_png_scaled(&self, path: impl AsRef<Path>, scale: u32) -> Result<()> {
        self.render(scale, false).save_png(path)
    }

    /// Save a looping animated GIF of the flashing cells: two frames, flash
    /// phase `false` then `true`, half a second (50 hundredths) each.
    ///
    /// Each frame is rendered at `scale` (`640 × scale` by `500 × scale`
    /// pixels; 0 counts as 1) and stored pixel for pixel. Both frames are
    /// saved even if nothing on the screen flashes.
    ///
    /// # Errors
    ///
    /// [`Error::Io`](crate::Error::Io) if the file can't be created, or
    /// [`Error::Gif`](crate::Error::Gif) if encoding fails.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use pixel_art::teletext::{codes::*, Teletext};
    ///
    /// let mut t = Teletext::new();
    /// t.put(0, 0, &[ALPHA_RED, FLASH]).print_at(2, 0, "BREAKING NEWS");
    /// t.save_flashing_gif("flash.gif", 1)?;     // 640 × 500
    /// # Ok::<(), pixel_art::Error>(())
    /// ```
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
    /// Add a ready-made RGB [`Image`] as the next frame, shown for
    /// `delay_cs` hundredths of a second.
    ///
    /// The image is turned into an indexed frame with its own palette. Each
    /// distinct colour gets an entry, in the order first met scanning rows
    /// from the top-left, up to 256 entries (the most a GIF frame can hold);
    /// any colour met after that is replaced by the nearest entry (smallest
    /// squared RGB distance). The frame counts as having square pixels, so
    /// the [`Export`] settings of the animation scale it by `scale` in both
    /// directions (by 1 with [`Export::native`]) and add the border. As
    /// with every frame, its size must match the first frame's when the GIF
    /// is written. This is how [`Teletext::save_flashing_gif`] builds its
    /// frames.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::teletext::Teletext;
    /// use pixel_art::{Animation, Export};
    ///
    /// let t = Teletext::new();
    /// let mut anim = Animation::new(Export::native());
    /// anim.push_image(&t.render(1, false), 50);
    /// assert_eq!(anim.len(), 1);
    /// ```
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
