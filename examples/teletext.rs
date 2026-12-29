//! MODE 7 teletext art: double-height titles, coloured mosaic graphics,
//! separated blocks and flashing text.
//!
//! cargo run --release --example teletext
use pixel_art::teletext::{codes::*, Teletext, COLS, ROWS};

fn main() -> pixel_art::Result<()> {
    std::fs::create_dir_all("gallery")?;
    let mut t = Teletext::new();

    // A blue banner with a double-height yellow title (the same text on two
    // rows: the first shows top halves, the second bottom halves).
    for row in 0..2 {
        t.put(0, row, &[ALPHA_BLUE, NEW_BACKGROUND, ALPHA_YELLOW, DOUBLE_HEIGHT]);
        t.print_at(6, row, "MOONRISE  OVER  MODE 7");
    }

    // Graphics rows: a colour code in column 0 for each band of the picture.
    let bands = [
        (2..6, GRAPHICS_BLUE),
        (6..14, GRAPHICS_WHITE),
        (14..18, GRAPHICS_MAGENTA),
        (18..21, GRAPHICS_BLUE),
        (21..23, GRAPHICS_CYAN),
    ];
    for (rows, code) in bands.iter() {
        t.fill_column(0, rows.clone(), *code);
    }

    // Stars, a moon, mountains and a lake drawn in sixels (80×75 grid).
    let stars = [(5, 8), (17, 13), (29, 7), (44, 10), (61, 9), (73, 15), (9, 16), (53, 14)];
    for (x, y) in stars {
        t.sixel(x, y, true);
    }
    t.sixels_where(1..COLS, |x, y| {
        let (dx, dy) = ((x - 58) as f64, (y - 28) as f64 * 1.15);
        (dx * dx + dy * dy).sqrt() < 9.0 && (18..42).contains(&y)
    });
    t.sixels_where(1..COLS, |x, y| {
        let ridge = 50.0 - 6.0 * ((x as f64) / 9.0).sin() - 4.0 * ((x as f64) / 3.7).cos();
        (y as f64) > ridge && y < 54
    });
    t.sixels_where(1..COLS, |x, y| (54..63).contains(&y) && (x + y * 3) % 7 != 0);
    t.sixels_where(1..COLS, |x, y| (63..69).contains(&y) && (x * 5 + y) % 4 == 0);

    // Separated graphics for a crisp reflection strip.
    t.set(1, 21, SEPARATED);
    t.sixels_where(2..COLS, |x, y| (63..69).contains(&y) && (50..66).contains(&x) && y % 2 == 1);

    // A footer with flashing red text on a white background.
    t.put(0, ROWS - 1, &[ALPHA_WHITE, NEW_BACKGROUND, ALPHA_RED, FLASH]);
    t.print_at(4, ROWS - 1, "PAGE 100   TELETEXT FROM RUST");
    t.put(0, ROWS - 2, &[ALPHA_CYAN]);
    t.print_at(1, ROWS - 2, " Mosaics: 2x3 sixels per cell, 80x75");

    t.save_png("gallery/teletext.png")?;
    t.save_flashing_gif("gallery/teletext.gif", 1)?;
    Ok(())
}
