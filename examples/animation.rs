//! Animated GIFs: palette cycling (the classic zero-cost BBC animation
//! trick) and flashing colours.
//!
//! cargo run --release --example animation
use pixel_art::prelude::*;

fn main() -> pixel_art::Result<()> {
    std::fs::create_dir_all("gallery")?;

    // Draw a tunnel of concentric rings in colours 1..=6 once, then animate
    // by rotating the palette with VDU 19: no redrawing at all.
    let mut s = Screen::new(2);
    for i in (0..40).rev() {
        let r = 30.0 + i as f64 * i as f64 * 0.42;
        s.gcol(0, 1 + (i % 6) as u8).ellipse_fill(640, 512, r * 1.2, r);
    }
    let cycle = [RED, YELLOW, GREEN, CYAN, BLUE, MAGENTA];
    let mut anim = Animation::new(Export::scale(1));
    for frame in 0..12 {
        for logical in 1..=6u8 {
            let k = (logical as usize + frame / 2) % 6;
            s.palette(logical, cycle[k]);
        }
        anim.push(&s, 6);
    }
    anim.save_gif("gallery/tunnel.gif")?;
    s.save_png("gallery/tunnel.png")?;

    // Flashing colours: physical colours 8-15 alternate between a colour
    // and its complement, as on the real hardware.
    let mut s = Screen::new(2);
    s.gcol(0, BLUE).rect_fill(0, 0, 1280, 1024);
    s.gcol(0, bbc::FLASH_YELLOW_BLUE).text_centred(640, 600, "INSERT COIN", 1, 2);
    s.gcol(0, WHITE).text_centred(640, 420, "PRESS SPACE", 1, 1);
    s.save_flashing_gif("gallery/flash.gif", &Export::scale(1))?;
    Ok(())
}
