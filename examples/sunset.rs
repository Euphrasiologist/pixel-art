//! A retro-futurist sunset: striped sun, mountains, and a neon grid.
//!
//! cargo run --release --example sunset
use pixel_art::prelude::*;
use pixel_art::scene;

fn main() -> pixel_art::Result<()> {
    std::fs::create_dir_all("gallery")?;
    let mut rng = Rng::new(1984);
    let mut s = Screen::new(2);
    s.palette_rgb(8, Rgb::hex(0x12002A));
    s.palette_rgb(9, Rgb::hex(0x3B0A5E));
    s.palette_rgb(10, Rgb::hex(0x8B1E7A));
    s.palette_rgb(11, Rgb::hex(0xFF4F7B));
    s.palette_rgb(12, Rgb::hex(0xFF9E3D));
    s.palette_rgb(13, Rgb::hex(0x22003A));

    let horizon = 400.0;
    scene::sky(&mut s, horizon, 1024, &[11, 10, 9, 8, 8]);
    scene::starfield(&mut s, &mut rng, 70, &[WHITE, 11]);
    scene::sun(&mut s, 640, horizon + 120.0, 290, &[11, 12, YELLOW, YELLOW], 7);

    s.gcol(0, 13);
    scene::mountains(&mut s, &mut rng, horizon - 10.0, horizon + 190.0, 0.55);
    s.gcol(0, BLACK).rect_fill(0, 0, 1280, horizon);
    s.gcol(0, MAGENTA);
    scene::perspective_grid(&mut s, horizon, 640, 12, 11);
    s.gcol(0, CYAN).line(0, horizon, 1280, horizon);

    s.gcol(0, CYAN).text_centred(640, 980, "NIGHT DRIVE", 1, 2);
    s.save_png("gallery/sunset.png")?;
    Ok(())
}
