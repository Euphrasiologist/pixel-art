//! Mountains at dawn: layered ranges with snow, mist, a lake and pines.
//!
//! cargo run --release --example landscape
use pixel_art::prelude::*;
use pixel_art::scene;

fn main() -> pixel_art::Result<()> {
    std::fs::create_dir_all("gallery")?;
    let mut rng = Rng::new(7);
    let mut s = Screen::new(2);
    s.palette_rgb(8, Rgb::hex(0xFFE3B0)); // pale dawn
    s.palette_rgb(9, Rgb::hex(0xF4A88C)); // peach
    s.palette_rgb(10, Rgb::hex(0x7C8CC8)); // dawn blue
    s.palette_rgb(11, Rgb::hex(0x5A6496)); // far range
    s.palette_rgb(12, Rgb::hex(0x3A4470)); // middle range
    s.palette_rgb(13, Rgb::hex(0x1E2A44)); // near range
    s.palette_rgb(14, Rgb::hex(0x0E2A22)); // forest
    s.palette_rgb(15, Rgb::hex(0x4C6E9E)); // lake

    scene::sky(&mut s, 300, 1024, &[8, 9, 10, BLUE]);
    s.glow(900, 560, 200, 8, 0.8);
    scene::clouds(&mut s, 4, 640, 990, 8, 0.6);

    s.gcol(0, 11);
    let far = scene::mountains(&mut s, &mut rng, 430, 760, 0.6);
    scene::snowcaps(&mut s, &far, 680.0, 50.0, WHITE);
    s.stipple(8, |_, y| if y < 520.0 { 0.35 * (1.0 - (y - 380.0) / 140.0).clamp(0.0, 1.0) } else { 0.0 });
    s.gcol(0, 12);
    scene::mountains(&mut s, &mut rng, 360, 600, 0.55);
    s.gcol(0, 13);
    scene::mountains(&mut s, &mut rng, 300, 450, 0.5);

    // The lake mirrors the sky colours, with ripples.
    s.gradient(0, 0, 1280, 300, &[13, 15, 10], 90);
    s.gcol(0, 8);
    for _ in 0..90 {
        let y = rng.range(20.0, 290.0);
        let x = rng.range(0.0, 1280.0);
        s.line(x, y, x + rng.range(8.0, 40.0), y);
    }
    s.gcol(0, 14);
    scene::forest(&mut s, &mut rng, 280, 26, 70.0, 160.0);
    s.rect_fill(0, 270, 1280, 20);
    // A dark shore in the foreground with two tall pines.
    s.polygon_fill(&[(0, 0), (0, 210), (120, 200), (260, 170), (380, 110), (460, 40), (500, 0)]);
    scene::pine(&mut s, 110, 190, 400);
    scene::pine(&mut s, 235, 165, 270);
    s.save_png("gallery/landscape.png")?;
    Ok(())
}
