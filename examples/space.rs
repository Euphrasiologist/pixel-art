//! Space art: a nebula, stars, a ringed gas giant and a cratered moon.
//!
//! cargo run --release --example space
use pixel_art::prelude::*;
use pixel_art::scene::{self, Planet, Ring};

fn main() -> pixel_art::Result<()> {
    std::fs::create_dir_all("gallery")?;
    let mut rng = Rng::new(1981);

    // MODE 2 gives 16 logical colours; remap a few to deeper shades
    // (beyond the BBC's eight, as an Archimedes would allow).
    let mut s = Screen::new(2);
    s.palette_rgb(8, Rgb::hex(0x0A0A3A)); // deep navy
    s.palette_rgb(9, Rgb::hex(0x3A1060)); // purple
    s.palette_rgb(10, Rgb::hex(0x8A2070)); // plum
    s.palette_rgb(11, Rgb::hex(0xC07030)); // ochre
    s.palette_rgb(12, Rgb::hex(0x704018)); // umber
    s.palette_rgb(13, Rgb::hex(0x606070)); // moon grey
    s.palette_rgb(14, Rgb::hex(0x30303A)); // moon shadow

    scene::nebula(&mut s, 7, &[8, 9, 10, MAGENTA], 0.55, 420.0);
    scene::starfield(&mut s, &mut rng, 260, &[WHITE, WHITE, CYAN, YELLOW]);

    Planet::new(470, 560, 230, &[BLACK, 12, 11, YELLOW, WHITE])
        .bands(7.0)
        .ring(Ring::new(&[12, 11, YELLOW, 11]))
        .atmosphere(YELLOW)
        .seed(3)
        .draw(&mut s);

    Planet::new(1060, 230, 120, &[BLACK, 14, 13, WHITE])
        .craters(18)
        .seed(11)
        .draw(&mut s);

    scene::sparkle(&mut s, 1100, 820, 40, WHITE);
    scene::sparkle(&mut s, 160, 140, 28, CYAN);

    s.gcol(0, WHITE).text(16, 1008, "SATURNALIA");
    s.save_png("gallery/space.png")?;

    // A spiral galaxy in MODE 1 (4 colours).
    let mut g = Screen::new(1);
    g.palette(1, BLUE).palette(2, CYAN);
    scene::starfield(&mut g, &mut rng, 300, &[1, 2, 3]);
    scene::galaxy(&mut g, &mut rng, 640, 512, 560, 2, 0.6, &[1, 2, 3], 22_000);
    g.glow(640, 512, 90, 3, 0.8);
    g.save_png("gallery/galaxy.png")?;
    Ok(())
}
