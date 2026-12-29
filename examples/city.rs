//! A city at night: layered skylines, a moon, a suspension bridge and the
//! lights reflected in the river.
//!
//! cargo run --release --example city
use pixel_art::prelude::*;
use pixel_art::scene::{self, Skyline};

fn main() -> pixel_art::Result<()> {
    std::fs::create_dir_all("gallery")?;
    let mut rng = Rng::new(84);
    let mut s = Screen::new(2);
    s.palette_rgb(8, Rgb::hex(0x05051A)); // night
    s.palette_rgb(9, Rgb::hex(0x14143C)); // dusk blue
    s.palette_rgb(10, Rgb::hex(0x3A1F5C)); // violet haze
    s.palette_rgb(11, Rgb::hex(0x1C1C30)); // far buildings
    s.palette_rgb(12, Rgb::hex(0x10101C)); // mid buildings
    s.palette_rgb(13, Rgb::hex(0xFFD27A)); // warm window light
    s.palette_rgb(14, Rgb::hex(0x0A1028)); // river

    // Sky: violet haze at the horizon fading up to night.
    scene::sky(&mut s, 300, 1024, &[10, 9, 8, 8]);
    scene::starfield(&mut s, &mut rng, 120, &[WHITE, CYAN]);
    s.glow(1000, 840, 170, 9, 0.7);
    s.sphere(1000, 840, 70, &[13, YELLOW, WHITE], (-0.4, 0.3, 0.9));

    // Three skyline layers, back to front.
    let base = 300.0;
    let layer = |body, lit, frac, minh, maxh| Skyline {
        base,
        min_height: minh,
        max_height: maxh,
        body,
        lit,
        lit_fraction: frac,
        ..Skyline::default()
    };
    scene::skyline(&mut s, &mut rng, &layer(11, 9, 0.25, 200.0, 560.0));
    scene::skyline(&mut s, &mut rng, &layer(12, 13, 0.18, 120.0, 420.0));
    scene::skyline(&mut s, &mut rng, &Skyline { min_width: 90.0, max_width: 220.0, ..layer(BLACK, YELLOW, 0.3, 60.0, 260.0) });

    // River with reflections.
    scene::sea(&mut s, &mut rng, base, 14, 9, 160);
    scene::reflection(&mut s, &mut rng, 1000, 150, base, 40, 13);
    for _ in 0..30 {
        let x = rng.range(0.0, 1280.0);
        s.fg(*rng.pick(&[13u8, YELLOW, 9])).line(x, rng.range(80.0, base - 10.0), x + 8.0, rng.range(80.0, base - 10.0));
    }

    // A suspension bridge across the river, its cables strung with lights.
    s.gcol(0, BLACK);
    let (t1, t2, deck) = (170.0, 640.0, 262.0);
    let top = deck + 230.0;
    for &tx in &[t1, t2] {
        s.rect_fill(tx - 10.0, deck - 90.0, 20, 330);
        s.rect_fill(tx - 22.0, top - 40.0, 44, 12);
    }
    s.rect_fill(-10, deck - 10.0, 920, 16);
    s.gcol(0, 13);
    s.catenary((t1, top), (t2, top), 110.0);
    s.line(-10, deck + 120.0, t1, top).line(t2, top, 910, deck + 100.0);
    let cable = pixel_art::geom::catenary_points((t1, top), (t2, top), 110.0, 24);
    s.gcol(0, 9);
    for &(x, y) in &cable[1..cable.len() - 1] {
        s.line(x, y - 8.0, x, deck + 6.0);
    }
    s.gcol(0, YELLOW);
    let mut x = 0.0;
    while x < 900.0 {
        s.point(x, deck + 6.0);
        x += 32.0;
    }
    s.gcol(0, RED).point(t1, top + 8.0).point(t2, top + 8.0);

    s.save_png("gallery/city.png")?;
    Ok(())
}
